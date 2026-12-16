"""Check of result_real.txt after the registered run. Written after the result was seen; changes nothing in it.
Labels are read again with separate code, H1 is refitted by conditional maximum likelihood (statsmodels), H3 by weighted least squares with gene dummies.
Counts marked DESCRIPTIVE were not planned."""
import sys,gzip,re,collections,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,'g01/kod'); import analyse_g01 as A
import statsmodels.api as sm
from statsmodels.discrete.conditional_models import ConditionalLogit
d=A.design()
# 1. labels, read by ALLELEID from the raw file with separate rules, and by position as a cross-check
need=set(d.allele); raw={}; pos={}
with gzip.open('veri/clinvar/clinvar_20251221.vcf.gz','rt',encoding='utf-8',errors='replace') as f:
    for s in f:
        if s.startswith('#'): continue
        c,p,i,r,a,_,_,info=s.rstrip('\n').split('\t')[:8]; kv=dict(x.split('=',1) for x in info.split(';') if '=' in x)
        if kv.get('ALLELEID') in need: raw[kv['ALLELEID']]=(kv.get('CLNSIG',''),kv.get('CLNHGVS',''),c,p,r,a,kv.get('GENEINFO',''))
def cl(s):
    b=re.split(r'[|]',s)[0].lower()
    if b=='': return 'none'
    if b.startswith('conflicting'): return 'conflicting'
    if b.startswith('uncertain'): return 'VUS'
    if b.startswith(('benign','likely_benign')): return 'BLB'
    if b.startswith(('pathogenic','likely_pathogenic')): return 'PLP'
    return 'other'
d['f']=[cl(raw[a][0]) if a in raw else 'gone' for a in d.allele]
cls=A.read_follow(A.FOLLOW,need); same=(d.f==d.allele.map(cls).fillna('gone')).mean(); print('labels, separate reader agrees:',f'{100*same:.3f}%')
print('raw CLNSIG values behind each class:'); q=collections.defaultdict(collections.Counter)
for a,f in zip(d.allele,d.f):
    if a in raw: q[f][raw[a][0]]+=1
for k,v in q.items(): print('  ',k,v.most_common(6))
g=[raw[a][6] if a in raw else None for a in d.allele]; ok=[(x is None) or any(y.split(':')[0]==n for y in x.split('|')) for x,n in zip(g,d.gene)]; print('gene symbol in follow-up record contains the gene of the design:',f'{100*np.mean(ok):.2f}%')
# 2. H1 by conditional ML
m=(d.grey==0)&d.f.isin(['PLP','VUS','BLB','conflicting']); s=d[m].copy(); s['y']=(s.f!='PLP').astype(int)
v=s.groupby('stratum').y.agg(['sum','size']); s=s[s.stratum.map((v['sum']>0)&(v['sum']<v['size']))]
C=A.covars(s); X=np.column_stack([s.exposed,C[:,np.ptp(C,axis=0)>0]]); big=s.groupby('stratum').y.transform('size'); 
r=ConditionalLogit(s.y.to_numpy(),X,groups=pd.factorize(s.stratum)[0]).fit(disp=0,method='bfgs',maxiter=400); b,se=r.params[0],r.bse[0]
print(f'H1 conditional ML: OR {np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}-{np.exp(b+1.96*se):.2f}), events {int(s.y.sum())}, non-events {int((1-s.y).sum())} (model-based SE)')
# 3. H3 by WLS
score,normal=A.read_lab(); L=A.lab_frame(d,score,normal); L=L[L.groupby('gene').exposed.transform('size')>=2]
def wls(L,col):
    L=L[L[col].notna()]; L=L[L.groupby('gene').exposed.transform('size')>=2]; n1=L.groupby('gene').exposed.transform('sum'); n=L.groupby('gene').exposed.transform('size'); w=1/(1+.16*n1*(n-n1)/n)
    Z=np.column_stack([A.site(L,'all'),L.blosum,L.cpg]).astype(float); Z=Z[:,np.ptp(Z,axis=0)>0]; D=pd.get_dummies(L.gene).to_numpy(float)
    f=lambda k:sm.WLS(L[col].to_numpy()[k],np.column_stack([L.exposed,Z,D])[k],weights=w.to_numpy()[k]).fit()
    r=f(np.ones(len(L),bool)); return r,L,f
r,LL,f=wls(L,'score'); sd=np.sqrt(np.sum(r.resid**2)/(len(LL)-np.linalg.matrix_rank(r.model.exog))); print(f'H3 WLS: raw difference {r.params[0]:+.3f} percentile units, residual SD {sd:.3f}, {r.params[0]/sd:+.2f} SD')
bs=[f((LL.gene!=g).to_numpy()).params[0]/sd for g in LL[LL.exposed==1].gene.unique()]; print('   leaving out one exposed gene at a time: lowest',round(min(bs),2),'highest',round(max(bs),2))
r2,LN,_=wls(L,'normal'); print(f'ANCHOR WLS: {r2.params[0]:+.2f}')
# 4. DESCRIPTIVE
M=d[d.grey==0]; t=pd.crosstab(M.exposed,M.f); print('DESCRIPTIVE labels, counts'); print(t.to_string()); k=t[['PLP','VUS','BLB','conflicting']]; print((100*k.div(k.sum(axis=1),axis=0)).round(1).to_string())
for c,x in M.groupby('cohort'): k=pd.crosstab(x.exposed,x.f)[['PLP','VUS','BLB','conflicting']]; print('cohort',c); print((100*k.div(k.sum(axis=1),axis=0)).round(1).to_string())
print('DESCRIPTIVE laboratory: mean percentile by gene'); G=LL[LL.gene.isin(LL[LL.exposed==1].gene)]; z=G.groupby(['gene','exposed']).agg(n=('score','size'),score=('score','mean'),normal=('normal','mean'),n_normal=('normal','count')).unstack().round(2); print(z.to_string())
x=LN[LN.gene.isin(LN[LN.exposed==1].gene)]; print('normal range, genes with an exposed variant:',x.groupby('exposed').normal.agg(['sum','count']).to_dict('index'))
E=LL.copy(); E['weak']=(E.f!='PLP').astype(float).where(E.f.isin(['PLP','VUS','BLB','conflicting'])); print('laboratory variants by follow-up label:'); print(E.groupby(['exposed','weak']).score.agg(['size','mean']).round(2).to_string())
print('median species with the disease residue, exposed:',int(M[M.exposed==1].n_disease.median()))
