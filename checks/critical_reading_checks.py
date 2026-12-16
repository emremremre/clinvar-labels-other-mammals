"""Checks made after the critical reading of 15.12.2026. NOT registered, results known. The registered code in g01/kod is imported and not changed.
Run from the package folder: python -X utf8 checks/critical_reading_checks.py"""
import os,sys,gzip,re,csv,collections,numpy as np,pandas as pd
os.makedirs('new_outputs',exist_ok=True); sys.path.insert(0,'g01/kod'); sys.argv=['x']; import analyse_g01 as A; from stats_g01 import mh_logit,make_pairs
from scipy.stats import t as tdist
out=[]
def p(*a): s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
d=A.design(); cls=A.read_follow(A.FOLLOW,set(d.allele)); c=d.allele.map(cls).fillna('gone'); d['c']=c
d['weak']=c.isin(['conflicting','VUS','BLB']).astype(int); keep=(d.weak==1)|(c=='PLP'); M=keep&(d.grey==0)
# ---- baseline class ----
def sig(path):
    r=pd.read_csv(path,sep='\t',usecols=['#AlleleID','ClinicalSignificance','Assembly','OtherIDs'],dtype=str,keep_default_na=False); r=r[r.Assembly=='GRCh38'].drop_duplicates('#AlleleID').set_index('#AlleleID'); return r
S1,S2=sig('veri/clinvar/cv2018.txt.gz'),sig('veri/clinvar/cv2020.txt.gz')
d['base']=[(S1 if k==1 else S2).ClinicalSignificance[a].split(',')[0].strip() for a,k in zip(d.allele,d.cohort)]
p('Cohort 2: class of the same allele in January 2018'); q=d[(d.cohort==2)&(d.grey==0)]; p(q.allele.map(S1.ClinicalSignificance).fillna('not in file').str.split(',').str[0].value_counts().head(8).to_string())
# ---- baseline submissions ----
def vid(path):
    o={}
    for s in gzip.open(path,'rt',encoding='utf-8',errors='replace'):
        if s[0]=='#': continue
        i=s.split('\t',8); a=re.search(r'ALLELEID=(\d+)',i[7]); o[a[1]]=i[2] if a else None
    return o
V={1:vid('veri/clinvar/clinvar_20180128.vcf.gz'),2:vid('veri/clinvar/clinvar_20201219.vcf.gz')}
def subs(path,need):
    o=collections.defaultdict(list); H=None
    for s in gzip.open(path,'rt',encoding='utf-8',errors='replace'):
        if s[0]=='#':
            if s.startswith('#VariationID'): H=s[1:].rstrip('\n').split('\t')
            continue
        f=s.rstrip('\n').split('\t')
        if f[0] in need: r=dict(zip(H,f)); o[f[0]].append((r['ClinicalSignificance'],r['CollectionMethod'],r['Submitter'],r['SCV'].split('.')[0],r['ReviewStatus']))
    return o
vv=[V[k].get(a) for a,k in zip(d.allele,d.cohort)]; d['vid']=vv; B={k:subs(f'veri/clinvar_gonderi/submission_summary_{y}.txt.gz',set(d[d.cohort==k].vid.dropna())) for k,y in ((1,'2018-01'),(2,'2020-12'))}
def meth(v,k):
    r=[x for x in B[k].get(v,[]) if x[0] in ('Pathogenic','Likely pathogenic')]
    if not r: return 'unknown','unknown'
    m={x[1] for x in r}; s={x[2] for x in r}; ct=any('clinical testing' in x for x in m); lit=all(x=='literature only' for x in m)
    return ('clinical testing' if ct else 'literature only' if lit else 'other'),(next(iter(s)) if len(s)==1 else 'several')
mm=[meth(v,k) for v,k in zip(d.vid,d.cohort)]; d['method']=[x[0] for x in mm]; d['who']=[x[1] for x in mm]
m=d[M]
for col in ('base','method'):
    t=pd.crosstab(m[col],m.exposed); p(f'\nBaseline {col}, column %, with share weakened'); p((100*t/t.sum()).round(1).join((100*m.groupby([col,'exposed']).weak.mean().unstack()).round(1).add_prefix('weak% ')).to_string())
top=m.who.value_counts().index[:9]; t=pd.crosstab(m.who.where(m.who.isin(top),'other single'),m.exposed); p('\nOnly P/LP submitter at baseline, column %'); p((100*t/t.sum()).round(1).join((100*m.assign(w=m.who.where(m.who.isin(top),'other single')).groupby(['w','exposed']).weak.mean().unstack()).round(1).add_prefix('weak% ')).to_string())
# ---- overlap ----
p('\nSpecies with any residue other than the human one (n_nonref), main analysis'); e=[-1,0,1,4,19,99,1e9]; t=pd.crosstab(pd.cut(m.n_nonref,e,labels=['0','1','2-4','5-19','20-99','100+']),m.exposed); p(t.join((100*m.groupby([pd.cut(m.n_nonref,e,labels=['0','1','2-4','5-19','20-99','100+']),'exposed'],observed=False).weak.mean().unstack()).round(1).add_prefix('weak% ')).to_string())
p('Table 2 of version 2: weakened labels and all labels by site variability'); p(m.groupby([pd.cut(m.n_nonref,[-1,1,4,19,99,1e9],labels=['0-1','2-4','5-19','20-99','100+']),'exposed'],observed=True).weak.agg(['sum','size','mean']).round(3).to_string()); p('comparison labels at sites where no species differs, %:',round(100*(m[m.exposed==0].n_nonref==0).mean(),1))
FE=[2,3,4,5,8,12,20,35,60,100,200,1e9]
def Cset(s,fine=False,base=False,sub=False,ns=False,af=False,am=False):
    X=[A.covars(s,tuple(k for k,v in (('af',af),('am',am)) if v))]
    if fine: o=s.n_nonref.to_numpy(); X+= [np.column_stack([(o>=a)&(o<b) for a,b in zip(FE[:-1],FE[1:])]).astype(float),np.log2(1+o)[:,None]**2]
    if base: X+= [np.column_stack([s.base=='Likely pathogenic',s.base=='Pathogenic/Likely pathogenic']).astype(float)]
    if sub: X+= [np.column_stack([s.method=='literature only',s.method=='other',s.method=='unknown']+[s.who==w for w in top if w!='several']).astype(float)]
    if ns: X+= [np.log2(s.n_species.to_numpy(float))[:,None]]
    C=np.column_stack(X); return C[:,np.ptp(C,axis=0)>0]
def go(name,mask,strat=None,y='weak',**k):
    s=d[mask]; X=np.column_stack([s.exposed.to_numpy(float),Cset(s,**k)]); st=pd.factorize(s.stratum if strat is None else s.stratum+'|'+strat[mask].astype(str))[0]; yy=s[y].to_numpy(int)
    b,Vv,e_,n_,G=mh_logit(yy,X,st,pd.factorize(s.gene)[0]); i,j,_=make_pairs(yy,st); z=s.exposed.to_numpy(); u=np.unique(np.r_[i,j]); dis=z[i]!=z[j]; ex=np.unique(np.r_[i[dis],j[dis]]); p(A.line(name,b[0],Vv[0,0],e_,n_,G),f'| exposed in an informative stratum {int(z[u].sum())}, exposed with a direct exposed/comparison pair {int(z[ex].sum())} of {int(z.sum())}')
    return b[0],Vv[0,0]
p('\nLABELS (registered model unless stated)'); g2=M&(d.n_nonref>=2); cat=pd.cut(d.n_nonref,[-1,0,1,4,19,99,1e9],labels=False)
go('registered main model',M); go('+ finer site variability',M,fine=True); go('only sites with 2+ species differing, both groups',g2); go('  same + finer site variability',g2,fine=True); go('  same, strata also matched on variability class',g2,strat=cat,fine=True)
go('+ baseline class (P, LP, P/LP)',M,base=True); go('+ collection method and largest submitters',M,sub=True); go('+ number of species aligned',M,ns=True); go('all of these, all sites',M,fine=True,base=True,sub=True,ns=True); go('all of these, sites with 2+ species differing',g2,fine=True,base=True,sub=True,ns=True)
go('  same, + gnomAD frequency',g2,fine=True,base=True,sub=True,ns=True,af=True); go('  same, + gnomAD frequency + AlphaMissense',g2&d.alphamissense.notna(),fine=True,base=True,sub=True,ns=True,af=True,am=True)
p('  where the estimate with frequency and AlphaMissense changes'); h=d.alphamissense.notna()
go('  registered: frequency + AlphaMissense',M&h,af=True,am=True); go('  + all new covariates, all sites',M&h,fine=True,base=True,sub=True,ns=True,af=True,am=True); go('  registered covariates, 2+ species sites',g2&h,af=True,am=True); go('  registered covariates + finer variability, 2+ species sites',g2&h,fine=True,af=True,am=True); go('  2+ species sites, AlphaMissense without frequency',g2&h,am=True); go('  2+ species sites, frequency only',g2,af=True); go('  2+ orders, 2+ species sites, frequency + AlphaMissense',g2&h&((d.n_orders>=2)|(d.exposed==0)),af=True,am=True)
go('baseline Pathogenic only',M&(d.base=='Pathogenic')); go('baseline Likely pathogenic only',M&(d.base=='Likely pathogenic')); go('a clinical testing submission at baseline',M&(d.method=='clinical testing')); go('literature-only submissions at baseline',M&(d.method=='literature only'))
go('cohort 2 without alleles present in January 2018',M&(d.cohort==2)&~d.allele.isin(S1.index)); go('2+ orders, sites with 2+ species differing',g2&((d.n_orders>=2)|(d.exposed==0)),fine=True)
d['strict']=c.isin(['VUS','BLB']).astype(int); go('uncertain or benign only, all covariates, 2+ species sites',g2&(c!='conflicting'),y='strict',fine=True,base=True,sub=True,ns=True)
# ---- laboratory ----
score,normal=A.read_lab(); s=A.lab_frame(d,score,normal); p('\nLABORATORY')
def lg(name,s,**k):
    try: e,se,df,tp,G,Gi,n1,n0=A.lab_fit(s,**k)
    except Exception as z: p(f'{name:<66} not estimable ({z})'); return
    q=tdist.ppf([.975,.95],df); p(f'{name:<66} {e:+.2f} (95% CI {e-q[0]*se:+.2f} to {e+q[0]*se:+.2f}; 90% CI {e-q[1]*se:+.2f} to {e+q[1]*se:+.2f}) p={2*tdist.sf(abs(e/se),df):.2g} exposed {n1}, other {n0}, genes {G} ({Gi}), df {df:.1f}')
for col,n in (('score','damage score'),('normal','normal share')):
    lg(f'{n}: registered',s,col=col); lg(f'{n}: sites with 2+ species differing',s[s.n_nonref>=2],col=col); lg(f'{n}: without splice-region variants',s[s.splice!=1],col=col); lg(f'{n}: 2+ orders',s[(s.n_orders>=2)|(s.exposed==0)],col=col)
lg('damage score in the variants of the anchor',s[s.normal.notna()])
a=s[s.gene.isin(s[s.exposed==1].gene)&s.normal.notna()]
for k in (1,0): x=a[a.exposed==k].normal; p(f'normal share, exposed={k}: n {len(x)}, mean {100*x.mean():.1f}%, values 1 {int((x==1).sum())}, 0 {int((x==0).sum())}, between {int(((x>0)&(x<1)).sum())}')
z=s[s.gene.isin(s[s.exposed==1].gene)&((s.weak==1)|(s.c=='PLP'))]; p('\nLaboratory score by later label (genes with an exposed variant; score 0 most, 1 least damaging)'); p(z.groupby(['exposed','weak']).score.agg(['size','mean','median']).round(2).to_string()); p(z.groupby(['exposed','weak']).normal.agg(['count','mean']).round(2).to_string())
u=s[s.groupby('gene').exposed.transform('size')>=2]; u=u[u.exposed==1]; p('the variants of the main laboratory test, residue found in other mammals, by later label'); p(u.groupby('c').score.agg(['size','mean','median']).round(3).to_string()); p(u[u.c.isin(['conflicting','VUS','BLB','PLP'])].groupby('weak').score.agg(['size','mean','median']).round(3).to_string())
s=s[keep.reindex(s.index)]; lg('damage score, labels kept in 2025 only',s[s.weak==0]); lg('damage score, labels weakened only',s[s.weak==1])
open('new_outputs/critical_reading_checks.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')
