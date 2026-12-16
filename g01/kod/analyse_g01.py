"""G01 analysis. Usage: python analyse_g01.py design | simulate [reps] | dry | real
'design' and 'simulate' use no follow-up label and no laboratory score of any cohort variant. 'dry' runs everything on made-up outcomes.
'real' runs only if PREREGISTRATION.md, the code and the design files match their SHA-256 and REGISTERED.txt holds the public registration link."""
import sys,os,csv,re,gzip,hashlib,collections,numpy as np,pandas as pd
sys.path.insert(0,'g01/kod'); from common import blosum; from stats_g01 import mh_logit,or_line,fe_linear,TAU
from scipy.stats import norm,t as tdist
FOLLOW='veri/clinvar/clinvar_20251221.vcf.gz'; OR_SESOI=1.5; D_SESOI=0.5; B=blosum(); MISSING='-'
def design():
    d=pd.read_csv('g01/cikti/exposure.csv',dtype={'allele':str,'chrom':str},low_memory=False,keep_default_na=False,na_values=['']); d=d[(d.cohort>0)&(d.n_species>=100)].copy()
    d['exposed']=(d.n_disease>=2).astype(int); d['grey']=((d.n_disease<2)&(d.n_disease_any>0)).astype(int)
    d['blosum']=[B[a,b] for a,b in zip(d.ref,d.alt)]; d['aln']=d.pos+d.offset; d['stratum']=d.gene+'|'+d.cohort.astype(str)
    if os.path.exists('g01/cikti/vep.csv'): d=d.merge(pd.read_csv('g01/cikti/vep.csv',dtype={'allele':str}).drop_duplicates('allele'),on='allele',how='left')
    return d.reset_index(drop=True)
def cuts(x,edges): return np.column_stack([(x>=a)&(x<b) for a,b in edges]).astype(float)
def site(d,which):
    """variability of the site. 'all': species with any residue other than the human one (main model). 'third': species with a residue that is neither human nor disease residue"""
    o=d[{'all':'n_nonref','third':'n_other_species'}[which]].to_numpy(); return np.column_stack([cuts(o,((1,2),(2,5),(5,20),(20,100),(100,1e9))),np.log2(1+o)])
def covars(d,extra=(),which='all'):
    y=d.year.fillna(0).astype(int).to_numpy(); s=np.minimum(d.stars.to_numpy(),2); yc=np.digitize(y,[1,2013,2017]); cell=s*4+yc
    X=[site(d,which),d.blosum.to_numpy()[:,None],d.cpg.to_numpy()[:,None],np.column_stack([cell==k for k in range(1,12)]).astype(float),np.log2(np.maximum(d.nsub.to_numpy(),1))[:,None]]
    if 'af' in extra: f=pd.to_numeric(d.gnomad_af,errors='coerce').fillna(0).to_numpy(); X.append(cuts(f,((1e-12,1e-5),(1e-5,1e-4),(1e-4,1.1))))
    if 'am' in extra: X+= [d.alphamissense.to_numpy()[:,None],d.alphamissense.to_numpy()[:,None]**2]
    if 'revel' in extra: X+= [d.revel.to_numpy()[:,None],d.revel.to_numpy()[:,None]**2]
    return np.column_stack(X).astype(float)
def fit(d,y,x,extra=(),adjust=True,which='all'):
    """log OR of column(s) x, robust covariance and counts"""
    x=np.column_stack(x).astype(float) if isinstance(x,(list,tuple)) else np.asarray(x,float)[:,None]; assert (np.ptp(x,axis=0)>0).all(),'no contrast'
    if adjust: C=covars(d,extra,which); X=np.column_stack([x,C[:,np.ptp(C,axis=0)>0]])
    else: X=x
    k=x.shape[1]; b,V,e,n,G=mh_logit(np.asarray(y,int),X,pd.factorize(d.stratum)[0],pd.factorize(d.gene)[0]); return b[:k],V[:k,:k],e,n,G
# ---------- follow-up labels ----------
def label_class(s):
    s=(s or '').split('|')[0]
    if not s: return 'none'
    if 'onflicting' in s: return 'conflicting'
    if re.match(r'(Pathogenic|Likely_pathogenic)',s): return 'PLP'
    if s.startswith('Uncertain'): return 'VUS'
    if re.match(r'(Benign|Likely_benign)',s): return 'BLB'
    return 'other'
def read_follow(p,need):
    o={}
    with gzip.open(p,'rt',encoding='utf-8',errors='replace') as f:
        for s in f:
            if s[0]=='#': continue
            i=s.rstrip('\n').split('\t')[7]; a=re.search(r'ALLELEID=(\d+)',i)
            if a and a[1] in need: m=re.search(r'CLNSIG=([^;]+)',i); o[a[1]]=label_class(m[1] if m else '')
    return o
# ---------- laboratory scores ----------
def read_lab():
    """score: percentile among the missense variants of a set (0 most, 1 least damaging); normal: 1 if at or above the 10th percentile of the synonymous
    variants of that set (sets with 10+ synonymous variants). Both averaged over the sets of a study, then over studies."""
    from mavedb_qc import fetch,mapped,refseq; K=collections.defaultdict(lambda:collections.defaultdict(list)); N=collections.defaultdict(lambda:collections.defaultdict(list)); REF={}
    M=pd.read_csv('g01/cikti/mavedb_measured.csv',keep_default_na=False); need={u:set(zip(x.ref,x.pos_aln,x.alt)) for u,x in M.groupby('urn')}
    for s in csv.DictReader(open('g01/cikti/mavedb_sets.csv',encoding='utf-8')):
        if s['direction']=='0' or s['urn'] not in need: continue
        g=s['gene']; t=fetch(s['urn']); assert hashlib.sha256(t.encode()).hexdigest()==s['sha256'],'score file changed: '+s['urn']
        if g not in REF: REF[g]=refseq(g)
        V=mapped(t,*REF[g])[0]; k=int(s['direction']); r=pd.Series({x[1:]:v*k for x,v in V.items() if x[0]=='mis'}); q=r.rank(pct=True); syn=[v*k for x,v in V.items() if x[0]=='syn']; cut=np.quantile(syn,.10) if len(syn)>=10 else None
        for x in need[s['urn']]:
            if x in q.index: K[(g,)+x][s['study']].append(float(q[x])); (N[(g,)+x][s['study']].append(float(r[x]>=cut)) if cut is not None else None)
    m=lambda D:{k:float(np.mean([np.mean(v) for v in x.values()])) for k,x in D.items()}; return m(K),m(N)
# ---------- analyses ----------
def line(name,b,V,e=None,n=None,G=None):
    se=np.sqrt(V); o,l,u=or_line(b,se); _,l9,u9=or_line(b,se,.9); p=2*norm.sf(abs(b)/se)
    return f'{name:<66} OR {o:5.2f} (95% CI {l:4.2f}-{u:5.2f}; 90% CI {l9:4.2f}-{u9:5.2f}) p={p:.2g}'+(f'  events {e}, non-events {n}, genes {G}' if e is not None else '')
def run_labels(d,cls,out):
    c=d.allele.map(cls).fillna('gone'); out.append('Follow-up class by cohort:'); out.append(pd.crosstab(d.cohort,c).to_string())
    weak=c.isin(['conflicting','VUS','BLB']); keep=weak|(c=='PLP'); m=keep&(d.grey==0); y=weak.astype(int); R={}
    def go(name,mask,yy=y,x=None,**k):
        s=d[mask]; xx=(s.exposed if x is None else x[mask]).to_numpy()
        try: b,V,e,n,G=fit(s,yy[mask].to_numpy(),xx,**k); out.append(line(name,b[0],V[0,0],e,n,G)); return b[0],V[0,0]
        except (AssertionError,ValueError,np.linalg.LinAlgError) as z: out.append(f'{name:<66} not estimable ({z})')
    out.append('H1, labels'); R['H1']=go('MAIN H1: label weakened, disease residue normal in 2+ species',m)
    for k in (1,2): R[f'cohort{k}']=go(f'  cohort {k} only',m&(d.cohort==k))
    out.append('H1, secondary and sensitivity'); go('  evidence model (adjusted for third residues only)',m,which='third'); go('  no covariates (gene strata only)',m,adjust=False)
    if 'gnomad_af' in d:
        go('  + gnomAD frequency',m,extra=('af',)); a=m&d.alphamissense.notna(); go('  main model, variants with AlphaMissense',a); go('  + gnomAD frequency + AlphaMissense',a,extra=('af','am'))
        a=m&d.revel.notna(); go('  + gnomAD frequency + REVEL',a,extra=('af','revel')); go('  without splice-region variants',m&(d.splice!=1))
    go('  sites where a third residue is normal in 2+ species',m&(d.n_other_letters>=1)); go('  exposure: 1+ species',keep,x=(d.n_disease_any>0).astype(int)); go('  exposure: 5+ species (1-4 left out)',keep&((d.n_disease>=5)|(d.n_disease_any==0)),x=(d.n_disease>=5).astype(int))
    go('  exposure in 2+ mammalian orders (others left out)',m&((d.n_orders>=2)|(d.exposed==0))); go('  baseline review status 1+ star',m&(d.stars>=1)); go('  record removed or other class counted as weakened',d.grey==0,yy=(c!='PLP').astype(int))
    go('  strict outcome: uncertain or benign (conflicting left out)',m&(c!='conflicting'),yy=c.isin(['VUS','BLB']).astype(int)); go('  without the five genes with most variants',m&~d.gene.isin(d[m].gene.value_counts().index[:5]))
    s=d[m]; pr=((s.exposed==1)&(s.n_primate>=1)).to_numpy(float); np_=((s.exposed==1)&(s.n_primate==0)).to_numpy(float); b,V,*_=fit(s,y[m].to_numpy(),[pr,np_])
    out.append('H2, distance'); out.append(line('  normal in a primate',b[0],V[0,0])); out.append(line('  normal only outside primates',b[1],V[1,1])); v=V[0,0]+V[1,1]-2*V[0,1]; out.append(line('  ratio primate / non-primate',b[0]-b[1],v)); R['H2']=(b[0]-b[1],v)
    return R
def lab_frame(d,score,normal=None):
    k=list(zip(d.gene,d.ref,d.aln,d.alt)); s=d.copy(); s['score']=[score.get(x,np.nan) for x in k]; s['normal']=[(normal or {}).get(x,np.nan) for x in k]; s=s[s.score.notna()&(s.grey==0)]
    return s.sort_values('cohort',kind='stable').drop_duplicates(['gene','aln','ref','alt'])
def lab_fit(s,col='score',adj=True,which='all',tau=TAU):
    s=s[s[col].notna()]; s=s[s.groupby('gene').exposed.transform('size')>=2]; X=s.exposed.to_numpy(float)[:,None]; assert np.ptp(X)>0,'no contrast'
    if adj: C=np.column_stack([site(s,which),s.blosum,s.cpg]).astype(float); X=np.column_stack([X,C[:,np.ptp(C,axis=0)>0]])
    b,se,df,sd,G,Gi,top=fe_linear(s[col].to_numpy(float),X,s.gene.to_numpy(),tau); u=sd if col=='score' else 1.; return b/u,se/u,df,top,G,Gi,int(s.exposed.sum()),int((1-s.exposed).sum())
def run_lab(d,score,normal,out,full=True):
    s=lab_frame(d,score,normal); R={}; LOF=set(pd.read_csv('g01/cikti/mavedb_sets.csv').query('lof_only==1').gene)
    def go(name,s,**k):
        try: e,se,df,top,G,Gi,n1,n0=lab_fit(s,**k)
        except AssertionError as z: out.append(f'{name:<66} not estimable ({z})'); return
        q=tdist.ppf([.975,.95],df); p=2*tdist.sf(abs(e/se),df); un='SD' if k.get('col','score')=='score' else '  '
        out.append(f'{name:<66} {e:+.2f} {un} (95% CI {e-q[0]*se:+.2f} to {e+q[0]*se:+.2f}; 90% CI {e-q[1]*se:+.2f} to {e+q[1]*se:+.2f}) p={p:.2g}  exposed {n1}, not exposed {n0}, genes {G} ({Gi} with both groups), largest share of one gene {100*top:.0f}%, df {df:.1f}'); return e,se,df
    out.append('H3, laboratory'); R['H3']=go('MAIN H3: laboratory score, disease residue normal in 2+ species',s); R['N']=go('ANCHOR: difference in share with a normal-like score',s,col='normal')
    if not full: return R
    out.append('H3, secondary and sensitivity'); go('  evidence model (adjusted for third residues only)',s,which='third'); go('  no covariates (gene effects only)',s,adj=False); go('  no gene weights',s,tau=0.);  go('  cohort 1 only',s[s.cohort==1]); go('  genes with loss of function as the only known mechanism',s[s.gene.isin(LOF)])
    t=s[s.exposed==1].gene.value_counts().index[0]; go(f'  without {t} (gene with most exposed variants)',s[s.gene!=t]); go('  sites where a third residue is normal in 2+ species',s[s.n_other_letters>=1])
    a=s[s.gene.isin(s[s.exposed==1].gene)&s.normal.notna()]; out.append(f'  normal-like share, genes with an exposed variant: exposed {100*a[a.exposed==1].normal.mean():.0f}%, not exposed {100*a[a.exposed==0].normal.mean():.0f}%'); return R
def verdict(R,out):
    def v(b,se,sesoi,q95,q90): return 'HIGHER' if b-q95*se>0 else 'LOWER' if b+q95*se<0 else 'EFFECT OF INTEREST EXCLUDED' if b+q90*se<sesoi else 'INCONCLUSIVE'
    b,V=R['H1']; h1=v(b,np.sqrt(V),np.log(OR_SESOI),*norm.ppf([.975,.95])); e,se,df=R['H3']; h3=v(e,se,D_SESOI,*tdist.ppf([.975,.95],df)); n,ns,nf=R['N']; nn=n-tdist.ppf(.95,nf)*ns>0; X='EFFECT OF INTEREST EXCLUDED'
    if h1=='HIGHER' and h3=='HIGHER' and nn: t='SUPPORTS MISLABELLING OF A PART OF THE RECORDS'
    elif h1=='HIGHER' and h3=='HIGHER': t='WEAKER LABELS AND LESS DAMAGE, compatible with mislabelling or with milder true disease variants'
    elif h1=='HIGHER' and h3==X: t='LABELLING PRACTICE, labels fall more often but the laboratory does not find clearly less damage'
    elif h1=='HIGHER' and h3=='INCONCLUSIVE': t='LABELS FALL MORE OFTEN, cause not resolved'
    elif h3=='HIGHER': t='LESS DAMAGE IN THE LABORATORY, not reflected in the labels'
    elif h1==X and h3==X: t='AGAINST MISLABELLING, an animal that carries the residue is not a sign of a wrong label'
    else: t='NO SINGLE CONCLUSION'
    p=[2*norm.sf(abs(b)/np.sqrt(V)),2*tdist.sf(abs(e/se),df)]; a=min(1,2*min(p)); z=max(a,max(p)); holm=[a,z] if p[0]<=p[1] else [z,a]
    out.append(f'\nDECISION  H1 {h1} (Holm p {holm[0]:.2g}) | H3 {h3} (Holm p {holm[1]:.2g}) | more normal-like scores: {"yes" if nn else "not shown"}  ->  {t}'); return h1,h3,nn,t
# ---------- made-up outcomes ----------
def fake_labels(d,OR,rng,which='all',site_or=2.5,tau=.6,rho=.5,slope=0.):
    """weakened with the marginal frequencies read before registration (18.4% and 13.9%). Risk rises with site variability (odds x site_or from 0 to 100 species);
    gene effects SD tau, batches of records within a gene SD rho, exposure effect varying between genes with SD slope"""
    gi=pd.factorize(d.gene)[0]; nb=gi.max()+1; lp=rng.normal(0,tau,nb)[gi]; _,k=np.unique(gi*1000+rng.integers(0,5,len(d)),return_inverse=True); lp=lp+rng.normal(0,rho,k.max()+1)[k]
    o=d[{'all':'n_nonref','third':'n_other_species'}[which]].to_numpy(); lp=lp+np.log(site_or)*np.log1p(o)/np.log(101)+.1*d.blosum.to_numpy()+(np.log(OR)+rng.normal(0,slope,nb)[gi])*d.exposed.to_numpy(); c=d.cohort.to_numpy(); u=rng.random(len(d)); y=np.zeros(len(d),int)
    for k_,q in {1:.184,2:.139}.items():
        m=c==k_; lo,hi=-9.,9.
        for _ in range(40): mid=(lo+hi)/2; lo,hi=(mid,hi) if (1/(1+np.exp(-lp[m]-mid))).mean()<q else (lo,mid)
        y[m]=u[m]<1/(1+np.exp(-lp[m]-lo))
    return y
def fake_lab(d,M,delta,rng,which='all',site_sd=.5,tau=.6,slope=0.,share=0.):
    """latent damage score; site_sd = rise from 0 to 100 variable species; exposure effect varying between genes with SD slope.
    share = part of the exposed variants that behave like harmless ones (latent score around 2.5). Normal range: latent score above 1.5"""
    o={'all':d.n_nonref,'third':d.n_other_species}[which]; X={k:(e,v) for k,e,v in zip(zip(d.gene,d.ref,d.aln,d.alt),d.exposed,o)}; S=set(pd.read_csv('g01/cikti/mavedb_sets.csv').query('direction!=0 and n_synonymous>=10').gene)
    k=sorted({(g,r,int(p),a) for g,r,p,a in zip(M.gene,M.ref,M.pos_aln,M.alt)}&set(X)); ge={g:(rng.normal(0,tau),rng.normal(0,slope)) for g in sorted({x[0] for x in k})}
    z={x:ge[x[0]][0]+site_sd*np.log1p(X[x][1])/np.log(101)+(delta+ge[x[0]][1])*X[x][0]+rng.normal() for x in k}
    for x in k:
        if X[x][0] and rng.random()<share: z[x]=rng.normal(2.5,.7)
    return {x:float(norm.cdf((v-1)/1.3)) for x,v in z.items()},{x:float(v>1.5) for x,v in z.items() if x[0] in S}
def measured(): return pd.read_csv('g01/cikti/mavedb_measured.csv',keep_default_na=False)
def check_frozen():
    P='g01/onkayit/PREREGISTRATION.md'; sha=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest(); assert sha(P)==open('g01/onkayit/PREREGISTRATION.sha256').read().split()[0],'document changed'
    for l in open('g01/onkayit/CODE_SHA256.txt',encoding='utf-8'): h,p=l.split(None,1); assert sha(p.strip())==h,'changed: '+p
    L=open('g01/onkayit/REGISTERED.txt').read(); assert re.search(r'osf\.io/\w{5}',L),'no registration link'; return L.strip()
def main(mode):
    d=design(); out=[]
    if mode=='design':
        v=pd.read_csv('g01/cikti/variants.csv',usecols=['cohort','gene'],keep_default_na=False); v=v[v.cohort>0]; e=pd.read_csv('g01/cikti/exposure.csv',usecols=['cohort'],low_memory=False); A={l.strip().split('.',1)[1][:-9] for l in open('g01/kod/indirilecek.txt')}; m=d[d.grey==0]
        print(pd.DataFrame({'P/LP missense':v.cohort.value_counts(),'gene in set':v[v.gene.isin(A)].cohort.value_counts(),'position confirmed':e[e.cohort>0].cohort.value_counts(),'100+ species':d.cohort.value_counts(),'left out (one species)':d[d.grey==1].cohort.value_counts(),'main analysis':m.cohort.value_counts(),'exposed':m[m.exposed==1].cohort.value_counts(),'exposed, primate':m[(m.exposed==1)&(m.n_primate>0)].cohort.value_counts(),'genes':m.groupby('cohort').gene.nunique(),'genes with exposed':m[m.exposed==1].groupby('cohort').gene.nunique()}).T.to_string()); print('genes, both cohorts:',m.gene.nunique())
        M=measured(); f=lab_frame(d,{(g,r,int(p),a):0. for g,r,p,a in zip(M.gene,M.ref,M.pos_aln,M.alt)}); s=f[f.groupby('gene').exposed.transform('size')>=2]; q=pd.read_csv('g01/cikti/mavedb_sets.csv'); S=set(q[(q.direction!=0)&(q.n_synonymous>=10)].gene)
        print('laboratory sets usable',int((q.direction!=0).sum()),'of',len(q),'studies',q[q.direction!=0].study.nunique()); print('laboratory: variants',len(s),'exposed',int(s.exposed.sum()),'genes',s.gene.nunique(),'genes with exposed',s[s.exposed==1].gene.nunique(),'| cohort 1',len(s[s.cohort==1]),int(s[s.cohort==1].exposed.sum()),'| in genes with a set with synonymous variants',int(s.gene.isin(S).sum()),int(s[s.gene.isin(S)].exposed.sum())); print(s[s.exposed==1].gene.value_counts().head(12).to_dict()); return
    if mode=='dry':
        rng=np.random.default_rng(7); y=fake_labels(d,1.5,rng); k=rng.choice(['conflicting','VUS','BLB'],len(d),p=[.6,.37,.03]); g=rng.random(len(d))<.04; cls={a:(kk if yy else 'PLP') for a,yy,kk,gg in zip(d.allele,y,k,g) if not gg}; score,normal=fake_lab(d,measured(),.5,rng); out.append('*** MADE-UP OUTCOMES (true OR 1.5, true difference 0.5 SD) ***')
    elif mode=='real': out.append('Registered: '+check_frozen()); cls=read_follow(FOLLOW,set(d.allele)); score,normal=read_lab()
    else: raise SystemExit(__doc__)
    R=run_labels(d,cls,out); out.append(''); R.update(run_lab(d,score,normal,out)); verdict(R,out); t='\n'.join(out); print(t); open(f'g01/cikti/result_{mode}.txt','w',encoding='utf-8').write(t+'\n')
if __name__=='__main__':
    if sys.argv[1]=='simulate': import simulate_g01; simulate_g01.main(int(sys.argv[2]) if len(sys.argv)>2 else 300)
    else: main(sys.argv[1])
