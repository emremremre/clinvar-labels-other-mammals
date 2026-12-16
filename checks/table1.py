"""Baseline table and descriptive counts for the manuscript (not planned in the registration)."""
import sys,numpy as np,pandas as pd; sys.path.insert(0,'g01/kod'); import analyse_g01 as A
d=A.design(); d=d[d.grey==0]; f=A.read_follow(A.FOLLOW,set(d.allele)); d['f']=d.allele.map(f).fillna('gone')
for e,x in d.groupby('exposed'):
    y=pd.to_numeric(x.year,errors='coerce').fillna(0); af=pd.to_numeric(x.gnomad_af,errors='coerce').fillna(0); am=x.alphamissense; rv=x.revel
    p=lambda m:f'{int(m.sum())} ({100*m.mean():.1f}%)'
    print(f'exposed={e} n={len(x)} genes={x.gene.nunique()}'); print('  cohort1',p(x.cohort==1),'| P',x.columns.tolist() if e==0 else '')
    print('  no star',p(x.stars==0),'| 1 star',p(x.stars==1),'| 2+',p(x.stars>=2),'| no date',p(y==0),'| one submitter',p(x.nsub<=1))
    print('  median species any non-human residue',x.n_nonref.median(),x.n_nonref.quantile([.25,.75]).tolist(),'| 100+',p(x.n_nonref>=100),'| third residue in 2+',p(x.n_other_letters>=1))
    print('  in gnomAD',p(af>0),'| AF>=1e-5',p(af>=1e-5),'| AF>=1e-4',p(af>=1e-4),'| AM median',am.median(),'AM n',am.notna().sum(),'| REVEL median',rv.median())
    print('  blosum mean',round(x.blosum.mean(),2),'CpG',p(x.cpg==1),'species reading site median',x.n_species.median(),'| disease residue species median',x.n_disease.median(),x.n_disease.quantile([.25,.75]).tolist(),'orders2+',p(x.n_orders>=2),'primate',p(x.n_primate>=1))
c=d[d.f.isin(['PLP','VUS','BLB','conflicting'])]; print(c.groupby(['cohort','exposed']).f.value_counts().unstack().to_string()); print(len(c))
