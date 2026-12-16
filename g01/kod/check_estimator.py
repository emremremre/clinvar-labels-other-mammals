"""Check of the main estimator on made-up outcomes: against conditional maximum likelihood (statsmodels) and a block jackknife."""
import sys; sys.path.insert(0,'g01/kod'); import numpy as np, warnings; warnings.filterwarnings('ignore')
from stats_g01 import mh_logit; from statsmodels.discrete.conditional_models import ConditionalLogit; import analyse_g01 as A
d=A.design(); d=d[d.grey==0].reset_index(drop=True); rng=np.random.default_rng(3); y=A.fake_labels(d,1.5,rng)
g=d.gene.map(d.gene.value_counts()); m=(g<=25).to_numpy(); s=d[m].reset_index(drop=True); yy=y[m]; X=np.column_stack([s.exposed,A.covars(s)]).astype(float); X=X[:,np.ptp(X,axis=0)>0]; st=A.pd.factorize(s.stratum)[0]
b,V,*_=mh_logit(yy,X,st,A.pd.factorize(s.gene)[0]); r=ConditionalLogit(yy,X,groups=st).fit(disp=0,method='bfgs',maxiter=1000); print('genes with 25 or fewer records: extended Mantel-Haenszel',b[0].round(3),np.sqrt(V[0,0]).round(3),'| conditional maximum likelihood',r.params[0].round(3),r.bse[0].round(3),flush=True)
X=np.column_stack([d.exposed,A.covars(d)]).astype(float); st=A.pd.factorize(d.stratum)[0]; gg=A.pd.factorize(d.gene)[0]; b,V,*_=mh_logit(y,X,st,gg)
blk=rng.integers(0,200,gg.max()+1)[gg]; J=np.array([mh_logit(y[blk!=k],X[blk!=k],st[blk!=k],gg[blk!=k])[0][0] for k in range(200)]); print('all genes: robust SE',np.sqrt(V[0,0]).round(4),'| 200-block gene jackknife SE',np.sqrt(199/200*((J-J.mean())**2).sum()).round(4))
