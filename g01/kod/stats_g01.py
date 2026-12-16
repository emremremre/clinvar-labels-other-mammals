"""Estimators. (1) Stratified conditional odds ratio with covariates: Liang's extension of Mantel-Haenszel (all event/non-event pairs within a
stratum, weight 1/stratum size), variance clustered on gene. (2) Gene fixed-effect linear model with gene-clustered variance."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import norm
def make_pairs(y,stratum):
    o=np.argsort(stratum,kind='stable'); s=stratum[o]; cut=np.r_[0,np.flatnonzero(s[1:]!=s[:-1])+1,len(s)]; I=[];J=[];W=[]
    for a,b in zip(cut[:-1],cut[1:]):
        k=o[a:b]; e=k[y[k]==1]; n=k[y[k]==0]
        if len(e) and len(n): I.append(np.repeat(e,len(n))); J.append(np.tile(n,len(e))); W.append(np.full(len(e)*len(n),1/len(k)))
    return np.concatenate(I),np.concatenate(J),np.concatenate(W)
def mh_logit(y,X,stratum,cluster,iters=30):
    """returns beta, robust covariance, number of events and non-events used, number of clusters. With d = X_event - X_nonevent the sums over pairs are
    written as sums over variants: sum(q d d') = sum(q_i X_i X_i') + sum(q_j X_j X_j') - X'QX - (X'QX)'."""
    i,j,w=make_pairs(y,stratum); X=np.asarray(X,float); n,k=X.shape
    # pairs without any difference in X carry no information
    _,r=np.unique(X,axis=0,return_inverse=True); r=r.ravel(); keep=r[i]!=r[j]; i,j,w=i[keep],j[keep],w[keep]; b=np.zeros(k)
    def parts(b):
        e=X@b; p=1/(1+np.exp(np.clip(e[i]-e[j],-30,30))); q=w*p*(1-p); s=np.bincount(i,w*p,n)-np.bincount(j,w*p,n)
        C=X.T@(csr_matrix((q,(i,j)),shape=(n,n))@X); H=(X*(np.bincount(i,q,n)+np.bincount(j,q,n))[:,None]).T@X-C-C.T; return s,(H+H.T)/2
    for _ in range(iters):
        s,H=parts(b); step=np.linalg.pinv(H,rcond=1e-9,hermitian=True)@(X.T@s); step*=min(1,3/np.abs(step).max()); b=b+step
        if np.abs(step).max()<1e-7: break
    s,H=parts(b); use=np.zeros(n,bool); use[i]=True; use[j]=True; _,ci=np.unique(cluster[use],return_inverse=True); U=np.zeros((ci.max()+1,k)); np.add.at(U,ci,X[use]*s[use][:,None])
    # pseudo-inverse: covariates that do not vary within any stratum get no weight
    Hi=np.linalg.pinv(H,rcond=1e-9,hermitian=True); G=len(U); V=Hi@(U.T@U)@Hi*G/(G-1)
    return b,V,len(np.unique(i)),len(np.unique(j)),G
def or_line(b,se,level=.95):
    z=norm.ppf(.5+level/2); return np.exp(b),np.exp(b-z*se),np.exp(b+z*se)
TAU=0.4
def fe_linear(y,X,gene,tau=TAU):
    """within-gene linear model for the first column of X (exposure, 0/1). A gene with I = n1*n0/(n1+n0) gets weight 1/(1+tau^2*I): the usual random-effects
    weight for an assumed SD of tau (in SD units) of the true difference between genes, so that one gene with many exposed variants does not decide the result.
    Leave-one-gene-out (CR3 jackknife) variance and t with effective degrees of freedom: (sum a)^2/sum a^2 - 1, a = share of each gene in the weighted
    information on the first column. Returns b, se, df, residual SD, genes, genes with a contrast, largest share of one gene"""
    _,g=np.unique(gene,return_inverse=True); n=np.bincount(g).astype(float); G=len(n); n1=np.bincount(g,X[:,0]); I=n1*(n-n1)/n; w=np.sqrt(1/(1+tau**2*I))[g]
    dm=lambda v: v-(np.bincount(g,v)/n)[g]
    Y=dm(y); Z=np.column_stack([dm(X[:,k]) for k in range(X.shape[1])]); Yw=Y*w; Zw=Z*w[:,None]; A=Zw.T@Zw; c=Zw.T@Yw; b=np.linalg.pinv(A,rcond=1e-9,hermitian=True)@c; e=Y-Z@b
    r=Zw[:,0]-Zw[:,1:]@(np.linalg.pinv(Zw[:,1:])@Zw[:,0]) if Z.shape[1]>1 else Zw[:,0]; a=np.bincount(g,r**2,minlength=G); B=[]
    for k in range(G):
        m=g==k; B.append((np.linalg.pinv(A-Zw[m].T@Zw[m],rcond=1e-9,hermitian=True)@(c-Zw[m].T@Yw[m]))[0])
    B=np.array(B); se=np.sqrt((G-1)/G*((B-b[0])**2).sum()); df=max(a.sum()**2/(a**2).sum()-1,1.); sd=np.sqrt((e**2).sum()/max(len(y)-G-Z.shape[1],1)); return b[0],se,df,sd,G,int((I>0).sum()),a.max()/a.sum()
