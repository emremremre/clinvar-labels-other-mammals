"""Error rates and power with the real design and made-up outcomes. Output: g01/cikti/simulation.txt"""
import os,sys,numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,'g01/kod'); import analyse_g01 as A
from scipy.stats import norm,t as tdist
_D=None
# name: (site risk follows 'all' or 'third' residues, odds ratio 0 v 100 variable species, SD between genes, SD between batches, SD of the exposure effect between genes, laboratory site effect, laboratory exposure SD between genes)
WORLD={'standard':('all',2.5,.6,.5,0.,.5,0.),'harder':('all',4.,1.2,1.,.5,1.,.4),'third residues only':('third',2.5,.6,.5,0.,.5,0.)}
# true odds ratio, true laboratory shift in SD, share of exposed variants that are harmless
TRUE=[(1.,0.,0.),(1.3,.3,0.),(1.5,.5,0.),(2.,.7,0.),(1.5,0.,0.),(1.75,0.,.3),(2.5,0.,.5)]
def setup():
    global _D,_M
    if _D is None: _D=A.design(); _D=_D[_D.grey==0].reset_index(drop=True); _M=A.measured()
def one(job):
    OR,delta,share,w,seed=job; setup(); d=_D; which,so,tau,rho,sl,ssd,lsl=WORLD[w]; rng=np.random.default_rng(seed); y=A.fake_labels(d,OR,rng,which,so,tau,rho,sl); r=[]
    for m in (np.ones(len(d),bool),(d.cohort==1).to_numpy(),(d.cohort==2).to_numpy()): s=d[m]; b,V,*_=A.fit(s,y[m],s.exposed.to_numpy()); r+=[b[0],np.sqrt(V[0,0])]
    b,V,*_=A.fit(d,y,d.exposed.to_numpy(),which='third'); r+=[b[0],np.sqrt(V[0,0])]
    sc,no=A.fake_lab(d,_M,delta,rng,which,ssd,.6,lsl,share); R=A.run_lab(d,sc,no,[],full=False); R['H1']=(r[0],r[1]**2); h1,h3,nn,t=A.verdict(R,[]); return r+list(R['H3'])+[R['N'][0],h1,h3,nn,t]
def main(reps):
    for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"   # worker processes: one thread each
    L=[f'{reps} made-up data sets per row. Worlds: (risk follows all or only third residues, odds ratio between 0 and 100 variable species, SD between genes, between batches of records, of the exposure effect between genes; laboratory: site effect in SD, SD of the exposure effect between genes)']+[f'  {k}: {v}' for k,v in WORLD.items()]
    f=lambda x:'; '.join(f'{k} {v:.2f}' for k,v in pd.Series(x).value_counts(normalize=True).items()); z95=norm.ppf(.975)
    with ProcessPoolExecutor(16) as ex:
        for j,(w,(OR,dl,sh)) in enumerate((w,t) for w in WORLD for t in TRUE):
            Z=list(ex.map(one,[(OR,dl,sh,w,100000*j+i) for i in range(reps)],chunksize=5)); N=np.array([z[:12] for z in Z],float); up=[np.mean(N[:,2*k]-z95*N[:,2*k+1]>0) for k in range(4)]
            e,se,df=N[:,8],N[:,9],N[:,10]; q=tdist.ppf(.975,df)
            L.append(f'\n[{w}] true OR {OR}, true laboratory shift {dl} SD, harmless share of the exposed {sh}')
            L.append(f'  H1: geometric mean OR {np.exp(N[:,0].mean()):.2f}; mean SE {N[:,1].mean():.3f}, empirical SD {N[:,0].std():.3f}; CI above 1: {up[0]:.3f} (cohort 1 {up[1]:.2f}, cohort 2 {up[2]:.2f}), below 1: {np.mean(N[:,0]+z95*N[:,1]<0):.3f}; third-residue model: mean OR {np.exp(N[:,6].mean()):.2f}, CI above 1 {up[3]:.2f}')
            L.append('      '+f([z[12] for z in Z])); L.append(f'  H3: mean {e.mean():+.2f} SD; mean SE {se.mean():.3f}, empirical SD {e.std():.3f}; CI above 0: {np.mean(e-q*se>0):.3f}, below 0: {np.mean(e+q*se<0):.3f}; mean df {df.mean():.1f}; more normal-like scores shown {np.mean([z[14] for z in Z]):.2f}'); L.append('      '+f([z[13] for z in Z]))
            L.append('  decision: '+f([z[15].split(',')[0] for z in Z])); print('\n'.join(L[-6:]),flush=True)
    open('g01/cikti/simulation.txt','w',encoding='utf-8').write('\n'.join(L)+'\n')
