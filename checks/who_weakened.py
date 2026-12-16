"""Who weakened the label? Submission-level follow-up, made after the critical reading of 15.12.2026. NOT registered, main result known.
Definitions below were written before any submission-level result was seen.
Baseline submissions (SCV) labelled P/LP in January 2018 (cohort 1) or December 2020 (cohort 2) are looked up in the submission file of December 2025 by
accession; if the accession is gone, another submission of the same submitter on the same variant is used.
 own      at least one baseline P/LP submission now carries uncertain, likely benign or benign from the same submitter
 gone     none lowered, and no baseline P/LP submission is left (withdrawn, flagged, or without a class)
 stays    none lowered, at least one baseline P/LP submission is still P/LP
Tests, registered model: (A) own against all others; (B) label weakened although every remaining baseline submission stays P/LP, against label kept (own and gone left out);
(C) as B, only variants that got a submission from another submitter after baseline.
Run from the package folder: python -X utf8 checks/who_weakened.py"""
import os,sys,gzip,re,collections,numpy as np,pandas as pd
os.makedirs('new_outputs',exist_ok=True); sys.path.insert(0,'g01/kod'); sys.argv=['x']; import analyse_g01 as A
out=[]
def p(*a): s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
d=A.design(); cls=A.read_follow(A.FOLLOW,set(d.allele)); c=d.allele.map(cls).fillna('gone'); d['weak']=c.isin(['conflicting','VUS','BLB']).astype(int); d['c']=c; M=((d.weak==1)|(c=='PLP'))&(d.grey==0)
def vid(path):
    o={}
    for s in gzip.open(path,'rt',encoding='utf-8',errors='replace'):
        if s[0]!='#':
            i=s.split('\t',8); a=re.search(r'ALLELEID=(\d+)',i[7])
            if a: o[a[1]]=i[2]
    return o
V={1:vid('veri/clinvar/clinvar_20180128.vcf.gz'),2:vid('veri/clinvar/clinvar_20201219.vcf.gz')}; d['vid']=[V[k].get(a) for a,k in zip(d.allele,d.cohort)]
def grp(s):
    s=s.lower()
    if s.startswith(('pathogenic','likely pathogenic')): return 'PLP'
    if s.startswith('uncertain'): return 'low'
    if s.startswith(('benign','likely benign')): return 'low'
    return 'other'
def subs(path,need,scv=frozenset()):
    o=collections.defaultdict(list); H=None
    for s in gzip.open(path,'rt',encoding='utf-8',errors='replace'):
        if s[0]=='#':
            if s.startswith('#VariationID'): H=s[1:].rstrip('\n').split('\t'); ix={k:i for i,k in enumerate(H)}
            continue
        f=s.rstrip('\n').split('\t'); a=f[ix['SCV']].split('.')[0]
        if f[0] in need or a in scv: o[f[0]].append((a,f[ix['Submitter']],grp(f[ix['ClinicalSignificance']]),f[ix['ReviewStatus']],f[ix['CollectionMethod']]))
    return o,H
F='veri/clinvar_gonderi/submission_summary_%s.txt.gz'; B={}
for k,y in ((1,'2018-01'),(2,'2020-12')): B[k],_=subs(F%y,set(d[d.cohort==k].vid.dropna()))
base=[[x for x in B[k].get(v,[]) if x[2]=='PLP'] for v,k in zip(d.vid,d.cohort)]; need={x[0] for b in base for x in b}
N,H=subs(F%'2025-12',set(d.vid.dropna()),need); p('columns of the 2025 file:',H); S={x[0]:x for L in N.values() for x in L}
def who(v,k,b):
    if not b: return 'no baseline submission',0,0
    now=N.get(v,[]); old={x[1] for x in B[k].get(v,[])}; olds={x[0] for x in B[k].get(v,[])}; r=[]
    for x in b:
        y=S.get(x[0]) or next((z for z in now if z[1]==x[1]),None); r.append('gone' if y is None or 'flagged' in y[3].lower() or y[2]=='other' else 'own' if y[2]=='low' else 'stays')
    new=[z for z in now if z[0] not in olds and z[1] not in old and 'flagged' not in z[3].lower()]
    return ('own' if 'own' in r else 'stays' if 'stays' in r else 'gone'),len(new),int(any(z[2]=='low' for z in new))
w=[who(v,k,b) for v,k,b in zip(d.vid,d.cohort,base)]; d['who']=[x[0] for x in w]; d['new']=[x[1] for x in w]; d['newlow']=[x[2] for x in w]; m=d[M]
p('\nAll labels of the main analysis: what happened to the baseline P/LP submissions'); t=pd.crosstab([m.exposed,m.weak],m.who,margins=True); p(t.to_string())
q=m[m.weak==1]; p('\nWeakened labels only, % by group'); p((100*pd.crosstab(q.exposed,q.who,normalize='index')).round(1).to_string()); p('weakened, at least one later submission below P/LP from another submitter, %:',(100*q.groupby('exposed').newlow.mean()).round(1).to_dict())
p('\nShare with a later submission from another submitter, %:',(100*m.groupby('exposed').new.apply(lambda x:(x>0).mean())).round(1).to_dict(),'| raw share lowered by own submitter, %:',(100*m.assign(o=m.who=='own').groupby('exposed').o.mean()).round(1).to_dict())
r=m[m.new>0]; p('among those, share in which another submitter chose a class below P/LP, %:',(100*r.groupby('exposed').newlow.mean()).round(1).to_dict(),r.exposed.value_counts().to_dict())
def go(name,mask,y):
    s=d[mask]; b,Vv,e,n,G=A.fit(s,y[mask].to_numpy(int),s.exposed.to_numpy()); p(A.line(name,b[0],Vv[0,0],e,n,G),f'| exposed {int(s.exposed.sum())}, of them with outcome {int(y[mask][s.exposed==1].sum())}')
own=(d.who=='own').astype(int); K=M&(d.who!='no baseline submission'); p('\nTESTS'); go('main model, variants with a baseline submission',K,d.weak); go('A own submitter lowered its label',K,own); st=K&(d.who=='stays'); go('B weakened by others, baseline submission unchanged',st,d.weak); go('C as B, with a later submission from another submitter',st&(d.new>0),d.weak)
g=d.n_nonref>=2; go('A, sites with 2+ species differing',K&g,own); go('B, sites with 2+ species differing',st&g,d.weak); go('A, one or more baseline submissions with clinical testing',K&pd.Series([any('clinical testing' in x[4] for x in b) for b in base]),own)
go('another submitter chose a class below P/LP, among variants with a later submission',K&(d.new>0),d.newlow)
top=d[K&(d.exposed==1)&(own==1)].gene.value_counts(); p('genes of the variants lowered by their own submitter, residue found in other mammals:',top.head(6).to_dict(),'genes',len(top)); go(f'A without {top.index[0]}',K&(d.gene!=top.index[0]),own); go(f'B without {top.index[0]}',st&(d.gene!=top.index[0]),d.weak); go(f'main model without {top.index[0]}',M&(d.gene!=top.index[0]),d.weak)
open('new_outputs/who_weakened.txt','w',encoding='utf-8').write('\n'.join(out)+'\n')
