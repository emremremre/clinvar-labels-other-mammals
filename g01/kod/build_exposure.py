"""Step 2. For every cohort variant: in how many placental species is the human disease residue the normal residue?
Animal side only. No follow-up label and no laboratory score is read. Output: g01/cikti/exposure.csv"""
import csv,gzip,os,collections,numpy as np
from concurrent.futures import ProcessPoolExecutor
BASE='TCAG'; AAS='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
LUT=np.full(256,4,np.uint8)
for i,b in enumerate(BASE): LUT[ord(b)]=i; LUT[ord(b.lower())]=i
LUT[ord('-')]=5
COD=np.full(216,ord('X'),np.uint8)
for i in range(4):
    for j in range(4):
        for k in range(4): COD[i*36+j*6+k]=ord(AAS[16*i+4*j+k])
COD[5*36+5*6+5]=ord('-')
HALF=5; MINID=0.5
TAX={}
for r in csv.DictReader(open('veri/overview.tsv',encoding='utf-8'),delimiter='\t'):
    if 'Eutheria' in r['Taxonomic Lineage']: TAX[r['Assembly name']]=(' '.join(r['Species'].split()[:2]),r['Taxonomic Lineage'])
ORD=['Primates','Rodentia','Lagomorpha','Scandentia','Dermoptera','Carnivora','Chiroptera','Artiodactyla','Perissodactyla','Pholidota','Eulipotyphla','Afrosoricida','Macroscelidea','Tubulidentata','Sirenia','Hyracoidea','Proboscidea','Cingulata','Pilosa']
def order(l):
    if 'Cetacea' in l: return 'Artiodactyla'
    for o in ORD:
        if o in l: return o
    return 'other'
def prim(l):  # primate distance class
    if 'Primates' not in l: return 0
    if 'Hominoidea' in l: return 4
    if 'Cercopithecoidea' in l or 'Cercopithecidae' in l: return 3
    if 'Platyrrhini' in l: return 2
    return 1
INFO={a:(s,order(l),prim(l)) for a,(s,l) in TAX.items()}
def load(p):
    n=[];q=[]
    with gzip.open(p,'rt') as f:
        for s in f:
            if s[0]=='>': n.append(s[1:].split('\t')[0].strip()); q.append([])
            else: q[-1].append(s.strip())
    q=[''.join(x) for x in q]; L=max(map(len,q)); M=np.frombuffer(''.join(x.ljust(L,'N') for x in q).encode(),np.uint8).reshape(len(q),L)
    L3=L//3*3; C=LUT[M[:,:L3]]; aa=COD[C[:,0::3].astype(int)*36+C[:,1::3]*6+C[:,2::3]]
    i=n.index('REFERENCE'); keep=aa[i]!=ord('-'); nt=M[i][:L3].reshape(-1,3)[keep]
    return n,aa[:,keep],i,nt
def offsets(cal,ref):
    """ClinVar numbering -> alignment numbering. Uses only (position, reference residue) of all missense records of that transcript."""
    P=np.array([c[0] for c in cal]); R=np.frombuffer(''.join(c[1] for c in cal).encode(),np.uint8); L=len(ref); out={}
    if not len(P): return out
    O=np.arange(-L,L+1) if len(P)>=8 else np.array([0]); H=np.zeros((len(O),len(P)),bool)
    for a,o in enumerate(O):
        q=P-1+o; ok=(q>=0)&(q<L); H[a,ok]=ref[q[ok]]==R[ok]
    top=[int(np.where(O==0)[0][0])]+[int(x) for x in np.argsort(-H.sum(1),kind='stable')[:6]]
    for i in range(len(P)):
        near=np.argsort(np.abs(P-P[i]),kind='stable')[:15]
        fits={a for a in top if H[a,i] and H[a,near].mean()>=0.9 and (len(P)>=8 or H[a].all())}
        if len(fits)==1: out[int(P[i]),chr(R[i])]=int(O[fits.pop()])   # ambiguous shifts (repeats) are dropped
    return out
def gene(job):
    g,fn,V,CAL=job; n,aa,ri,nt=load('veri/toga/'+fn); ref=aa[ri]; L=len(ref); res=[]
    c=collections.Counter(n); rows=[i for i,x in enumerate(n) if x!='REFERENCE' and c[x]==1 and x[3:] in INFO]; A=aa[rows]; inf=[INFO[n[i][3:]] for i in rows]
    OFF={nm:offsets(sorted({(p,r) for p,r in x}),ref) for nm,x in CAL.items()}
    for v in V:
        o=OFF.get(v['nm'],{}).get((int(v['pos']),v['ref']))
        if o is None: continue
        j=int(v['pos'])-1+o; w=[k for k in range(max(0,j-HALF),min(L,j+HALF+1)) if k!=j]
        W=A[:,w]; good=((W!=ord('-'))&(W!=ord('X'))&(W!=ord('*'))).all(1)&((W==ref[w]).mean(1)>=MINID); x=A[:,j]; good&=(x!=ord('-'))&(x!=ord('X'))&(x!=ord('*'))
        sp=collections.defaultdict(set)
        for k in np.where(good)[0]: sp[inf[k]].add(chr(x[k]))
        dis=[s for s,l in sp.items() if l=={v['alt']}]; anyd=[s for s,l in sp.items() if v['alt'] in l]; N=len(sp)
        oth=collections.Counter(y for s,l in sp.items() for y in l if y not in (v['alt'],v['ref']))
        ph=(int(v['cpos'])-1)%3; cod=nt[j]; codok=chr(cod[ph])==v['cref']
        if not codok: continue
        prev=nt[j-1][2] if ph==0 and j>0 else (cod[ph-1] if ph else 0); nxt=nt[j+1][0] if ph==2 and j+1<L else (cod[ph+1] if ph<2 else 0)
        cpg=(v['cref']=='C' and v['calt']=='T' and nxt==ord('G')) or (v['cref']=='G' and v['calt']=='A' and prev==ord('C'))
        res.append([v['allele'],v['cohort'],g,v['pos'],v['ref'],v['alt'],o,int(codok),int(cpg),N,len(dis),len(anyd),sum(1 for s in dis if s[1]=='Primates'),
            len({s[1] for s in dis}),max([s[2] for s in dis],default=0),sum(oth.values()),len([y for y,k in oth.items() if k>=2]),'|'.join(sorted({s[1] for s in dis})),v['stars'],v['nsub'],v['nm'],v['chrom'],v['start'],v['cref'],v['calt'],v['year'],v['exac'],sum(1 for l in sp.values() if l!={v['ref']})])
    return g,len(V),res
if __name__=='__main__':
    F={f.split('.',1)[1][:-9]:f for f in os.listdir('veri/toga') if f.endswith('.fasta.gz')}
    V=collections.defaultdict(list); tot=0
    for v in csv.DictReader(open('g01/cikti/variants.csv')): tot+=1; V[v['gene']].append(v)
    CAL=collections.defaultdict(lambda:collections.defaultdict(set))
    for c in csv.DictReader(open('g01/cikti/calib.csv')): CAL[c['gene']][c['nm']].add((int(c['pos']),c['ref']))
    J=[(g,F[g],V[g],{nm:CAL[g][nm] for nm in {v['nm'] for v in V[g]}}) for g in sorted(V) if g in F]
    H='allele cohort gene pos ref alt offset codon_ok cpg n_species n_disease n_disease_any n_primate n_orders primate_class n_other_species n_other_letters orders stars nsub nm chrom start cref calt year exac n_nonref'.split()
    a=b=0
    with open('g01/cikti/exposure.csv','w',newline='') as f, ProcessPoolExecutor(8) as ex:
        w=csv.writer(f); w.writerow(H)
        for g,n,r in ex.map(gene,J,chunksize=8): a+=n; b+=len(r); w.writerows(r)
    print('cohort variants',tot,'in genes with alignment',a,'position confirmed',b,'genes',len(J))
