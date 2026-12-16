"""Step 3b. Download the chosen score sets once, freeze them (SHA-256) and run a blind quality control.
Every cohort variant (ClinVar P/LP) is REMOVED from a set before any statistic is computed. Printed and saved: direction and usability of each set
(mavedb_sets.csv) and which cohort variants were measured (mavedb_measured.csv, no scores)."""
import csv,io,os,re,sys,time,gzip,hashlib,collections,requests,numpy as np
from scipy.stats import spearmanr
sys.path.insert(0,'g01/kod'); from common import blosum,parse_pro; from build_exposure import load,offsets,LUT,COD
B=blosum(); FN={f.split('.',1)[1][:-9]:f for f in os.listdir('veri/toga') if f.endswith('.fasta.gz')}; RAW='veri/mavedb/raw/'
CDS=re.compile(r'^(?:NM_\d+|ENST\d+)(?:\.\d+)?:c\.(\d+)([ACGT])>([ACGT])$')
def path(urn): return RAW+urn.split(':')[-1]+'.csv.gz'
def fetch(urn):
    """one request every 3 s; waits as long as the server asks"""
    p=path(urn)
    if not os.path.exists(p):
        for k in range(12):
            try:
                time.sleep(3); r=requests.get(f'https://api.mavedb.org/api/v1/score-sets/{urn}/scores',timeout=240)
                if r.status_code==429: time.sleep(max(float(r.headers.get('Retry-After') or 0),60)); err=RuntimeError('429'); continue
                r.raise_for_status()
                with gzip.open(p+'.part','wb') as f: f.write(r.content)
                os.replace(p+'.part',p); break
            except requests.RequestException as e: err=e; time.sleep(10*(k+1))
        else: raise err
    return gzip.open(p,'rb').read().decode('utf-8')
def refseq(g):
    n,aa,ri,nt=load('veri/toga/'+FN[g]); return aa[ri],nt
def variants(text,ref,nt):
    """mean score per protein change. Sets that give only coding changes (c.) are translated with the reference coding sequence,
    if at least 95% of their reference bases agree with it."""
    R=list(csv.DictReader(io.StringIO(text))); d=collections.defaultdict(list); coding=not any(parse_pro(r.get('hgvs_pro')) for r in R)
    if coding:
        C=[(int(m[1]),m[2],m[3],r) for r in R for m in [CDS.match(r.get('hgvs_nt') or '')] if m]; s=nt.reshape(-1); C=[c for c in C if c[0]<=len(s)]
        if len(C)<100 or np.mean([chr(s[c-1])==a for c,a,b,r in C])<0.95: return {},'coding'
    for r in (R if not coding else C):
        if coding:
            c,a,b,r=r; j=(c-1)//3; k=nt[j].copy()
            if chr(k[(c-1)%3])!=a: continue
            k[(c-1)%3]=ord(b); x=chr(COD[int(LUT[k[0]])*36+int(LUT[k[1]])*6+int(LUT[k[2]])]); o=chr(ref[j]); p=('non' if x=='*' else 'syn' if x==o else 'mis',o,j+1,x)
        else: p=parse_pro(r.get('hgvs_pro'))
        try: v=float(r['score'])
        except (ValueError,TypeError,KeyError): continue
        if p and np.isfinite(v): d[p].append(v)
    return {k:float(np.mean(v)) for k,v in d.items()},('coding' if coding else 'protein')
def mapped(text,ref,nt):
    """protein changes in alignment numbering"""
    V,kind=variants(text,ref,nt)
    if kind=='coding': return V,len(V),kind
    cal=sorted({(p,r) for (t,r,p,a) in V}); O=offsets(cal,ref) if len(cal)>=8 else {}
    return {(t,r,p+O[p,r],a):s for (t,r,p,a),s in V.items() if (p,r) in O},len(V),kind
def direction(M):
    non=[s for (t,*_),s in M.items() if t=='non']; syn=[s for (t,*_),s in M.items() if t=='syn']; mis=[(s,B[r,a]) for (t,r,p,a),s in M.items() if t=='mis']; n=(len(mis),len(non),len(syn))
    if len(mis)<150: return (0,'under 150 missense')+n
    if len(non)>=5 and len(syn)>=5:
        x,s=np.array(non),np.array(syn); auc=np.mean((s[:,None]>x[None])+0.5*(s[:,None]==x[None]))
        if max(auc,1-auc)>=0.8: return (1 if auc>.5 else -1,f'nonsense v synonymous AUC {max(auc,1-auc):.2f}')+n
    r,p=spearmanr(*zip(*mis))
    if abs(r)>=0.1 and p<1e-4: return (1 if r>0 else -1,f'BLOSUM62 rho {r:.2f}')+n
    return (0,'no clear direction')+n
if __name__=='__main__':
    os.makedirs(RAW,exist_ok=True); C=collections.defaultdict(set)   # cohort variants in alignment numbering
    for r in csv.DictReader(open('g01/cikti/exposure.csv')):
        if r['cohort'] in '12': C[r['gene']].add((r['ref'],int(r['pos'])+int(r['offset']),r['alt']))
    K=list(csv.DictReader(open('g01/cikti/mavedb_candidates.csv',encoding='utf-8'))); out=[]; meas=[]; REF={}
    for i,k in enumerate(K,1):
        g=k['gene']; t=fetch(k['urn'])
        if g not in REF: REF[g]=refseq(g)
        M,n0,kind=mapped(t,*REF[g]); hit=sorted(x[1:] for x in M if x[0]=='mis' and x[1:] in C[g])
        for x in hit: M.pop(('mis',)+x)
        d,why,a,b,c=direction(M) if M else (0,'positions not confirmed',0,0,0)
        out.append([g,k['urn'],k['study'],k['lof_only'],d,why,kind,n0,a,b,c,len(hit),hashlib.sha256(t.encode()).hexdigest()])
        if d: meas+=[[g,k['urn'],k['study'],*x] for x in hit]
        if i%20==0: print(i,len(K),flush=True)
    for f,h,R in (('mavedb_sets.csv','gene urn study lof_only direction basis notation n_rows n_missense n_nonsense n_synonymous n_cohort_measured sha256',out),('mavedb_measured.csv','gene urn study ref pos_aln alt',meas)):
        with open('g01/cikti/'+f,'w',newline='',encoding='utf-8') as q: w=csv.writer(q); w.writerow(h.split()); w.writerows(R)
    print('sets',len(out),'usable',sum(o[4]!=0 for o in out),'genes',len({o[0] for o in out if o[4]}),'measured cohort variants',len({(m[0],*m[3:]) for m in meas}))
