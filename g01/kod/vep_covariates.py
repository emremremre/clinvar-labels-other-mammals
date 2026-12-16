"""Step 4. Predictor scores and population frequency for cohort variants from the Ensembl VEP service (used in secondary models only).
The service also returns present-day ClinVar labels inside 'colocated_variants'; they are dropped here, never printed or saved."""
import requests,csv,gzip,re,time,os,concurrent.futures as cf
K='https://rest.ensembl.org/vep/human/region?AlphaMissense=1&REVEL=1&pick_allele_gene=1'; O='g01/cikti/vep.csv'
need={r['allele']:r['gene'] for r in csv.DictReader(open('g01/cikti/variants.csv')) if r['cohort'] in '12'}
done={r['allele'] for r in csv.DictReader(open(O))} if os.path.exists(O) else set()
W={}
for p in ('veri/clinvar/clinvar_20201219.vcf.gz','veri/clinvar/clinvar_20180128.vcf.gz'):
    for s in gzip.open(p,'rt',encoding='utf-8',errors='replace'):
        if s[0]=='#': continue
        c=s.split('\t',8); m=re.search(r'ALLELEID=(\d+)',c[7])
        if m and m[1] in need: W[m[1]]=(c[0],int(c[1]),c[3],c[4])
L=sorted((v[0],v[1],a,v[2],v[3]) for a,v in W.items() if a not in done); print('to query',len(L),'of',len(need),flush=True)
def q(b):
    V=[f'{c} {p} {a} {r} {t} . . .' for c,p,a,r,t in b]
    for k in range(6):
        try:
            r=requests.post(K,json={'variants':V},headers={'Content-Type':'application/json','Accept':'application/json'},timeout=300)
            if r.status_code==429: time.sleep(float(r.headers.get('Retry-After',10))); continue
            r.raise_for_status(); J=r.json(); break
        except Exception as e: err=e; time.sleep(10*(k+1))
    else: print('ERROR',b[0],err,flush=True); return []
    R=[]
    for x in J:
        a=x['id']; alt=x['input'].split()[4]; af=''
        for cv in x.get('colocated_variants',[]):
            f=(cv.get('frequencies') or {}).get(alt) or {}; z=[f[k] for k in ('gnomade','gnomadg') if k in f]
            if z: af=max([z0 for z0 in z]+([af] if af!='' else []))
        T=[t for t in x.get('transcript_consequences',[]) if t.get('gene_symbol')==need[a]] or x.get('transcript_consequences',[])
        am=[t['alphamissense']['am_pathogenicity'] for t in T if t.get('alphamissense')]; rv=[t['revel'] for t in T if t.get('revel') is not None]
        sp=any('splice' in c for t in T for c in t['consequence_terms'])
        R.append([a,max(am,default=''),max(rv,default=''),int(sp),af])
    return R
if __name__=='__main__':
    B=[L[i:i+200] for i in range(0,len(L),200)]; new=not os.path.exists(O); t=time.time()
    with open(O,'a',newline='') as f, cf.ThreadPoolExecutor(4) as ex:
        w=csv.writer(f)
        if new: w.writerow('allele alphamissense revel splice gnomad_af'.split())
        for i,R in enumerate(ex.map(q,B),1):
            w.writerows(R); f.flush()
            if i%10==0: print(i,len(B),round(time.time()-t),'s',flush=True)
    print('done',flush=True)
