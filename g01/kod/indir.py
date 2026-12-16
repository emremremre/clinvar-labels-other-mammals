"""Step 0b. Download the TOGA codon alignments (three connections, skips existing files, leaves no partial files)."""
import os,time,requests,concurrent.futures as cf
K='https://genome.senckenberg.de/download/TOGA/human_hg38_reference/MultipleCodonAlignments/'; D='veri/toga/'
L=[l.strip() for l in open('g01/kod/indirilecek.txt',encoding='utf-8') if l.strip()]
def al(n):
    p=D+n
    if os.path.exists(p) and os.path.getsize(p)>0: return 0
    for k in range(4):
        try:
            r=requests.get(K+n,timeout=90,headers={'User-Agent':'Mozilla/5.0 (compatible; research-check)'}); r.raise_for_status()
            assert r.content[:2]==b'\x1f\x8b' and len(r.content)==int(r.headers.get('Content-Length',len(r.content)))
            open(p+'.yarim','wb').write(r.content); os.replace(p+'.yarim',p); return len(r.content)
        except Exception as e: h=e; time.sleep(3*(k+1))
    print('ERROR',n,h,flush=True); return 0
t=time.time(); b=0
with cf.ThreadPoolExecutor(3) as ex:
    for i,x in enumerate(ex.map(al,L),1):
        b+=x
        if i%300==0: print(i,len(L),round(b/1e6),'MB',round(time.time()-t),'s',flush=True)
print('done',sum(os.path.exists(D+n) for n in L),'/',len(L),'downloaded MB',round(b/1e6),'total MB',round(sum(os.path.getsize(D+n) for n in L if os.path.exists(D+n))/1e6))
