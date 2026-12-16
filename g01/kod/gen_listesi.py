"""Step 0a. List of genes to download: genes with a P/LP missense variant in January 2018 that have a TOGA alignment. Follow-up labels are not read."""
import gzip,re,sys,collections
S=sys.argv[1]; html=open(f'{S}/toga_index.html',encoding='utf-8',errors='replace').read()
B={'K':1e3,'M':1e6,'':1}
F={}
for n,sz in re.findall(r'href="(ENST\d+\.[^"]+\.fasta\.gz)".*?<td align="right">\s*([\d.]+[KM]?)\s*</td>',html): 
    F[n.split('.',1)[1][:-len('.fasta.gz')]]=(n,sz)
print('genes in index',len(F),list(F.items())[:3])
def plp(v):
    g=collections.Counter()
    for s in gzip.open(v,'rt',encoding='utf-8',errors='replace'):
        if s[0]=='#': continue
        i=s.rstrip('\n').split('\t')[7]
        m=re.search(r'CLNSIG=([^;]+)',i)
        if m and re.match(r'(Pathogenic|Likely_pathogenic)',m[1]) and 'missense' in i:
            x=re.search(r'GENEINFO=([^:;]+)',i)
            if x: g[x[1]]+=1
    return g
a=plp('veri/clinvar/clinvar_20180128.vcf.gz'); b=plp('veri/clinvar/clinvar_20201219.vcf.gz')
def boy(G): 
    t=0
    for g in G:
        z=F[g][1]; t+=float(z.rstrip('KM'))*B[z[-1] if z[-1] in 'KM' else '']
    return t/1e6
A=sorted(g for g in a if g in F); E=sorted(g for g in b if g in F and g not in a)
print('genes 2018',len(a),'in index',len(A),'MB',round(boy(A)),'| genes only in the 2020 list',len(E),'MB',round(boy(E)),'variants',sum(b[g] for g in E),'/',sum(b.values()))
open('g01/kod/indirilecek.txt','w',encoding='utf-8').write('\n'.join(F[g][0] for g in A)+'\n')
