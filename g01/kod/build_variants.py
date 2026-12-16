"""Step 1. Baseline cohorts from archived ClinVar summaries (2018-01 and 2020-12).
Reads baseline labels only. The follow-up file (2025-12) is not used here and is not on disk before registration.
Output: g01/cikti/variants.csv (P/LP missense SNVs), g01/cikti/calib.csv (gene, transcript, position, reference residue of ALL missense records, no labels)."""
import gzip,re,collections,csv
T=dict(zip('Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val'.split(),'ARNDCQEGHILKMFPSTWYV'))
PLP={'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'}
NAME=re.compile(r'^(NM_\d+)\.\d+\(([^)]+)\):c\.(\d+)([ACGT])>([ACGT]) \(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)$')
def read(p):
    with gzip.open(p,'rt',encoding='utf-8',errors='replace') as f:
        ix={k:i for i,k in enumerate(f.readline().lstrip('#').rstrip('\n').split('\t'))}
        for s in f:
            c=s.rstrip('\n').split('\t')
            if c[ix['Assembly']]!='GRCh38' or c[ix['Type']]!='single nucleotide variant': continue
            if c[ix['OriginSimple']].strip()=='somatic': continue   # tumour-only records are not germline disease labels
            m=NAME.match(c[ix['Name']])
            if not m or m[6] not in T or m[8] not in T or m[6]==m[8]: continue
            yield dict(allele=c[ix['AlleleID']],nm=m[1],gene=m[2],cpos=int(m[3]),cref=m[4],calt=m[5],ref=T[m[6]],pos=int(m[7]),alt=T[m[8]],
                sig=c[ix['ClinicalSignificance']],rev=c[ix['ReviewStatus']],nsub=int(c[ix['NumberSubmitters']] or 0),chrom=c[ix['Chromosome']],start=c[ix['Start']],year=(re.findall(r'(\d{4})$',c[ix['LastEvaluated']]) or ['0'])[0])
def is_plp(s): return s.split(',')[0].strip() in PLP
def stars(r):
    if 'practice guideline' in r: return 4
    if 'expert panel' in r: return 3
    if r.startswith('no ') : return 0
    if 'multiple submitters' in r: return 2
    return 1
def uniq(p):
    d={}
    for v in read(p): d.setdefault(v['allele'],v)   # pseudoautosomal records appear twice (X and Y)
    return list(d.values())
A=uniq('veri/clinvar/cv2018.txt.gz'); B=uniq('veri/clinvar/cv2020.txt.gz')
p18={v['allele'] for v in A if is_plp(v['sig'])}
def is_blb(s): return s.split(',')[0].strip() in {'Benign','Likely benign','Benign/Likely benign'}
def baseline_af(p):
    d={}
    for s in gzip.open(p,'rt',encoding='utf-8',errors='replace'):
        if s[0]=='#': continue
        i=s.rstrip('\n').split('\t')[7]; a=re.search(r'ALLELEID=(\d+)',i); f=re.search(r'AF_EXAC=([^;]+)',i)
        if a and f: d[a[1]]=f[1]
    return d
AF={1:baseline_af('veri/clinvar/clinvar_20180128.vcf.gz'),2:baseline_af('veri/clinvar/clinvar_20201219.vcf.gz')}; AF[0]=AF[1]
gpos={v['gene'] for v in A if is_plp(v['sig'])}
# cohort 0 = benign/likely benign in 2018, same genes: positive control for the animal side only
C=[dict(v,cohort=0) for v in A if is_blb(v['sig']) and v['gene'] in gpos]+[dict(v,cohort=1) for v in A if is_plp(v['sig'])]+[dict(v,cohort=2) for v in B if is_plp(v['sig']) and v['allele'] not in p18]
assert len({v['allele'] for v in C if v['cohort']})==sum(v['cohort']>0 for v in C)
K='allele cohort gene nm cpos cref calt ref pos alt stars nsub chrom start year exac'.split()
with open('g01/cikti/variants.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(K)
    for v in C: w.writerow([dict(v,stars=stars(v['rev']),exac=AF[v['cohort']].get(v['allele'],''))[k] for k in K])
cal={(v['gene'],v['nm'],v['pos'],v['ref'],v['cpos'],v['cref']) for v in A+B}
with open('g01/cikti/calib.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow('gene nm pos ref cpos cref'.split()); w.writerows(sorted(cal))
print('P/LP missense',collections.Counter(v['cohort'] for v in C),'genes',len({v['gene'] for v in C}),'calibration records',len(cal))
