"""Step 3a. Choose laboratory score sets from metadata only (no scores). Output: g01/cikti/mavedb_candidates.csv, mavedb_excluded.csv"""
import json,csv,re,gzip,collections
L=json.load(open('veri/mavedb/setler.json',encoding='utf-8'))
G={r['gene'] for r in csv.DictReader(open('g01/cikti/variants.csv')) if r['cohort'] in '12'}&{l.strip().split('.',1)[1][:-len('.fasta.gz')] for l in open('g01/kod/indirilecek.txt')}
OK={'definitive','strong','moderate'}; M=collections.defaultdict(set)
for r in csv.DictReader(gzip.open('veri/g2p_2026-11-28.csv.gz','rt',encoding='utf-8')):
    if r['confidence'] in OK: M[r['gene symbol']].add(r['molecular mechanism'])
CG={}   # ClinGen: 3 = haploinsufficient, 30 = autosomal recessive
for l in open('veri/clingen_dosage.tsv',encoding='utf-8'):
    c=l.rstrip('\n').split('\t')
    if not l.startswith('#') and len(c)>4: CG[c[0]]=c[4].strip()
def lof(g): return 'loss of function' in M[g] or CG.get(g) in ('3','30')
NOT_PLAIN=re.compile(r'imputed|promoter|enhancer|mpra|\butr\b|base.?edit|abe8e|tadcbe|tiling|splic|naive bayes|predict|benign controls|non-missense|calibrat|\bacmg\b|evidence|oddspath|simulat|indel|insertion|deletion',re.I)
GAIN=re.compile(r'activation|aggregat|nucleat|toxic|oncogen|transform|gain.of.function|inhibitor|resistan|imatinib|ibrutinib|lusutrombopag|romi-?pep|romiplostim|eltrombopag|nutlin|etoposide|\bdrug',re.I)
DESC=re.compile(r'imputed|aggregat|nucleat|acmg|base.?edit|\bindel|single amino acid (insertion|deletion)|luciferase|reporter assay of (the )?(promoter|enhancer)|toxicity',re.I)   # description
out=[]; bad=[]
for s in L:
    t=s['targetGenes']; txt=s['title']; desc=s.get('shortDescription') or ''; x=t[0]; names={x['name'].split()[0].split('_')[0].upper(),str(x.get('mappedHgncName') or '').upper()}; g=sorted(names&G)
    if not g: continue
    g=g[0]; sp=((x.get('targetSequence') or {}).get('taxonomy') or {}).get('organismName'); acc=(x.get('targetAccession') or {}).get('accession') or ''
    why=('several targets' if len(t)!=1 else 'target not human' if not (sp=='Homo sapiens' or re.match(r'NM_|ENST',acc)) else 'not protein coding' if x.get('category')!='protein_coding' else
        'not a plain missense assay' if NOT_PLAIN.search(txt) or DESC.search(desc) else 'gain-of-function or drug assay' if GAIN.search(txt) else 'under 200 variants' if s['numVariants']<200 else 'no recorded loss-of-function mechanism' if not lof(g) else None)
    row=[g,s['urn'],s['urn'].split(':')[-1].split('-')[0],s['numVariants'],int(M[g]=={'loss of function'}),(s.get('license') or {}).get('shortName'),s['title'].replace('\n',' ')[:140]]
    (bad if why else out).append(row+([why] if why else []))
comb={o[2] for o in out if re.match(r'\d+-0-\d+$',o[1].split(':')[-1])}   # MaveDB marks combined sets of a study with -0-
for o in [o for o in out if o[2] in comb and '-0-' not in o[1]]: out.remove(o); bad.append(o+['part of a combined set'])
H='gene urn study n_variants lof_only licence title'.split()
for f,h,R in (('mavedb_candidates.csv',H,out),('mavedb_excluded.csv',H+['reason'],bad)):
    with open('g01/cikti/'+f,'w',newline='',encoding='utf-8') as q: w=csv.writer(q); w.writerow(h); w.writerows(sorted(R))
print(len(out),'sets',len({o[0] for o in out}),'genes',len({o[2] for o in out}),'studies; excluded',dict(collections.Counter(b[-1] for b in bad)),'rows',sum(o[3] for o in out))
