"""Step 6. Seal the plan: SHA-256 of the document, code and design files, and build the registration package."""
import hashlib,os,zipfile,shutil,datetime,csv
O='g01/onkayit/'; sha=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest()
assert not os.path.exists(O+'REGISTERED.txt'),'already registered'; assert '@@' not in open(O+'PREREGISTRATION.md',encoding='utf-8').read()
CODE=['g01/kod/'+f for f in sorted(os.listdir('g01/kod')) if f.endswith('.py')]+['g01/kod/indirilecek.txt']
DES=['g01/cikti/'+f for f in ('variants.csv','exposure.csv','vep.csv','mavedb_candidates.csv','mavedb_excluded.csv','mavedb_sets.csv','mavedb_measured.csv')]+['veri/BLOSUM62.txt']
open(O+'CODE_SHA256.txt','w',encoding='utf-8',newline='\n').write(''.join(f'{sha(p)}  {p}\n' for p in CODE+DES))
open(O+'PREREGISTRATION.sha256','w',encoding='utf-8',newline='\n').write(f'{sha(O+"PREREGISTRATION.md")}  PREREGISTRATION.md\n')
shutil.copy('g01/cikti/simulation.txt',O+'simulation_output.txt'); shutil.copy('g01/cikti/estimator_check.txt',O+'estimator_check.txt'); shutil.copy('g01/cikti/result_dry.txt',O+'dry_run_output.txt')
os.makedirs('osf_yukle_g01',exist_ok=True); shutil.copy(O+'PREREGISTRATION.md','osf_yukle_g01/PREREGISTRATION.md')
NOT={'g01/cikti/vep.csv'}   # third-party predictor scores: hash only, rebuilt by vep_covariates.py
with zipfile.ZipFile('osf_yukle_g01/g01_package.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in CODE+DES:
        if p not in NOT: z.write(p,p)
    for f in ('PREREGISTRATION.md','PREREGISTRATION.sha256','CODE_SHA256.txt','literature_search.md','data_access_log.csv','simulation_output.txt','estimator_check.txt','dry_run_output.txt'): z.write(O+f,f)
print(open(O+'PREREGISTRATION.sha256').read().strip(),round(os.path.getsize('osf_yukle_g01/g01_package.zip')/1e6,1),'MB')
