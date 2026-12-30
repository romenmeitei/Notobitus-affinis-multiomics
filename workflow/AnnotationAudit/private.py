"""Run from a trusted repository with two private input archives."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import csv, hashlib, sys, subprocess, shutil
D=Path(__file__).resolve().parent
B=D.parent/'Step54B'
def sha(b):return hashlib.sha256(b).hexdigest()
def check(flag,msg):
    if not flag:raise ValueError(msg)
def run(*args): subprocess.run(args,cwd=work,check=True)
def extract(z,prefix):
    for n in z.namelist():
        if n.startswith(prefix) and n.endswith('.zip'):
            with (src/Path(n).name).open('xb') as f:f.write(z.read(n))
if len(sys.argv)!=3 or not __debug__:sys.exit('python private.py PRIVATE_FOLDER NEW_OUTPUT')
private,work=map(lambda x:Path(x).resolve(),sys.argv[1:])
work.mkdir()
for line in (B/'inputs.sha256').read_text().splitlines():
    h,n=line.split()
    p=(D.parents[1]/'inputs' if n.startswith('Step54') else private)/n
    shutil.copyfile(p,work/n)
    check(sha((work/n).read_bytes())==h,n)
src=work/'sources'
src.mkdir()
with ZipFile(work/'Notobitus_Final_Publication_Dataset_Audit_v1.zip') as dataset:
    old=ZipFile(BytesIO(dataset.read('prior_audits/SIRIUS_Combined_Full_Library_Master_Audit_v1.zip')))
extract(old,'source_archives/SIRIUS_NEG')
extract(ZipFile(BytesIO(old.read('source_archives/SIRIUS_POS_Full_Library_Master_Audit_v1.zip'))),'source_archives/')
run(sys.executable,D/'consolidate_sirius.py',src,'newout')
new=ZipFile(next((work/'newout').glob('*Combined*.zip')))
step=work/'Step54'
step.mkdir()
for p in [*B.glob('*.py'),B/'perm.cpp']:shutil.copy(p,step)
run('g++','-O3','-shared','-fPIC','-std=c++17','Step54/perm.cpp','-o','perm.so')
for n in ('audit','summary','references','nulltest'):
    run(sys.executable,'Step54/'+n+'.py','Step54_queries_qkxzovhd.zip')
rows=[]
def compare(n,a,b):
    check(a==b,n)
    rows.append((n,sha(a),sha(b)))
for p in sorted(B.glob('*.tsv')):compare(p.name,p.read_bytes(),(step/p.name).read_bytes())
for n in sorted(old.namelist()):
    if n.startswith('tables/'):compare(n,old.read(n),new.read(n))
check(len(rows)==20,'table count')
with (work/'matches.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['Table','Archived_SHA256','Rebuilt_SHA256'])
    w.writerows(rows)
if (D/'matches.tsv').exists():check((work/'matches.tsv').read_bytes()==(D/'matches.tsv').read_bytes(),'release hashes')
print('20 byte-identical tables')
