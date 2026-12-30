"""Verify original mzML files and optionally compare new targeted exports to the archive."""
from pathlib import Path,PureWindowsPath
import argparse,hashlib,json,subprocess,sys,zipfile
from reproduce import DATA,REF,verify

def compare_zip(a,b):
    with zipfile.ZipFile(a) as x, zipfile.ZipFile(b) as y:
        if sorted(x.namelist())!=sorted(y.namelist()):raise ValueError('Different member list')
        for n in x.namelist():
            old,new=x.read(n),y.read(n)
            if n.endswith('.json'):ok=json.loads(old)==json.loads(new)
            else:ok=old.replace(b'\r\n',b'\n')==new.replace(b'\r\n',b'\n')
            if not ok:raise ValueError('Review changed member '+n)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('project',type=Path,help='Parent of 01_mzML')
    ap.add_argument('--extract',action='store_true')
    args=ap.parse_args()
    verify()
    project=args.project.resolve()
    records=json.loads((REF/'Step59/expected.json').read_text())
    for role,r in records.items():
        path=project.joinpath(*PureWindowsPath(r['file']).parts)
        if not path.is_file():raise SystemExit('Missing '+str(path))
        with path.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=r['sha256']:raise ValueError(role+' differs')
        print('Verified',role)
    if args.extract:
        for n in (52,56,59,62):
            pattern=f'Step{n}_raw_*.zip'
            prior=set(project.glob(pattern))
            subprocess.run([sys.executable,str(REF/f'Step{n}'/f'raw{n}.py')],cwd=project,check=True)
            new,=set(project.glob(pattern))-prior
            old,=DATA.glob(pattern)
            compare_zip(old,new)
            print('Export content matched',n)
if __name__=='__main__':main()
