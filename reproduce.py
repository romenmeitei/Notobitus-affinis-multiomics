"""Replay archived computations without writing to reference folders."""
from pathlib import Path
import argparse, csv, hashlib, json, math, os, shutil, subprocess, sys, tempfile, zipfile
ROOT = Path(__file__).resolve().parent
REF = ROOT/'workflow'
DATA = ROOT/'inputs'

def verify():
    files = (ROOT/'SHA256SUMS').read_text().splitlines()
    for line in files:
        expected, name = line.split('  ',1)
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=expected:
            raise ValueError('Checksum mismatch '+name)
    if not files:raise ValueError('Empty manifest')
    print('Verified',len(files),'files',flush=True)

def compare(ref, actual):
    def rows(p):
        with p.open(encoding='utf-8-sig',newline='') as f:
            return list(csv.reader(f,delimiter='\t'))
    x,y=rows(ref),rows(actual)
    if len(x)!=len(y):raise ValueError(f'{ref.name}: different row counts {len(x)} vs {len(y)}')
    for i,(a,b) in enumerate(zip(x,y),1):
        if len(a)!=len(b):raise ValueError(f'{ref.name}: width at row {i}')
        for j,(s,t) in enumerate(zip(a,b),1):
            if s==t:continue
            try:
                if math.isclose(float(s),float(t),rel_tol=1e-7,abs_tol=1e-8):continue
            except ValueError:pass
            raise ValueError(f'{ref.name} row {i} field {j}: {s[:50]!r} != {t[:50]!r}')

def replay(out):
    def src(pattern):
        p,=DATA.glob(pattern)
        return str(p)
    out.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,MPLBACKEND='Agg',PYTHONUTF8='1',PYTHONHASHSEED='0',OPENBLAS_NUM_THREADS='1',MPLCONFIGDIR=str(out/'.mpl'))
    env.pop('PYTHONOPTIMIZE',None)
    def execute(folder,script,*args):
        with (folder/'replay.log').open('a',encoding='utf8') as log:
            code=subprocess.call([sys.executable,script,*args],cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT)
        if code:raise RuntimeError(str(folder)+'/'+script+' failed. See replay.log')
    results={}
    generated={}
    links=[]
    def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    def job(step,outputs,*commands):
        step='Step'+step
        print(step,flush=True)
        folder=out/step
        shutil.copytree(REF/step,folder)
        outputs=[s+'.tsv' for s in outputs.split()]
        for n in outputs:(folder/n).unlink()
        # Feed matching upstream tables forward, after comparison with their archived values.
        for p in folder.rglob('*.tsv'):
            source=generated.get(digest(p))
            if source:
                shutil.copyfile(source,p)
                links.append([str(source.relative_to(out)),str(p.relative_to(out))])
        for cmd in commands:execute(folder,*cmd)
        for n in outputs:compare(REF/step/n,folder/n)
        for n in outputs:generated[digest(REF/step/n)]=folder/n
        results[step]=outputs
    archive=src('Step47B*')
    folder=out/'Step44'
    shutil.copytree(REF/'Step44',folder)
    base=folder/'08_choline_pathway'
    with zipfile.ZipFile(archive) as z:
        for name in z.namelist():
            if name.startswith(('Integrated_Domain_','Step43_')):z.extract(name,base)
        shutil.copy(REF/'Step43'/'Step43.py',folder)
        execute(folder,'Step43.py')
        archived=base/'Step43_loq3ilcd'
        rebuilt,=[p for p in base.glob('Step43_*') if p!=archived]
        compare(archived/'Step43.tsv',rebuilt/'Step43.tsv')
        results['Step43']=['Step43.tsv']
        shutil.copy(rebuilt/'Step43.tsv',archived)
        execute(folder,'Step44.py')
        new,=base.glob('Step44_*')
        for n in ('Domain_hits.tsv','Domain_pairs.tsv'):
            p=folder/n
            p.write_bytes(z.read(next(k for k in z.namelist() if k.endswith('/'+n))))
            compare(p,new/n)
    results['Step44']=['Domain_hits.tsv','Domain_pairs.tsv']
    job('47C','membership alignment_qc columns core_identity species',['build.py',archive])
    panel=out/'panels.zip'
    with zipfile.ZipFile(panel,'w',8) as z:
        for p in (out/'Step47C').rglob('*'):
            if p.is_file():z.write(p,p.relative_to(out))
    main,fixed=src('Step48*'),src('Step49B*')
    job('49','runs placements topology_RF bipartitions',['analyse.py',main])
    job('49B','identities boundaries columns common_sites distance_check',['check.py',archive,str(panel)])
    job('49C','audit splits support',['analyse.py',main,fixed])
    master,chrom,submit=src('Notobitus_Final*'),src('Notobitus_Dual*'),src('Notobitus_affinis*')
    job('50','signals sensitivity',['recalculate.py',master,src('Background*')],['draw.py'])
    job('51','area_check',['check.py',chrom,submit,master])
    job('52','stress coelution fragment_screen',['analyse.py',str(DATA)],['figure.py'])
    job('53','products windows correlations events',['analyse.py',src('Step52*')])
    job('55','grid omit_one scans',['analyze.py',src('Step52*')])
    job('56','features products',['archive.py',master,src('Step54*')])
    job('56B','passing traces sensitivity coverage local_events neighbors',['check.py',src('Step56*')])
    job('57','evidence scenarios node_audit',['analyze.py'])
    job('58','inventory coverage evidence profiles priority mass134',['analyze.py'])
    job('59','relationships features spectra positive_events',['archive.py',master,src('Step54*'),src('Step56*')])
    job('59B','summary series windows events',['analyze.py',src('Step59*')])
    job('60','summary profiles groups decisions',['analyze.py'])
    job('61','lipid_review profiles sensitivity product_checks amide_exclusions',['analyze.py'])
    job('62','targets precursor_hits',['archive.py',master,src('Step56*')])
    job('62B','audit events matched_energy sensitivity windows sample_traces blank_traces',['analyze.py',src('Step62*')])
    job('63','inventory priority summary',['build.py'])
    job('64','subsets minimal influence',['check.py'],['figure.py'])
    job('65','yeast powder external_mass comparison grid ranks powder_rank',['analyze.py'],['figure.py'])
    job('66','runs per_run screen crosswalk apices leave_one_blank_out',['analyze.py'],['peaks.py'])
    (out/'links.json').write_text(json.dumps(links,indent=2))
    (out/'verified.json').write_text(json.dumps(results,indent=2))
    print('PASS',len(results),'stages,',sum(map(len,results.values())),'tables')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--verify-only',action='store_true')
    cli.add_argument('--out',type=Path)
    options=cli.parse_args()
    verify()
    if not options.verify_only:
        if options.out:replay(options.out.resolve())
        else:
            with tempfile.TemporaryDirectory() as td:replay(Path(td)/'replay')
