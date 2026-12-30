"""Windows Python 3.12. No downloads. Run from the parent of 01_mzML."""
from pathlib import Path,PureWindowsPath
import os,sys,csv,json,subprocess,tempfile,zipfile,hashlib,shutil,math,argparse,re
import xml.etree.ElementTree as ET
D=Path(__file__).resolve().parent
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,rows):
    if not rows:return
    with p.open('x',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def console(arg):
    if arg:return Path(arg).resolve(strict=True)
    candidates=[]
    for exe in ['mzmine_console.exe','mzmine-console.exe']:
        path=shutil.which(exe)
        if path:candidates.append(Path(path))
        for key in ['ProgramFiles','LOCALAPPDATA','ProgramW6432','ProgramFiles(x86)']:
            if key in os.environ:
                for sub in ['', 'Programs']:
                    base=Path(os.environ[key])/sub
                    for pattern in ['*mzmine*/','*mzmine*/*mzmine*/']:
                        candidates.extend(base.glob(pattern+exe))
    found=sorted(set(p.resolve() for p in candidates if p.is_file()))
    if len(found)!=1:raise SystemExit('Use --exe with the full path of mzmine_console.exe. Candidates: '+str(found))
    return found[0]
def prepare(root,out,pol):
    template=D/(pol+'_Pilot_A_Alignment_GapFilling.mzbatch.xml')
    tree=ET.parse(template)
    steps=tree.findall('.//batchstep')
    assert len(steps)==10 and tree.getroot().get('mzmine_version')=='4.11.15'
    proj=out/(pol+'_fresh.mzmine')
    def sub(v):
        if v and v.startswith('INPUT_ROOT/'):return str(root/'01_mzML'/v.split('/',1)[1])
        if v and v.startswith('OUTPUT_ROOT/'):return str(proj)
        return v
    for e in tree.iter():
        e.text=sub(e.text)
        for k,v in list(e.attrib.items()):e.set(k,sub(v))
    assert tree.find('.//current_file').text==str(proj)
    assert all(Path(x.text).is_file() for x in steps[0].findall('.//file'))
    b=out/(pol+'.mzbatch');tree.write(b,encoding='utf-8',xml_declaration=True)
    return b,proj
def parse(path,pol):
    with zipfile.ZipFile(path) as z:
        names=[x for x in z.namelist() if x.lower().endswith('_data.xml') and 'gapfilled' in re.sub('[^a-z]','',x.lower())]
        if len(names)!=1:raise ValueError('Expected one gap-filled list, got '+str(len(names)))
        rows={}
        with z.open(names[0]) as f:
            for _,row in ET.iterparse(f):
                if row.tag!='row':continue
                k=row.attrib['id']
                if k in rows:raise ValueError('Duplicate row ID')
                r={'id':k}
                for side in ['Sample','Blank']:
                    r[side+'_state']='MISSING'
                    for col in ['mz','rt','area','height']:r[side+'_'+col]=''
                for feature in row.findall('feature'):
                    name=feature.attrib['rawdatafile'].lower()
                    side='Sample' if 'powder' in name else 'Blank' if 'solvent' in name else None
                    if not side or r[side+'_state']!='MISSING':raise ValueError('Unexpected file assignment')
                    types={e.get('type'):(e.text or '').strip() for e in feature.findall('datatype')}
                    r[side+'_state']=types.get('feature_state','UNKNOWN').upper()
                    for col in ['mz','rt','area','height']:r[side+'_'+col]=types.get(col,'')
                rows[k]=r;row.clear()
    if not rows or not any(r['Sample_area'] for r in rows.values()):raise ValueError('No sample areas')
    return rows
def equal(a,b):
    if a==b:return True
    try:return math.isclose(float(a),float(b),rel_tol=1e-6,abs_tol=1e-7)
    except (ValueError,TypeError):return False
def compare(ref,new):
    diff=[]
    for k,r in ref.items():
        bad=['absent'] if k not in new else [c for c,v in r.items() if c!='id' and not equal(v,new[k].get(c))]
        if bad:diff.append(dict(id=k,fields=' '.join(bad)))
    return diff
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--exe');ap.add_argument('--prepare-only',action='store_true')
    ap.add_argument('--saved-only',action='store_true',help='Inspect previously reproduced projects without starting MZmine')
    args=ap.parse_args()
    root=Path.cwd().resolve()
    for v in json.loads((D/'expected.json').read_text()).values():
        p=root.joinpath(*PureWindowsPath(v['file']).parts)
        if not p.is_file() or digest(p)!=v['sha256']:raise SystemExit('Missing or changed '+p.name)
    out=Path(tempfile.mkdtemp(dir=root,prefix='MZR_'));print('Run folder',out,flush=True)
    share=out/'review';share.mkdir()
    hist=read(D/'historical.csv');checks=[]
    for r in hist:
        p=root/r['path'];h=digest(p) if p.is_file() else ''
        checks.append(dict(path=r['path'],sha256=h,match=h==r['sha256']))
    save(share/'history.csv',checks)
    if not args.prepare_only and not args.saved_only:
        exe=console(args.exe);print('Console',exe)
    report={}
    for pol in ['NEG','POS']:
        status=report[pol]={}
        batch,project=prepare(root,out,pol)
        if args.prepare_only:continue
        prior=root/next(r['path'] for r in hist if r['path'].endswith(pol+'_Pilot_A_aligned_gapfilled.mzmine'))
        prev=root/'10_quality_control'/'Independent_MZmine_Reproduction_v1'/pol/(pol+'_Pilot_A_Reproduced.mzmine')
        if not args.saved_only:
            with (out/(pol+'.log')).open('wb') as log:
                status['exit']=subprocess.run([str(exe),'-b',str(batch)],stdout=log,stderr=subprocess.STDOUT,cwd=out).returncode
            text=(out/(pol+'.log')).read_bytes().decode('utf8','ignore')
            status['version_mentions']=sorted(set(re.findall(r'(?i)mzmine[ v:=-]+(\d+\.\d+\.\d+)',text)))
        else:project=prev
        ref={r['Feature_ID']:{k:v for k,v in r.items() if k.startswith(('Sample_','Blank_')) and k.split('_')[1] in ['state','mz','rt','area','height']} for r in read(D/'retained.csv') if r['Stable_Feature_ID'].startswith(pol)}
        matrices={}
        for label,p in [('historical',prior),('saved' if args.saved_only else 'fresh',project)]:
            if not p.exists():status[label]='missing';continue
            try:
                with zipfile.ZipFile(p) as z:
                    if z.testzip():raise ValueError('ZIP integrity')
                    status[label+'_lists']=[Path(n).name for n in z.namelist() if n.lower().endswith('_data.xml')]
                rows=matrices[label]=parse(p,pol)
                save(share/(pol+'_'+label+'.csv'),list(rows.values()))
                diff=compare(ref,rows);save(share/(pol+'_'+label+'_retained_diff.csv'),diff)
                status[label]=dict(rows=len(rows),retained=len(ref),retained_equal=len(ref)-len(diff),project_sha256=digest(p))
            except Exception as e:status[label]='Inspect locally: '+type(e).__name__;print(pol,label,str(e))
        if len(matrices)==2:
            a,b=matrices.values();bad=compare(a,b)
            save(share/(pol+'_all_diff.csv'),bad)
            status['full_table']=dict(different_or_missing=len(bad),extra=len(b.keys()-a.keys()))
        print(pol,status,flush=True)
    if args.prepare_only:return
    (share/'summary.json').write_text(json.dumps(report,indent=2))
    package=out/'MZReplay_review.zip'
    with zipfile.ZipFile(package,'x',8) as z:
        for p in share.iterdir():z.write(p,p.name)
    with zipfile.ZipFile(package) as z:assert not z.testzip()
    print('Review archive (may contain incomplete runs)',package)
if __name__=='__main__':main()
