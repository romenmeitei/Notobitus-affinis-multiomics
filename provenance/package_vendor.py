"""Stage four complete vendor directories after checking 96 known files. No upload."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import hashlib,csv,sys
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main(root,out):
    rows=list(csv.DictReader(Path(__file__).with_name('source_check.tsv').open(),delimiter='\t'))
    folders=sorted({r['folder'] for r in rows})
    if len(folders)!=4 or len(rows)!=96:raise ValueError('invalid manifest')
    for r in rows:
        p=root/r['folder']/r['file']
        if digest(p)!=r['SHA256']:raise ValueError(str(p))
    out.mkdir()
    with (out/'inventory.tsv').open('w',newline='') as f,(out/'SHA256SUMS').open('w') as sums:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['file','bytes','SHA256','baseline'])
        known={r['folder']+'/'+r['file']:r['SHA256'] for r in rows}
        for d in folders:
            if (root/d).is_symlink() or out.resolve().is_relative_to((root/d).resolve()):raise ValueError(d)
            archive=out/(d+'.zip')
            with ZipFile(archive,'x',ZIP_DEFLATED) as z:
                for p in sorted((root/d).rglob('*')):
                    if p.is_symlink():raise ValueError(p)
                    name=p.relative_to(root).as_posix()
                    z.write(p,name)
            with ZipFile(archive) as z:
                for i in z.infolist():
                    if i.is_dir():continue
                    with z.open(i) as src:h=hashlib.file_digest(src,'sha256').hexdigest()
                    if h!=known.pop(i.filename,h):raise ValueError(i.filename)
                    w.writerow([i.filename,i.file_size,h,'verified' if any(r['folder']+'/'+r['file']==i.filename for r in rows) else 'review extra file'])
            print(digest(archive),'',archive.name,file=sums)
        if known:raise ValueError('missing files')
    print('Check inventory and embedded metadata for identifiers before deposit.',out)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
