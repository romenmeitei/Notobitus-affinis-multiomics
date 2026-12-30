"""Parse original review ZIP and export templates without workstation paths."""
import csv,xml.etree.ElementTree as ET,zipfile,hashlib,sys,io,re
from pathlib import Path,PureWindowsPath
D=Path(__file__).resolve().parent
with zipfile.ZipFile(sys.argv[1]) as z, (D/'batches.tsv').open('w',newline='') as f:
    writer=csv.writer(f,delimiter='\t',lineterminator='\n')
    writer.writerow('file original_SHA256 release steps modules parameter_fingerprint'.split())
    for r in csv.DictReader(io.StringIO(z.read('inventory.tsv').decode('utf8')),delimiter='\t'):
        n=r['relative_file']
        if not n.endswith('.mzbatch'):continue
        raw=z.read(n);assert hashlib.sha256(raw).hexdigest()==r['sha256']
        root=ET.fromstring(raw)
        for e in root.iter():
            e.attrib.pop('relative_path',None)
            for child in list(e):
                if child.tag=='last_file':e.remove(child)
            def replace(v):
                if not v or not re.match(r'^[A-Za-z]:',v):return v
                p=PureWindowsPath(v)
                if p.suffix=='.mzML':return 'INPUT_ROOT/'+p.parent.name+'/'+p.name
                if p.suffix=='.mzmine':return 'OUTPUT_ROOT/'+Path(n).stem+'.mzmine'
                raise ValueError('Unexpected absolute path')
            e.text=replace(e.text)
            for k in e.attrib:e.set(k,replace(e.get(k)))
        version=next(e.get('mzmine_version') for e in root.iter() if e.get('mzmine_version'))
        steps=list(root.iter('batchstep'))
        dest=D/'batches'/(Path(n).name+'.xml')
        ET.ElementTree(root).write(dest,encoding='utf-8',xml_declaration=True)
        data=''.join(ET.canonicalize(ET.tostring(e,encoding='unicode'),strip_text=True) for e in steps if 'ProjectSave' not in e.get('method',''))
        writer.writerow([Path(n).name,r['sha256'],version,len(steps),' | '.join(e.get('module_name','') for e in steps),hashlib.sha256(data.encode()).hexdigest()])
