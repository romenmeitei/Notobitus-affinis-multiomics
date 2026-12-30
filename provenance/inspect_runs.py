"""Record source fingerprints and acquisition data from verified project mzML files."""
from pathlib import Path, PureWindowsPath
import csv,sys,hashlib,json,xml.etree.ElementTree as ET
from collections import Counter
D=Path(__file__).resolve().parent
project=Path(sys.argv[1])
ref=json.loads((D.parent/'workflow/Step59/expected.json').read_text())
rows=[];files=[]
for role,entry in sorted(ref.items()):
    path=project.joinpath(*PureWindowsPath(entry['file']).parts)
    with path.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==entry['sha256']
    levels=Counter();soft={};sources=[];modes=set();processing=[]
    for _,e in ET.iterparse(path):
        k=e.tag.split('}')[-1]
        if k=='sourceFile':
            name=Path(e.get('location')).parent.name
            sources.append([role,name,'AcqData/'+e.get('name'),e.find('{*}cvParam[@name="SHA-1"]').get('value')])
        if k=='software':soft[e.get('id')]=e.get('version')
        if k=='processingMethod':processing.extend(v.get('name') for v in e if v.get('name'))
        if k=='spectrum':
            c={v.get('accession'):v.get('value') for v in e.findall('{*}cvParam')}
            assert ('MS:1000130' if role.startswith('POS') else 'MS:1000129') in c
            levels[c['MS:1000511']]+=1
            modes.add('centroid' if 'MS:1000127' in c else 'other')
            e.clear()
    assert levels['1']==entry['MS1_scans'] and len(sources)==24
    files.extend(sources)
    rows.append([role,path.name,path.stat().st_size,entry['sha256'],levels['1'],levels['2'],','.join(sorted(modes)),soft.get('pwiz'),soft.get('MassHunter'),' | '.join(processing)])
for n,header,data in [('runs','role file bytes SHA256 MS1 MS2 modes ProteoWizard MassHunter processing',rows),('vendor','role folder relative_path SHA1',files)]:
    with (D/(n+'.tsv')).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header.split());w.writerows(data)
