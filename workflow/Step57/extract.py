from pathlib import Path
import sys,csv,hashlib,zipfile,json,io
D=Path(__file__).resolve().parent/'inputs'
a,b=map(Path,sys.argv[1:])
assert [hashlib.sha256(p.read_bytes()).hexdigest() for p in (a,b)]==['3a18d38446ee92cd981bada67c4778e2d245c589c9a3f4773a43bd1ec030f0b9','0acbae8ef658c5be7e6e4dd2892c6b6b5ebcbfe5ea7e845a79910bd172ac7dab']
exclude=set(json.loads(zipfile.ZipFile(b).read('Background_Sensitivity_v1/Audit.json'))['excluded_ids'])
data=csv.DictReader(io.StringIO(zipfile.ZipFile(a).read('tables/Publication_1780_Feature_Evidence.csv').decode('utf-8-sig')))
with (D/'areas.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['Feature','Area','flag'])
 for r in data:
  i=r['Stable_Feature_ID']
  if i.startswith('POS_'):w.writerow([i,r['Sample_area'],int(i in exclude)])
