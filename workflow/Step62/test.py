from raw62 import *
with tempfile.TemporaryDirectory() as d:
 p=Path(d)/'test.mzML'
 def spec(level,unit,t,fmt):
  s=f'<spectrum index="{level}" defaultArrayLength="3"><cvParam accession="MS:1000511" value="{level}"/><cvParam accession="MS:1000016" unitAccession="{unit}" value="{t}"/><cvParam accession="MS:1000744" value="104.1071"/>'
  for code,nums in [('1000514',([336.3266,338.342688,340.3579] if t in (570,9.5) else [104.1071,104.1079,106])),('1000515',[15,20,1])]:
   b=array.array(fmt,nums).tobytes()
   if fmt=='d':b=zlib.compress(b)
   s+=f'<binaryDataArray><cvParam accession="MS:{code}"/><cvParam accession="MS:{1000523 if fmt=="d" else 1000521}"/><cvParam accession="MS:{1000574 if fmt=="d" else 1000576}"/><binary>{base64.b64encode(b).decode()}</binary></binaryDataArray>'
  return s+'</spectrum>'
 p.write_text('<mzML xmlns="urn:test">'+spec(1,'UO:0000010',30,'d')+spec(2,'UO:0000031',.51,'f')+'</mzML>')

 assert extract(p,'POS_blank',Path(d))==(1,0,0)
 p.write_text('<mzML>'+spec(1,'UO:0000010',570,'d')+spec(2,'UO:0000031',9.5,'f').replace('104.1071','338.342688')+'</mzML>')
 assert extract(p,'POS_sample',Path(d))==(1,1,3)
 rows=list(csv.DictReader((Path(d)/'POS_sample_peaks.tsv').open(),delimiter='\t'))
 assert len(rows)==6 and [float(i['intensity']) for i in rows]==[15,20,1]*2
 print('Synthetic tests passed')
 import os,shutil,subprocess
 dest=Path(d)/'01_mzML'/'positive'
 dest.mkdir(parents=True)
 for n in ['raw62.py','targets.tsv']:shutil.copy(Path(__file__).with_name(n),d)
 ref={}
 for role in ['POS_sample','POS_blank']:
  f=dest/(role+'.mzML');shutil.copy(p,f)
  ref[role]=dict(file=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),MS1_scans=1)
 (Path(d)/'expected.json').write_text(json.dumps(ref))
 subprocess.run([sys.executable,'raw62.py'],cwd=d,check=True)
 with zipfile.ZipFile(next(Path(d).glob('Step62_raw_*.zip'))) as z:
  assert len(z.namelist())==6 and z.testzip() is None
 print('End-to-end synthetic test passed')
