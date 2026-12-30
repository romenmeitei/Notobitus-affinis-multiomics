from raw56 import *
with tempfile.TemporaryDirectory() as d:
 p=Path(d)/'test.mzML'
 def spec(level,unit,t,fmt):
  s=f'<spectrum index="{level}" defaultArrayLength="3"><cvParam accession="MS:1000511" value="{level}"/><cvParam accession="MS:1000016" unitAccession="{unit}" value="{t}"/><cvParam accession="MS:1000744" value="258.1104"/><cvParam accession="MS:1000127"/>'
  for code,nums in [('1000514',[104.1071,104.1079,106]),('1000515',[15,20,1])]:
   b=array.array(fmt,nums).tobytes()
   if fmt=='d':b=zlib.compress(b)
   s+=f'<binaryDataArray><cvParam accession="MS:{code}"/><cvParam accession="MS:{1000523 if fmt=="d" else 1000521}"/><cvParam accession="MS:{1000574 if fmt=="d" else 1000576}"/><binary>{base64.b64encode(b).decode()}</binary></binaryDataArray>'
  return s+'</spectrum>'
 p.write_text('<mzML xmlns="urn:test">'+spec(1,'UO:0000010',30,'d')+spec(2,'UO:0000031',.51,'f')+'</mzML>')
 r=screen(p,Path(d))
 assert r['apex104']==(35,30) and r['local_points']==6 and r['local_passing_events']==1
 print('Synthetic test passed')
