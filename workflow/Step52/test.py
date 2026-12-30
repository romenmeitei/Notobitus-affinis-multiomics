from raw52 import *
with tempfile.TemporaryDirectory() as d:
 p=Path(d)/'test.mzML'
 def spec(level,unit,t,fmt):
  s=f'<spectrum index="{level}" defaultArrayLength="3"><cvParam accession="MS:1000511" value="{level}"/><cvParam accession="MS:1000016" unitAccession="{unit}" value="{t}"/><cvParam accession="MS:1000744" value="104.1071"/>'
  for code,nums in [('1000514',[104.1071,104.1079,106]),('1000515',[15,20,1])]:
   b=array.array(fmt,nums).tobytes()
   if fmt=='d':b=zlib.compress(b)
   s+=f'<binaryDataArray><cvParam accession="MS:{code}"/><cvParam accession="MS:{1000523 if fmt=="d" else 1000521}"/><cvParam accession="MS:{1000574 if fmt=="d" else 1000576}"/><binary>{base64.b64encode(b).decode()}</binary></binaryDataArray>'
  return s+'</spectrum>'
 p.write_text('<mzML xmlns="urn:test">'+spec(1,'UO:0000010',30,'d')+spec(2,'UO:0000031',.51,'f')+'</mzML>')
 m,e,b=extract(p);assert m[0][-1]==15 and m[1][-1]==35 and m[0][1]==.5 and e[0][1]==.51 and len(b)==3
 print('Parser test passed')
