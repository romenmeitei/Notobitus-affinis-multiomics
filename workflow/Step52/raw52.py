"""Stdlib only. Run from the project root. Original files are opened read-only."""
from pathlib import Path
import csv,hashlib,tempfile,sys,zipfile,json,bisect,zlib,base64,array,math
import xml.etree.ElementTree as ET
targets={'choline':104.10710397550646,'GPC':258.11044290946694,'GPC_Na':280.09246350319665,'adenine':136.06204104489984,'F0058':119.03494359340344,'LPC18_1':522.3554880911338,'LPC16_1':494.3244859255067,'headgroup184':184.07332}
expected={'Rojen_powder_MS2.mzML':('5f6f4801d3f1400fa2e6a9e2c7ef44785faa04ddd92ff9cff7c0ca3f20b1637d',404),'Solvent_MS2.mzML':('c52be827d7f1c6f392aa06439243fac9342d5007992c8574ea44317d146f6719',412)}
def data(e):
 d={}
 for b in e.findall('.//{*}binaryDataArray'):
  codes={r.get('accession') for r in b.findall('{*}cvParam')}
  key='mz' if 'MS:1000514' in codes else 'i' if 'MS:1000515' in codes else ''
  if not key:continue
  if not codes&{'MS:1000574','MS:1000576'} or not codes&{'MS:1000521','MS:1000523'}:raise ValueError('Unsupported binary encoding')
  raw=base64.b64decode(b.findtext('{*}binary') or '')
  if 'MS:1000574' in codes and raw:raw=zlib.decompress(raw)
  v=array.array('d' if 'MS:1000523' in codes else 'f');v.frombytes(raw)
  if sys.byteorder!='little':v.byteswap()
  if len(v)!=int(e.get('defaultArrayLength')):raise ValueError('Unexpected array length')
  d[key]=v
 if not int(e.get('defaultArrayLength')):return [],[]
 return d['mz'],d['i']
def extract(p):
 ms=[];events=[];peaks=[]
 for _,e in ET.iterparse(p,events=('end',)):
  if e.tag.split('}')[-1]!='spectrum':continue
  cv={r.get('accession'):r for r in e.findall('.//{*}cvParam')}
  def val(x):return cv['MS:'+x].get('value') if 'MS:'+x in cv else ''
  level=int(val('1000511'));unit=cv['MS:1000016'].get('unitAccession')
  rt=float(val('1000016'))*{'UO:0000031':1,'UO:0000010':1/60}[unit]
  idx=e.get('index');rep='centroid' if 'MS:1000127' in cv else 'profile' if 'MS:1000128' in cv else 'unknown'
  if level==1:
   mz,it=data(e)
   if any(a>b for a,b in zip(mz,mz[1:])):raise ValueError('Unsorted mz')
   for k,t in targets.items():
    for tol in (5,10,20):
     w=t*tol/1e6;lo=bisect.bisect_left(mz,t-w);hi=bisect.bisect_right(mz,t+w)
     ix=max(range(lo,hi),key=it.__getitem__,default=None)
     ms.append([idx,rt,rep,k,t,tol,hi-lo,mz[ix] if ix is not None else '',it[ix] if ix is not None else 0,sum(it[lo:hi])])
  if level==2:
   pre=float(val('1000744') or val('1000827') or 0)
   if any(abs(pre-t)<.05 for t in targets.values()):
    events.append([idx,rt,rep,pre,val('1000045'),val('1000827'),val('1000828'),val('1000829')])
    mz,it=data(e)
    peaks.extend([idx,u,v] for u,v in zip(mz,it) if v>0)
  e.clear()
 return ms,events,peaks
def main():
 root=Path('01_mzML/positive')
 out=Path(tempfile.mkdtemp(prefix='Step52_raw_',dir='.'))
 def save(n,h,rows):
  with (out/n).open('w',newline='') as f:
   w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(rows)
 for n,(digest,count) in expected.items():
  p=root/n
  with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
  if h!=digest:raise ValueError('File differs from archived hash: '+n)
  ms,ev,peaks=extract(p)
  if len(ms)!=count*len(targets)*3:raise ValueError('Unexpected MS1 scan count')
  print(n,count,'MS1 scans,',len(ev),'targeted MS2 scans')
  save(p.stem+'_MS1.tsv','Index RT_min Mode Target Target_mz ppm Points Max_mz Max_intensity Sum_intensity',ms)
  save(p.stem+'_events.tsv','Index RT_min Mode Precursor CE Isolation_target Lower_offset Upper_offset',ev)
  save(p.stem+'_peaks.tsv','Index mz Intensity',peaks)
 (out/'verified.json').write_text(json.dumps(expected,indent=2))
 with zipfile.ZipFile(out.with_suffix('.zip'),'w',8) as z:
  for f in out.iterdir():z.write(f,f.name)
 with zipfile.ZipFile(out.with_suffix('.zip')) as z:
  if z.testzip():raise ValueError('ZIP failed')
 print('Verified result:',out.with_suffix('.zip').resolve())
if __name__=='__main__':main()
