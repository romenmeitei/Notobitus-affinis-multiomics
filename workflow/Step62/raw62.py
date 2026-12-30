"""Stdlib only. Run from the project root. Original files are opened read-only."""
from pathlib import Path
import csv,hashlib,tempfile,sys,zipfile,json,bisect,zlib,base64,array,math
import xml.etree.ElementTree as ET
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
from pathlib import PureWindowsPath
def extract(p,role,d):
 ranges=[]
 with Path(__file__).with_name('targets.tsv').open() as src:
  masses=sorted(float(r['Sample_mz']) for r in csv.DictReader(src,delimiter='\t'))
 if len(masses)!=28:raise ValueError('Expected 28 targets')
 for mass in masses:
  lo,hi=mass-2.2,mass+2.2
  if ranges and lo<=ranges[-1][1]:ranges[-1][1]=max(ranges[-1][1],hi)
  else:ranges.append([lo,hi])
 n=ms2=points=0
 with (d/(role+'_scans.tsv')).open('w',newline='') as f,(d/(role+'_peaks.tsv')).open('w',newline='') as g:
  a,b=[csv.writer(u,delimiter='\t',lineterminator='\n') for u in (f,g)]
  a.writerow('index seconds level mode selected isolation lower upper charge energy exported'.split())
  b.writerow('index mz intensity'.split())
  for _,e in ET.iterparse(p,events=('end',)):
   if e.tag.split('}')[-1]!='spectrum':continue
   cv={r.get('accession'):r for r in e.findall('.//{*}cvParam')}
   def val(k):return cv['MS:'+k].get('value') if 'MS:'+k in cv else ''
   lev=int(val('1000511'));idx=e.get('index')
   t=float(val('1000016'))*{'UO:0000031':60,'UO:0000010':1}[cv['MS:1000016'].get('unitAccession')]
   mode='centroid' if 'MS:1000127' in cv else 'profile' if 'MS:1000128' in cv else 'unknown'
   pre=float(val('1000744') or val('1000827') or 0)
   take=lev==2 and (any(l<=pre<=h for l,h in ranges) or not pre)
   n+=int(lev==1);ms2+=int(take)
   num=0
   if lev==1 or take:
    mz,it=data(e)
    if any(j>k for j,k in zip(mz,mz[1:])):raise ValueError('Unsorted spectrum')
    for l,h in ([(0,float('inf'))] if take else ranges):
     for j in range(bisect.bisect_left(mz,l),bisect.bisect_right(mz,h)):
      if it[j]>0:b.writerow([idx,mz[j],it[j]]);num+=1
    if lev==1:points+=num
   a.writerow([idx,t,lev,mode,*[val(k) for k in ['1000744','1000827','1000828','1000829','1000041','1000045']],num])
   e.clear()
 return n,ms2,points
def main():
 ref=json.loads(Path(__file__).with_name('expected.json').read_text())
 audit={}
 with tempfile.TemporaryDirectory() as td:
  d=Path(td)
  for role,r in ref.items():
   p=Path(*PureWindowsPath(r['file']).parts[-3:])
   with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
   if h!=r['sha256']:raise ValueError('File differs from archive: '+str(p))
   n,m,v=extract(p,role,d)
   if n!=r['MS1_scans'] or not v:raise ValueError(role)
   audit[role]=dict(sha256=h,MS1=n,selected_MS2=m,MS1_points=v)
   print(role,n,'MS1 scans,',m,'selected MS2 scans,',v,'local MS1 points')
  (d/'targets.tsv').write_bytes(Path(__file__).with_name('targets.tsv').read_bytes())
  (d/'audit.json').write_text(json.dumps(audit,indent=2))
  with tempfile.NamedTemporaryFile(prefix='Step62_raw_',suffix='.zip',dir='.',delete=False) as f:path=Path(f.name)
  with zipfile.ZipFile(path,'w',8) as z:
   for p in d.iterdir():z.write(p,p.name)
  with zipfile.ZipFile(path) as z:
   if z.testzip() or len(z.namelist())!=6:raise ValueError('ZIP verification failed')
  print('Verified result',path)
if __name__=='__main__':main()
