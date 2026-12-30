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
M=targets['choline']
def screen(p,folder):
 counts=[0,0,0,0,0];apex=(0,0)
 with (folder/(p.stem+'_events.tsv')).open('w',newline='') as f,(folder/(p.stem+'_local.tsv')).open('w',newline='') as g:
  ev,local=[csv.writer(u,delimiter='\t',lineterminator='\n') for u in (f,g)]
  ev.writerow('index seconds mode selected isolation lower upper charge energy base_intensity product104 intensity ppm pct_base primary'.split())
  local.writerow('index seconds level mz intensity'.split())
  for _,e in ET.iterparse(p,events=('end',)):
   if e.tag.split('}')[-1]!='spectrum':continue
   cv={r.get('accession'):r for r in e.findall('.//{*}cvParam')}
   def val(x):return cv['MS:'+x].get('value') if 'MS:'+x in cv else ''
   lev=int(val('1000511'));idx=e.get('index')
   t=float(val('1000016'))*{'UO:0000031':60,'UO:0000010':1}[cv['MS:1000016'].get('unitAccession')]
   mode='centroid' if 'MS:1000127' in cv else 'other'
   if lev in (1,2):
    counts[lev-1]+=1
    if lev==2 or 16<=t<=46:
     if mode!='centroid':raise ValueError('Non-centroid scan '+idx)
     mz,it=data(e)
     if len(mz)!=len(it):raise ValueError(idx)
     hits=[]
     for x,y in zip(mz,it):
      if y<=0:continue
      if 16<=t<=46:
       local.writerow([idx,t,lev,x,y]);counts[2]+=1
      if abs(x-M)<=M*20e-6:hits.append((y,x))
     if lev==1:
      apex=max(apex,(sum(y for y,x in hits if abs(x-M)<=M*10e-6),t))
     else:
      sel=val('1000744');iso=val('1000827');pre=float(sel or iso or 0)
      base=max(it,default=0)
      y,x=max([(v,u) for v,u in hits if abs(u-M)<=M*10e-6] or hits,default=(0,None));ppm=1e6*(x/M-1) if x else ''
      pct=100*y/base if base>0 else 0
      ok=pre>M+1 and any(abs(u-M)<=M*10e-6 and v>=base*.01 for v,u in hits)
      counts[3]+=int(ok);counts[4]+=int(ok and 16<=t<=46)
      ev.writerow([idx,t,mode,sel,iso,val('1000828'),val('1000829'),val('1000041'),val('1000045'),base,x,y,ppm,pct,int(ok)])
   e.clear()
 return dict(zip(['MS1','MS2','local_points','passing_events','local_passing_events'],counts),apex104=apex)
def main():
 root=Path('01_mzML/positive')
 for n,(h,count) in expected.items():
  with (root/n).open('rb') as f:
   if hashlib.file_digest(f,'sha256').hexdigest()!=h:raise ValueError('Unexpected file '+n)
 with tempfile.TemporaryDirectory() as td:
  d=Path(td);report={}
  for n,(h,count) in expected.items():
   r=screen(root/n,d);r['sha256']=h
   if r['MS1']!=count or not r['MS2'] or not r['local_points']:raise ValueError(n)
   if n.startswith('Rojen') and abs(r['apex104'][1]-29.722)>.005:raise ValueError('Check RT')
   report[n]=r;print(n,r)
  (d/'audit.json').write_text(json.dumps(report,indent=2))
  with tempfile.NamedTemporaryFile(prefix='Step56_raw_',suffix='.zip',dir='.',delete=False) as f:path=Path(f.name)
  with zipfile.ZipFile(path,'w',8) as z:
   for p in d.iterdir():z.write(p,p.name)
  with zipfile.ZipFile(path) as z:
   if z.testzip() or len(z.namelist())!=5:raise ValueError('Archive check failed')
  print('Verified result',path)
if __name__=='__main__':main()
