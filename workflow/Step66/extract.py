"""Rebuild the external traces from the pinned MetaboLights files. Requires NumPy and pandas."""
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
import numpy as np,pandas as pd,urllib.request
import re
base=Path(sys.argv[1] if len(sys.argv)>1 else 'cache')
base.mkdir(exist_ok=True)
pinned=dict(x.split()[::-1] for x in open('raw.sha256')) if Path('raw.sha256').exists() else {}
targets=pd.read_csv('targets.tsv',sep='\t').iloc[:,:2]
targets.columns=['feature','mz']
targets.loc[28]=['POS_A_F0006',104.10710397550646]
targets.loc[29]=['POS_A_F0041',258.11044290946694]
targets.to_csv('channels.tsv',sep='\t',index=False)
m=targets.mz.values
w=np.array([5,10,20])[:,None]*1e-6
lo=m*(1-w);hi=m*(1+w)
def run(name,url):
 p=base/name
 if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=240).read())
 digest=hashlib.sha256(p.read_bytes()).hexdigest()
 if pinned:assert pinned[name]==digest
 times=[];series=[];ms2=0;events=[];limits=set();modes=set();model='unknown'
 for _,e in ET.iterparse(p):
  tag=e.tag.split('}')[-1]
  if tag=='run':stamp=e.get('startTimeStamp');ident=e.get('id')
  if tag=='instrumentConfiguration':
   model=','.join(x.get('name') for x in e.findall('{*}cvParam'))
  if tag!='spectrum':continue
  cv={x.get('accession'):x for x in e.iter() if x.tag.endswith('}cvParam')}
  val=lambda i:cv['MS:'+str(i)].get('value') if 'MS:'+str(i) in cv else ''
  assert 'MS:1000130' in cv
  c=cv['MS:1000016'];t=float(c.get('value'))*{'UO:0000031':60,'UO:0000010':1}[c.get('unitAccession')]
  if val(1000511)=='1':
   limits.add((float(val(1000501)),float(val(1000500))))
   modes.add('centroid' if 'MS:1000127' in cv else 'other')
   times.append(t)
   x,y=map(np.asarray,data(e))
   assert np.all(np.diff(x)>=0) and np.isfinite(y).all() and np.all(y>=0)
   s=np.r_[0.,np.cumsum(y,dtype=float)]
   series.append(s[x.searchsorted(hi,'right')]-s[x.searchsorted(lo)])
  elif val(1000511)=='2':
   ms2+=1
   pre=float(val(1000744) or val(1000827) or 0)
   if abs(pre-m[-1])<=.015:
    x,y=map(np.asarray,data(e));b=max(y,default=0)
    j=np.where(abs(x-m[-2])<=m[-2]*1e-5)[0]
    k=j[y[j].argmax()] if len(j) else None
    events.append([p.stem,e.get('index'),t,pre,1e6*(pre/m[-1]-1),val(1000045),b,x[k] if k!=None else '',100*y[k]/b if b and k!=None else 0])
  e.clear()
 assert min(np.diff(times))>0
 np.savez_compressed(p.stem+'.npz',time=times,intensity=series)
 pd.DataFrame(events,columns='run scan seconds precursor ppm energy base product pct'.split()).to_csv(p.stem+'.txt',sep='\t',index=False)
 record=[p.stem,ident,stamp,model,str(sorted(limits)),str(sorted(modes)),len(times),ms2,min(times),max(times),np.median(np.diff(times)),digest]
 print(record[:-1],flush=True)
 Path(p.stem+'.json').write_text(json.dumps(record))
if __name__=='__main__':
 for line in open('urls'):
  n,u=line.split()
  if len(sys.argv)<3 or n in sys.argv[2:]:run(n,u)
