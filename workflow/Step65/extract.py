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
base=Path(sys.argv[1] if len(sys.argv)>1 else 'cache')
base.mkdir(exist_ok=True)
files=[]
for n,h,u in pd.read_csv('sources.tsv',sep='\t').values:
 p=base/n
 if not p.exists():
  d=urllib.request.urlopen(u,timeout=180).read()
  if hashlib.sha256(d).hexdigest()!=h:raise ValueError('Source changed '+n)
  p.write_bytes(d)
 if hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError(n)
 if n.endswith('.mzML'):files.append(p)
def save(d,n):d.to_csv(n+'.tsv',sep='\t',index=False)
for n in ['samp','assay']:
 a=pd.read_csv(base/n,sep='\t')
 a=a[a['Sample Name'].isin([p.stem for p in files])]
 assert len(a)==6
 save(a,n+'_selected')
m=pd.read_csv(base/'mf',sep='\t',usecols=[4,5,9,11])
m.columns=['label','mz','rt','group']
a=m.groupby(['mz','rt']).agg(group=('group',lambda x:'|'.join(sorted(set(x)))),labels=('label',lambda x:'|'.join(sorted(set(x)))),rows=('label','size')).reset_index()
a['feature']=['Y%04d'%i for i in range(1,len(a)+1)]
a['ambiguous']=a.group.str.contains('|',regex=False)
t=pd.read_csv('targets.tsv',sep='\t').iloc[:,:2]
t.columns=['feature','mz']
t['group']='mass'
q=pd.concat([t,a],ignore_index=True)
mass=q.mz.values
qc=[]
def read(p):
 times=[];series=[];ms2=0
 for _,e in ET.iterparse(p):
  if not e.tag.endswith('}spectrum'):continue
  cv={i.get('accession'):i for i in e.iter() if i.tag.endswith('}cvParam')}
  lev=int(cv['MS:1000511'].get('value'))
  if lev==1:
   assert 'MS:1000127' in cv and 'MS:1000130' in cv
   c=cv['MS:1000016']
   times.append(float(c.get('value'))*{'UO:0000031':60,'UO:0000010':1}[c.get('unitAccession')])
   x,y=map(np.asarray,data(e))
   assert np.all(np.diff(x)>=0) and np.isfinite(y).all() and np.all(y>=0)
   s=np.r_[0.,np.cumsum(y,dtype=float)]
   series.append(s[x.searchsorted(mass*1.00001,'right')]-s[x.searchsorted(mass*.99999)])
  ms2+=lev==2
  e.clear()
 assert min(np.diff(times))>0
 qc.append([p.stem,len(times),ms2,min(times),max(times),max(np.diff(times))])
 return np.array(times),np.array(series)
runs={p.stem:read(p) for p in files}
save(pd.DataFrame(qc,columns='file MS1 MS2 start_s end_s max_gap_s'.split()),'scans')
save(q,'coordinates')
np.savez_compressed('traces.npz',**{k:np.column_stack(v) for k,v in runs.items()})
