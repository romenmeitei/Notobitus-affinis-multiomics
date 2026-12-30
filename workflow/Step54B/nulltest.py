from pathlib import Path
exec(Path('Step54/audit.py').read_text().split('best={};counts=')[0])
import numpy as np,ctypes
assert len(queries)==len(checks)==222 and len(ext.namelist())==223
fn=ctypes.CDLL('./perm.so').compare
fn.argtypes=[ctypes.c_int]*3+[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]*4
fn.restype=None
B=200
rng=np.random.default_rng(54027)
raw=collections.defaultdict(list)
for path in m.namelist():
 if not path.endswith('.msp'):continue
 for r,s in msp(path):
  pm=float(r['precursormz']);y=clean(s,pm)
  if len(y)>=6:raw[path[:3]].append((pm,np.array(y)))
obs={r['Feature']:r for r in csv.DictReader(open('Step54/competition.tsv'),delimiter='\t') if r['Min_pairs']=='6' and r['Rank']=='1'}
data=[];scores=[];loss=[]
for k,(qm,blocks) in sorted(Q.items()):
 refs=[y for pm,y in raw[k[:3]] if abs(pm-qm)<=max(.002,(pm+qm)*.000005)]
 out=np.zeros(B)
 for idx,(ce,x) in enumerate(blocks,1):
  if len(x)<6 or not refs:continue
  u=np.array([t[0] for t in x]);v=np.array([t[1] for t in x]);z0=np.vstack([v]+[rng.permutation(v) for i in range(B-1)])
  w=np.array([z0,u**2*np.sqrt(z0)]);w/=np.linalg.norm(w,axis=2,keepdims=True)
  for y in refs:fn(len(u),len(y),B,u,y,w,out)
 orig=float(obs[k]['Best_cosine']) if k in obs else 0.
 assert abs(out[0]-orig)<1e-7,(k,out[0],orig)
 vals=out[1:];data.append([k,len(refs),orig,int(orig>=.7),round(float(np.quantile(vals,.95)),6),sum(vals>=.7),sum(vals>=orig-1e-12) if orig else 'NA'])
 scores.append([k,*vals])
save('null_summary','Feature Eligible_refs_min6 Observed Pass Shuffle_P95 Shuffled_pass Shuffled_ge_observed',data)
save('shuffles','Feature '+' '.join('s'+str(i) for i in range(1,B)),scores)
for pol in ('POS','NEG'):
 v=np.array([r[1:] for r in scores if r[0].startswith(pol)])
 print(pol,np.percentile((v>=.7).sum(0),[0,5,50,95,100]))
