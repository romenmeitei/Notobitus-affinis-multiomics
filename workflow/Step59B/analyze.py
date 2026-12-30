import pandas as pd,numpy as np,zipfile,json,hashlib,sys
from pathlib import Path
D=Path(__file__).resolve().parent
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='26dd6d7af787c0606d256ea95b2bbae7dc58c948c244bf9487ef36e2d2d645c6'
z=zipfile.ZipFile(p);assert z.testzip() is None
meta=json.loads(z.read('audit.json'));ref=json.loads((D/'expected.json').read_text())
def save(t,n):t.to_csv(D/(n+'.tsv'),sep='\t',index=False,float_format='%.11g')
def near(x,m,w=10):return abs(x-m)<=m*w*1e-6
N=134.894643;P=686.202679
pos=[684.203829,685.204596,P,687.20254,688.20115,689.20016,691.15739]
neg=[N,99.92574,132.8677,134.86525,136.89175,138.8888,135.898,132.9234]
X={};E=[];MS={}
for role,r in meta.items():
 def read(n):return pd.read_csv(z.open(role+'_'+n+'.tsv'),sep='\t',float_precision='round_trip')
 s=read('scans');b=read('peaks')
 assert r['sha256']==ref[role]['sha256'] and s['index'].is_unique and b['index'].isin(s['index']).all()
 assert np.array_equal(b.groupby('index').size().reindex(s['index'],fill_value=0),s.exported)
 a=s[s.level==1];assert len(a)==r['MS1']==ref[role]['MS1_scans'] and a.exported.sum()==r['MS1_points'] and (a['mode']=='centroid').all()
 m=b[b['index'].isin(a['index'])];MS[role]=m.merge(a[['index','seconds']])
 def trace(u,w=10):
  return m[near(m.mz,u,w)].groupby('index').intensity.sum().reindex(a['index'],fill_value=0).values
 targets=pos if role.startswith('POS') else neg
 for w in [5,10,20]:
  t=a[['index','seconds']].copy()
  for u in targets:t[str(u)]=trace(u,w)
  X[role,w]=t.set_index('seconds')
 ev=s[(s.level==2)&(s.exported>0)].copy();ev['role']=role;ev['pre']=ev.selected.fillna(ev.isolation)
 print(role,len(ev),r['selected_MS2'],s[s.level==2].shape[0])
 ev['target']=[next((u for u in targets if near(v,u)),np.nan) for v in ev.pre]
 f=b[b['index'].isin(ev['index'])]
 top=f.loc[f.groupby('index').intensity.idxmax()].rename(columns={'mz':'base_mz','intensity':'base_I'})
 ev=ev.merge(top)
 for u in [99.92574,429.0892,341.018,73.0469,147.0659]:
  ev[str(u)]=100*ev['index'].map(f[near(f.mz,u)].groupby('index').intensity.max()).fillna(0)/ev.base_I
 E.append(ev)
e=pd.concat(E);save(e,'events')
def area(y,l,r):
 t=y.index.values;q=np.r_[l,t[(t>l)&(t<r)],r];v=np.interp(q,t,y)
 return np.dot(np.diff(q),v[1:]+v[:-1])/2
rows=[];sums=[];series=[]
for pol,tgt,centers in [('NEG',N,[510.02,547.958]),('POS',P,[570.031])]:
 for w in [5,10,20]:
  a,b=[X[pol+'_'+r,w][str(tgt)] for r in ['sample','blank']]
  windows=[(i-j,i+j) for i in centers for j in [6,12,18]]+[(max(a.index.min(),b.index.min()),min(a.index.max(),b.index.max()))]
  for l,r in windows:
   u,v=area(a,l,r),area(b,l,r)
   rows.append([pol,w,l,r,u,v,u/v if v else None])
 for typ in ['sample','blank']:
  role=pol+'_'+typ;x=X[role,10];y=x[str(tgt)];t=y.idxmax()
  sums.append([role,t,y.max(),sum(y>0),len(y)])
  h=x.loc[t-18:t+18];m=MS[role];refmass=N if pol=='NEG' else pos[0]
  for u in ([N,136.89175] if pol=='NEG' else pos):
   g=m[m.seconds.between(t-18,t+18)&near(m.mz,u)]
   def apexmz(q):
    j=m[(m.seconds==t)&near(m.mz,q)]
    return j.loc[j.intensity.idxmax(),'mz'] if len(j) else np.nan
   series.append([role,u,t,apexmz(u),apexmz(u)-apexmz(refmass),h[str(u)].corr(h[str(refmass)]),area(h[str(u)],h.index.min(),h.index.max())/area(h[str(refmass)],h.index.min(),h.index.max()),h[str(u)].idxmax()])
  save(x.reset_index(),role)
grid=pd.DataFrame(rows,columns='mode ppm start_s end_s sample_area_s solvent_area_s ratio'.split());save(grid,'windows')
summ=pd.DataFrame(sums,columns='file apex_s apex_I detected scans'.split());save(summ,'summary')
ser=pd.DataFrame(series,columns='file target anchor_s observed_mz spacing correlation area_ratio local_max_s'.split());save(ser,'series')
print(grid[grid.ppm==10].round(3).to_string(index=False));print(ser.round(6).to_string(index=False))
for role in ['NEG_sample','NEG_blank']:
 h=e[(e.role==role)&(e.target==N)];print(role,len(h),sum(h['99.92574']>=1),sum(near(h.base_mz,99.92574)),h['99.92574'].median())
for role in ['POS_sample','POS_blank']:
 h=e[(e.role==role)&(e.target==pos[0])];print(role,len(h),[(k,int((h[k]>=1).sum())) for k in ['429.0892','341.018','73.0469']])
a=X['NEG_sample',10][str(N)].loc[510:548];print('valley',a.min(),a.idxmin(),a.min()/a.iloc[-1])
for role in meta:
 s=pd.read_csv(z.open(role+'_scans.tsv'),sep='\t')
 for u in ([N] if role.startswith('NEG') else [P,pos[0]]):
  v=s[(s.level==2)&near(s.selected.fillna(s.isolation),u)]
  print(role,u,len(v),sum(v.exported==0))
x=X['NEG_sample',10]
for t in [510.02,547.958]:
 h=x.loc[t-18:t+18];m=MS['NEG_sample'];v=m[(abs(m.seconds-t)<.01)&(near(m.mz,N)|near(m.mz,136.89175))]
 print(t,h[str(N)].corr(h['136.89175']),v.to_string(index=False),np.diff(v.mz))
import matplotlib.pyplot as plt
navy='#19364b';teal='#00796d';orange='#be4915'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','text.color':navy,'axes.labelcolor':navy})
fig,axs=plt.subplots(2,2,figsize=(11.6,7.4))
fig.subplots_adjust(left=.09,right=.96,top=.84,bottom=.14,hspace=.55,wspace=.29)
fig.text(.047,.933,'Sample and solvent signals across retention time',size=17,weight='bold')
for j,(mode,u) in enumerate([('NEG',N),('POS',P)]):
 ax=axs[0,j]
 for role,col,tag in [('sample',teal,'Powder extract'),('blank',orange,'Solvent')]:
  v=X[mode+'_'+role,10][str(u)]
  ax.plot(v.index/60,v/1000,lw=1.35,color=col,label=tag)
 ax.set(xlim=(0,15),xlabel='Retention time (min)',ylabel='MS1 intensity (× 1,000)')
 ax.legend(frameon=False,fontsize=9,loc='upper left')
 ax.set_title(('A    Negative mode, m/z 134.89464','B    Positive mode, m/z 686.20268')[j],loc='left',weight='bold',pad=10)
a,b=axs[1]
q=x.loc[478:576]
for v,col in [(str(N),teal),('136.89175',navy)]:
 a.plot(q.index/60,q[v]/1000,'o-',color=col,ms=3,lw=1.25,label=v)
a.set(xlabel='Retention time (min)',ylabel='MS1 intensity (× 1,000)',ylim=(0,790));a.legend(ncol=2,frameon=False,fontsize=9,loc='upper center')
a.set_title('C    Negative-mode companion ion',loc='left',weight='bold',pad=10)
for role,off,col,name in [('POS_sample',-.19,teal,'Extract, 9.50 min'),('POS_blank',.19,orange,'Solvent, 12.91 min')]:
 v=ser[ser.file==role].iloc[:6];b.bar(np.arange(6)+off,v.area_ratio,width=.37,color=col,label=name)
b.set(xticks=range(6),xticklabels=[f'{u:.2f}' for u in pos[:6]],xlabel='Target m/z',ylabel='Area relative to m/z 684.20')
b.legend(frameon=False,fontsize=9)
b.set_title('D    Positive-mode series at each apex',loc='left',weight='bold',pad=10)
fig.text(.045,.037,'MS1 signals use ±10 ppm. Panel D compares separate local windows around each run’s m/z 686.20 maximum.',size=10)
for ext in ['svg','png']:fig.savefig(D/('Step59B.'+ext),dpi=320)
