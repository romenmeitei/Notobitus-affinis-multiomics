import pandas as pd,numpy as np,zipfile,sys,hashlib,json
from pathlib import Path
D=Path(__file__).resolve().parent
def save(a,n):a.to_csv(D/(n+'.tsv'),sep='\t',index=False)
p=Path(sys.argv[1]);assert hashlib.sha256(p.read_bytes()).hexdigest()=='efd6eccd580874b23a3c7feb62588e8443b7f594655359e8f985081682580081'
z=zipfile.ZipFile(p);assert not z.testzip()
meta=json.loads(z.read('audit.json'));M=104.10710397550646
def near(x,m,t=10):return abs(x-m)<=m*t/1e6
def tr(d,m):
 x=d[d.level==1];v=x.groupby('seconds').intensity.size()
 return x[near(x.mz,m)].groupby('seconds').intensity.sum().reindex(v.index,fill_value=0)
def area(y):
 t=y.index.to_numpy();u=np.r_[22,t[(t>22)&(t<40)],40];v=np.interp(u,t,y)
 return np.dot(np.diff(u),v[1:]+v[:-1])/2
local=[];passes=[];grid=[];neighbors=[];traces=[]
for role,file in [('sample','Rojen_powder_MS2'),('blank','Solvent_MS2')]:
 def read(k):return pd.read_csv(z.open(file+'_'+k+'.tsv'),sep='\t',float_precision='round_trip')
 e,x=read('events'),read('local');info=meta[file+'.mzML']
 assert len(e)==info['MS2'] and len(x)==info['local_points'] and e['index'].is_unique
 e['precursor']=e.selected.fillna(e.isolation);e['role']=role;e['local']=e.seconds.between(16,46)
 assert ((e.precursor.gt(M+1)&near(e.product104,M)&e.pct_base.ge(1))==e.primary).all()
 assert e.primary.sum()==info['passing_events']
 passes.append(e[e.primary==1])
 l=e[e.local].copy();g=x[x.level==2].groupby('index')
 assert set(g.groups)<=set(l['index'])
 for i,r in l.iterrows():
  a=g.get_group(r['index']) if r['index'] in g.groups else x.iloc[:0]
  assert np.isclose(a.intensity.max() if len(a) else 0,r.base_intensity)
  for ppm in (5,10,20):
   u=a[near(a.mz,M,ppm)]
   val=100*u.intensity.max()/r.base_intensity if len(u) else 0
   l.loc[i,'pct_'+str(ppm)]=val
   if ppm==10:assert (val>=1 and r.precursor>M+1)==bool(r.primary)
 eligible=l[l.precursor>M+1];local.append(l)
 for ppm in (5,10,20):
  for cut in (0,1,5,10):
   h=eligible[(eligible['pct_'+str(ppm)]>0)&(eligible['pct_'+str(ppm)]>=cut)]
   grid.append([role,ppm,cut,len(h),','.join(map(str,h.precursor.unique()))])
 print(role,len(l),len(eligible),eligible.precursor.nunique(),len(g),grid[-4:])
 ms=x[x.level==1]
 for m in [M,258.11044291,280.0924635,494.32448593,522.35548809,280.26365662]:
  y=tr(x,m);print(m,area(y),y.max())
  for t,v in y.items():traces.append([role,m,t,v])
 if role=='blank':B=x;continue
 S=x;L=eligible
 for idx,r in l[(near(l.precursor,M)|near(l.precursor,258.11044291))].iterrows():
  t=ms.loc[ms.seconds<r.seconds,'seconds'].max()
  w=ms[(ms.seconds==t)&(abs(ms.mz-r.precursor)<=.5)]
  signal=w[near(w.mz,r.precursor)].intensity.sum()
  others=w[~near(w.mz,r.precursor)].sort_values('intensity',ascending=False)
  neighbors.append([r['index'],r.precursor,t,signal,signal/w.intensity.sum() if len(w) else None,len(others),others.mz.iloc[0] if len(others) else None,others.intensity.max()])
save(pd.concat(local),'local_events');save(pd.concat(passes),'passing');save(pd.DataFrame(grid,columns='role ppm minimum_pct events selected_mz'.split()),'sensitivity')
save(pd.DataFrame(neighbors,columns='event selected preceding_s target_sum share_in_half_Da other_n largest_other_mz largest_other_intensity'.split()),'neighbors')
save(pd.DataFrame(traces,columns='role target seconds summed'.split()),'traces')
F=pd.read_csv(D/'features.tsv',sep='\t');F=F[abs(F.offset_s)<=9].copy()
for i,r in F.iterrows():
 y=tr(S,r.mz);b=tr(B,r.mz);ev=L[near(L.precursor,r.mz)]
 F.loc[i,['sample_area','blank_area','selected_events','passing_events','near_apex_events']]=[area(y),area(b),len(ev),ev.primary.sum(),sum(abs(ev.seconds-r.seconds)<=4.5)]
save(F,'coverage');print(F[F.selected_events>0][['id','mz','selected_events','near_apex_events']])
import matplotlib.pyplot as plt
navy='#193752';teal='#00786f';rust='#b34316'
plt.rcParams.update({'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'font.size':10,'text.color':navy,'axes.labelcolor':navy})
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.7),gridspec_kw={'width_ratios':[1.25,1]})
fig.subplots_adjust(left=.08,right=.98,bottom=.25,top=.76,wspace=.28)
fig.text(.035,.9,'Precursor screening for m/z 104.1071 in the powder extract',size=16,weight='bold')
a.set_title('A    MS1 traces and MS2 timing',loc='left',pad=12,weight='bold')
for m,col,marker in [(M,rust,'o'),(258.11044291,teal,'s')]:
 y=tr(S,m);a.plot(y.index,100*y/y.max(),marker=marker,color=col,label=f'{m:.4f}',ms=4)
h=L[L.primary==1]
for t in h.seconds:a.axvline(t,lw=.9,color=navy,alpha=.45)
a.set(xlim=(20,43),ylim=(-3,108),xlabel='Retention time (s)',ylabel='Signal (% of local maximum)')
a.legend(frameon=False,title='m/z',loc='upper left')
b.set_title('B    Product ion at m/z 104.1071',loc='left',pad=12,weight='bold')
for j,(lab,v) in enumerate([('33.42–33.83 s',h.iloc[:3]),('36.63–37.04 s',h.iloc[3:])]):
 x1=np.arange(3)+.18*(2*j-1)
 bars=b.bar(x1,v.pct_base,.34,color=[teal,navy][j],label=lab);b.bar_label(bars,fmt='%.1f',fontsize=9,padding=2)
b.set(xticks=range(3),xticklabels=['20','30','40'],ylim=(0,130),xlabel='Recorded collision energy',ylabel='Product intensity (% of base peak)')
b.legend(ncol=2,frameon=False,fontsize=9,loc='upper center')
fig.text(.04,.09,'Vertical lines mark the six passing MS2 events at 16–46 s. All selected m/z 258.11044, consistent with putative GPC.',size=10)
fig.text(.04,.042,'Each group of three events covers one acquisition period. Fragmentation in MS2 cannot establish an in-source contribution.',size=9)
for ext in ['png','svg']:fig.savefig(D/('Step56B.'+ext),dpi=320)
