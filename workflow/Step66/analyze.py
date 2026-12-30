import pandas as pd,numpy as np,json
from pathlib import Path
def write(a,n):a.to_csv(n+'.tsv',sep='\t',index=False)
names=[s.split('.')[0] for s in open('urls')]
runs=pd.DataFrame([json.loads(Path(n+'.json').read_text()) for n in names],columns='run native_id date model limits mode MS1 MS2 start end median_spacing hash'.split())
assert runs.hash.nunique()==13 and runs.native_id.nunique()==13
write(runs,'runs')
L=runs.start.max();R=runs.end.min()
c=pd.read_csv('channels.tsv',sep='\t')
assert c.mz.between(50.01,999.99).all()
stats=[]
for n in names:
 z=np.load(n+'.npz');t=z['time'];idx=(t>=L)&(t<=R);u=np.r_[L,t[(t>L)&(t<R)],R]
 for j,ppm in enumerate([5,10,20]):
  for f,y in zip(c.feature,z['intensity'][:,j,:].T):
   area=np.trapezoid(np.interp(u,t,y),u)
   v=y[idx]>0
   hit=bool(np.any(v[2:]&v[1:-1]&v[:-2]))
   stats.append([f,ppm,n,n.split('_')[0],area,hit,t[idx][y[idx].argmax()] if v.any() else np.nan,y[idx].max()])
a=pd.DataFrame(stats,columns='feature ppm run group area hit apex_seconds peak'.split())
write(a,'per_run')
g=a.groupby(['feature','ppm','group']).agg(area=('area','median'),hits=('hit','sum'),cv=('area',lambda s:s.std()/s.mean()*100 if s.mean()>0 else np.nan)).unstack()
g.columns=['_'.join(k) for k in g.columns];g=g.reset_index().merge(c)
g['ratio']=g.area_CK/g.area_Blank.where(g.area_Blank>0)
g['eligible']=g.hits_CK.ge(4)&g.area_CK.gt(0)
for thr in [3,5,10]:g['keep'+str(thr)]=g.eligible&(g.area_CK>=thr*g.area_Blank)
write(g,'screen')
m=g[g.ppm==10].merge(pd.read_csv('comparison.tsv',sep='\t'),on='feature',how='left')
write(m,'crosswalk')
for ppm,x in g[g.feature.isin(m.feature[m.ratio_powder.notna()])].groupby('ppm'):
 print(ppm,len(x),x[['eligible','keep3','keep5','keep10']].sum().tolist(),sum(x.hits_Blank>=3),sum(x.eligible&(x.area_Blank==0)))
print(m.loc[m.eligible|m.ratio_powder.isna(),['feature','hits_CK','hits_Blank','ratio','cv_QC','ratio_powder','keep5']].round(2).to_string(index=False))
rows=[]
for f,d in a[a.ppm==10].groupby('feature'):
 s=d[d.group=='CK'];b=d[d.group=='Blank'];assert len(b)==4 and len(s)==6
 for drop in b.run:
  den=b.area[b.run!=drop].median()
  rows.append([f,drop,s.area.median()/den if den else None,s.hit.sum()>=4 and s.area.median()>0 and s.area.median()>=5*den])
v=pd.DataFrame(rows,columns='feature omitted ratio keep5'.split());write(v,'leave_one_blank_out')
print(v[v.feature.isin(m.feature[m.ratio_powder.notna()])].groupby('omitted').keep5.sum())
print('overlap',m[m.keep5 & m.keep5_powder.eq(True)].feature.tolist())
print(v[v.feature.isin(['POS_A_F0006','POS_A_F0041','POS_A_F1348'])].groupby('feature').ratio.agg(['min','max']))
