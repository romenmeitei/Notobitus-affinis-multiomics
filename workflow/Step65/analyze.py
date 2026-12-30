import numpy as np,pandas as pd
def load(n):return pd.read_csv(n+'.tsv',sep='\t')
def save(d,n):d.to_csv(n+'.tsv',sep='\t',index=False)
q=load('coordinates')
assert len(q.query('group=="mass"'))==28
def analyze(d,runs):
 d=d.copy()
 L=max(a[0,0] for a in runs.values());R=min(a[-1,0] for a in runs.values())
 d['left']=(d.rt-5).fillna(L);d['right']=(d.rt+5).fillna(R)
 d['covered']=(d.left>=L)&(d.right<=R)
 for k,a in runs.items():
  x=a[:,0];areas=[];hits=[]
  for j,(l,r,ok) in enumerate(zip(d.left,d.right,d.covered)):
   y=a[:,j+1];u=(x>=l)&(x<=r);v=(y[u]>0)
   hits.append(bool(ok and (v[:-2]&v[1:-1]&v[2:]).any()))
   t=np.r_[l,x[(x>l)&(x<r)],r]
   areas.append(np.trapezoid(np.interp(t,x,y),t) if ok else np.nan)
  d[k]=areas;d[k+'_hit']=hits
 for name in ['Control','Blank']:
  cols=[k for k in runs if k.startswith(name)]
  d[name+'_area']=d[cols].median(axis=1)
  d[name+'_hits']=d[[k+'_hit' for k in cols]].sum(axis=1)
 d['ratio']=d.Control_area/d.Blank_area.where(d.Blank_area>0)
 d['eligible']=d.covered&(d.Control_area>0)&(d.Control_hits>=len(cols)//2+1)&~d.ambiguous.eq(True)
 for f in [3,5,10]:d['keep'+str(f)]=d.eligible&((d.Blank_area==0)|(d.ratio>=f))
 return d
z=np.load('traces.npz')
a=analyze(q,dict(z))
b=a[a.group!='mass'].copy()
b['overlap']=[(((b.mz-i.mz).abs()<=1e-5*(b.mz+i.mz))&((b.rt-i.rt).abs()<=10)).sum()>1 for i in b.itertuples()]
save(b,'yeast')
m=a[a.group=='mass'].copy()
r={k:load(v+'_traces')[['seconds']+m.feature.tolist()].values for k,v in [('Control','sample'),('Blank','blank')]}
i=analyze(q.iloc[:28],r)
save(i,'powder')
save(m,'external_mass')
cols='feature Control_hits Blank_hits Control_area Blank_area ratio eligible keep3 keep5 keep10'.split()
save(i[cols].merge(m[cols],on='feature',suffixes=('_powder','_yeast')),'comparison')
for v in [i,m,b]:
 print(len(v),v[['eligible','keep3','keep5','keep10']].sum().tolist(),(v.Blank_hits>=len([1] if v is i else [1,2])).sum(),(v.eligible&(v.Blank_area==0)).sum())
print(b.ambiguous.sum(),(~b.covered).sum(),b.overlap.sum())
print(m.loc[m.eligible|m.Blank_hits.ge(2),cols[:6]].round(2).to_string(index=False))
out=[]
for tag,u in [('all',b),('isolated',b[~b.overlap]),('positive_blank',b[b.Blank_area>0])]:
 for f in ['eligible','keep3','keep5','keep10']:
  v=u[u[f]]
  g=v.groupby('group').Control_area.agg(['size','sum'])
  h=v.loc[v.Control_area.idxmax()]
  g['share_pct']=100*g['sum']/v.Control_area.sum()
  g['area_rank']=g['sum'].rank(ascending=False,method='min')
  g['count_rank']=g['size'].rank(ascending=False,method='min')
  out.append(g.reset_index().assign(scenario=tag,rule=f))
  print(tag,f,len(v),round(v.Control_area.sum()/u[u.eligible].Control_area.sum()*100,2),g['sum'].idxmax(),g['size'].idxmax(),h.feature,round(h.Control_area/v.Control_area.sum()*100,2),v.drop(h.name).groupby('group').Control_area.sum().idxmax())
save(pd.concat(out),'ranks')
prior=load('prior').set_index('feature').loc[i.feature]
assert np.allclose(prior.ratio_full,i.ratio,rtol=1e-6)
inv=load('inventory')
assert len(inv)==1240 and set(inv.loc[inv.ClassyFire_subclass=='Fatty amides','Feature'])==set(i.feature)
rows=[]
for lab,v in [('original',inv),('reviewed',inv[inv.All_Reviewed=='retained'])]:
 for method,rat in [('full',prior.ratio_full),('local12',prior.ratio_12)]:
  for thr in [0,3,5,10]:
   remove=v.Feature.isin(rat[rat<thr].index)
   w=v[~remove];g=w.groupby('ClassyFire_superclass').Sample_area.sum()/w.Sample_area.sum()*100
   rows.append([lab,method,thr,remove.sum(),g['Lipids and lipid-like molecules'],g['Organic acids and derivatives'],g.idxmax(),','.join(v.Feature[remove])])
save(pd.DataFrame(rows,columns='inventory window threshold removed lipids_pct organic_acids_pct leader removed_ids'.split()),'powder_rank')
grid=[]
for (ppm,half),s in load('windows').groupby(['ppm','halfwidth_s_zero_full']):
 assert len(s)==28 and s.feature.is_unique and (s.sample_area>0).all() and (s.blank_area>=0).all()
 for lab,v in [('original',inv),('reviewed',inv[inv.All_Reviewed=='retained'])]:
  for thr in [3,5,10]:
   rm=v.Feature.isin(s.feature[s.sample_area<thr*s.blank_area])
   w=v[~rm];g=w.groupby('ClassyFire_superclass').Sample_area.sum()/w.Sample_area.sum()*100
   grid.append([lab,ppm,half,thr,rm.sum(),g['Lipids and lipid-like molecules'],g['Organic acids and derivatives'],g.idxmax(),','.join(v.Feature[rm])])
grid=pd.DataFrame(grid,columns='inventory ppm halfwidth_s_zero_full threshold removed lipid acid leader removed_ids'.split())
save(grid,'grid')
print(grid.groupby(['inventory','leader']).lipid.agg(['min','max','size']))
print(grid.loc[(grid.lipid-grid.acid).idxmin()])
