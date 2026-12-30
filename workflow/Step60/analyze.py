from pathlib import Path
import pandas as pd,numpy as np
D=Path(__file__).resolve().parent
def save(t,n):t.to_csv(D/(n+'.tsv'),index=False,sep='\t',float_format='%.10g')
x=pd.read_csv(D/'inventory.tsv',sep='\t').set_index('Feature')
r=pd.read_csv(D/'links.csv')
assert len(x)==1780 and x.index.is_unique and len(r)==233
A='Sample_area';K='ClassyFire_superclass';L='Lipids and lipid-like molecules'
six=['POS_A_F'+n for n in ['1255','1256','1257','1270','1243','1271']]
neg=['NEG_A_F0317','NEG_A_F0362']
mark=x.index.isin(six+neg);persistent=x.Persistent_blank_signal.eq('YES');flags=x.flag14
bg={'All':flags&False,'Flag14':flags,'Focus8':pd.Series(mark,index=x.index),'Persistent':persistent,'Union':persistent|flags|mark}
strong=r[r.Relationship_category.isin(['Adduct','Isotope','Dimer'])&r.Chromatographic_status.str.startswith('Strong')]
groups={};audit=[];stats=[];classes=[];units=[]
for name in ['Individual','Reviewed','Series','Expanded']:
 parent={i:i for i in x.index}
 def find(i):
  while i!=parent[i]:i=parent[i]
  return i
 def merge(i,j):
  assert i[:3]==j[:3]
  a,b=find(i),find(j);parent[max(a,b)]=min(a,b)
 if name!='Individual':
  for _,t in x.groupby(['Polarity','Provisional_group_ID']):
   for i in t.index[1:]:merge(t.index[0],i)
 if name in ['Series','Expanded']:
  for i in six[1:]:merge(six[0],i)
 if name=='Expanded':
  for v in strong.itertuples():merge(v.Lower_mz_ID,v.Higher_mz_ID)
 groups[name]=pd.Series({i:find(i) for i in x.index})
 g=groups[name]
 for root,t in x.groupby(g):
  if len(t)>1:
   audit.append([name,root,len(t),','.join(t.index),t.area_pct.sum(),'; '.join(sorted(t[K].dropna().unique())),t[K].nunique()>1])
 for b,exclude in bg.items():
  cut=exclude.groupby(g).transform('max')
  for pol,y in x.groupby('Polarity'):
   sub=y[~cut.loc[y.index]].copy();sub['cluster']=g.loc[sub.index]
   sub=sub.sort_index().sort_values(A,ascending=False,kind='stable')
   for method in (['largest','consensus'] if name!='Individual' else ['largest']):
    v=sub.drop_duplicates('cluster').copy()
    if method=='consensus':
     for k in [K,'ClassyFire_class','NPC_pathway','NPC_class']:
      conflict=sub.groupby('cluster')[k].nunique().gt(1)
      v.loc[v.cluster.map(conflict),k]=np.nan
    den=v[A].sum();tot=y[A].sum()
    a=v.dropna(subset=[K]).groupby(K)[A].sum().sort_values(ascending=False)
    tag=[pol,b,name,method]
    stats.append(tag+[len(y)-len(sub),len(sub)-len(v),len(v),den,100*den/tot,v[K].count(),100*a.sum()/den,a.index[0],100*a.iloc[0]/den,100*a.get(L,0)/den,100*a.get(L,0)/tot])
    for k in [K,'ClassyFire_class','NPC_pathway','NPC_class']:
     for label,t in v.groupby(v[k].fillna('Unclassified')):
      classes.append(tag+[k,label,len(t),t[A].sum(),100*t[A].sum()/den,100*t[A].sum()/tot,t.index[0],100*t[A].iloc[0]/t[A].sum()])
    if method=='largest':
     status=pd.Series('redundancy',index=y.index);status.loc[cut.loc[y.index]]='group_excluded';status.loc[exclude.loc[y.index]]='direct_exclusion';status.loc[v.index]='retained'
     units.append(status.rename(b+'_'+name))
cols='mode background grouping rule '.split()
s=pd.DataFrame(stats,columns=cols+'excluded collapsed remaining area original_pct classified_n classified_pct leader leader_pct lipids_pct lipids_original_pct'.split())
f=pd.DataFrame(classes,columns=cols+'level label n area pct original_pct largest_id largest_contribution_pct'.split())
assert np.allclose(f.groupby(cols+['level']).pct.sum(),100)
base=pd.read_csv(D/'coverage.tsv',sep='\t')
for b,key in [('All','all'),('Flag14','minus14'),('Persistent','no_persistent')]:
 for m in ['POS','NEG']:
  orig=base[(base['mode']==m)&(base.level==K)&(base.threshold==.7)&(base.scenario==key)].iloc[0]
  u=s[(s['mode']==m)&(s.grouping=='Individual')&(s.background==b)].iloc[0]
  assert orig.n==u.classified_n and abs(orig.area_pct-u.classified_pct)<1e-6
save(s,'summary');save(f,'profiles');save(pd.DataFrame(audit,columns='grouping root n members original_pct labels conflict'.split()),'groups')
# Each filter produced disjoint positive and negative rows with the same header.
statuses=pd.concat(units,axis=1)
assert statuses.notna().T.groupby(level=0).sum().eq(1).all().all()
merged=statuses.T.groupby(level=0,sort=False).first().T
save(pd.concat([pd.DataFrame(groups),merged],axis=1).rename_axis('Feature').reset_index(),'decisions')
print('strong',len(strong));print(s.groupby(['mode','leader']).size())
print(s[(s.rule=='largest')&s.background.isin(['All','Persistent','Union'])].round(3).to_string(index=False))
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
navy='#17354b';teal='#007668';rust='#bf4b17'
cases=[('All','Individual','All features'),('All','Reviewed','Reviewed groups'),('Focus8','Individual','Exclude 8 focus ions'),('Persistent','Individual','Exclude persistent signals'),('Persistent','Reviewed','Persistent filter + reviewed'),('Union','Expanded','Combined filters + expanded')]
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.8));fig.subplots_adjust(left=.222,right=.975,wspace=.13,top=.735,bottom=.235)
fig.text(.038,.917,'How background filters and ion grouping affect class profiles',color=navy,weight='bold',size=16)
fig.text(.038,.844,'Area shares within each scenario   /   ClassyFire superclass probability ≥ 0.70   /   Largest signal per group',color=navy)
sel=f[(f.level==K)&(f.rule=='largest')]
for ax,mode,cl,names,title in [(a,'POS',[L,'Organic acids and derivatives'],['Lipids and lipid-like','Organic acids and derivatives'],'A    Positive mode'),(b,'NEG',['Organic acids and derivatives','Organoheterocyclic compounds'],['Organic acids and derivatives','Organoheterocyclic compounds'],'B    Negative mode')]:
 for j,label in enumerate(cl):
  vals=[sel[(sel['mode']==mode)&(sel.background==bg1)&(sel.grouping==gp)&(sel.label==label)].pct.item() for bg1,gp,_ in cases]
  bars=ax.barh(np.arange(6)+.17*(2*j-1),vals,height=.29,color=[teal if mode=='POS' else navy,navy if mode=='POS' else rust][j],label=names[j])
  ax.bar_label(bars,fmt='%.2f',padding=3,fontsize=8)
 ax.set_yticks(range(6),[i[2] for i in cases] if ax==a else ['']*6);ax.tick_params(axis='y',length=0,pad=8)
 ax.invert_yaxis();ax.set_xlim(0,34 if mode=='POS' else 18)
 ax.set_title(title,loc='left',weight='bold',color=navy,pad=10)
 ax.set_xlabel('Share of retained area (%)');ax.legend(frameon=False,loc='upper left',bbox_to_anchor=(0,-.18),fontsize=9)
fig.text(.038,.025,'The combined scenario retains 31.92% of original positive area and 31.42% of original negative area. The two panels use different scales.',size=9,color=navy)
for ext in ['svg','png']:fig.savefig(D/('Step60.'+ext),dpi=320)
