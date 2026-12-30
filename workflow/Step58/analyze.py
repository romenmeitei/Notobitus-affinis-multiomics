import numpy as np,pandas as pd,json
from pathlib import Path
D=Path(__file__).resolve().parent
def save(t,n):t.to_csv(D/(n+'.tsv'),index=False,sep='\t',float_format='%.10g')
x=pd.read_csv(D/'source.csv',low_memory=False).rename(columns={'Stable_Feature_ID':'Feature'})
x["Polarity"]=x.Polarity.str[:3].str.upper()
s=pd.read_csv(D/'spectral.tsv',sep='\t')
flags=json.loads((D/'background.json').read_text())['excluded_ids']
assert set(x.loc[x.SIRIUS_input_accepted,'Feature'])==set(s.Feature) and len(s)==222
x=x.merge(s[['Feature','Passing_keys','Winner_key','Cosine','Still_pass','Accession']],how='left',validate='1:1',on='Feature')
assert len(x)==1780 and not x.Confirmed_identity.any()
x['flag14']=x.Feature.isin(flags);assert x.flag14.sum()==14
x['area_pct']=100*x.Sample_area/x.groupby('Polarity').Sample_area.transform('sum')
assert np.allclose(x.area_pct,x.Relative_peak_area_percent,rtol=0,atol=1e-8)
x['match']=x.Cosine.ge(.70);assert x.match.sum()==48
x['spectral_review']=np.select([~x.SIRIUS_input_accepted,~x.match,x.Passing_keys.eq(0),x.Passing_keys.eq(1)],['No query','No primary match','Only unkeyed','One passing key'],'Multiple passing keys')
x['priority']=x.Priority_publication_confidence.notna()
x['report_as']=x.Priority_publication_reporting_name
x.loc[x.Feature=='POS_A_F0006','report_as']='Choline-like (source unresolved)'
x['review']=x.Review_flags.fillna('')
x.loc[x.Feature.isin(['POS_A_F0629','NEG_A_F0198']),'review']+=' | ClassyFire organic acids, NPC glycerophosphoethanolamines'
x.loc[x.Feature.eq('POS_A_F0006'),'review']+=' | Do not infer free choline'
x.loc[x.Feature.eq('POS_A_F0651'),'review']+=' | Unkeyed spectral support only'
x.loc[x.Feature.eq('POS_A_F0796'),'review']+=' | Connectivity differs from first structure prediction'
x['review']=x.review.str.strip(' |')
levels=['ClassyFire_superclass','ClassyFire_class','ClassyFire_subclass','ClassyFire_most_specific','NPC_pathway','NPC_superclass','NPC_class']
cov=[];prof=[];evidence=[]
for lv in levels:
 k='Historical_CANOPUS_'+lv
 x[lv]=x[k].where(x[k+'_probability'].ge(.70))
 x[lv+'_p']=x[k+'_probability']
for pol,y in x.groupby('Polarity'):
 for name,mask in [('Retained',y.Feature.notna()),('Query',y.SIRIUS_input_accepted),('Primary spectral match',y.match),('Still passes after one ion removed',y.Still_pass.eq(True)),('One passing key',y.Passing_keys.eq(1)),('Priority',y.priority),('Confirmed',y.Confirmed_identity),('Superclass',y.ClassyFire_superclass.notna()),('Superclass and primary match',y.ClassyFire_superclass.notna()&y.match),('Superclass only without primary match',y.ClassyFire_superclass.notna()&~y.match)]:
  evidence.append([pol,name,mask.sum(),y[mask].area_pct.sum()])
 for case,z in [('all',y),('minus14',y[~y.flag14]),('no_persistent',y[y.Persistent_blank_signal!='YES']),('tierA',y[y.Curation_tier=='A']),('no104',y[y.Feature!='POS_A_F0006']),('extended',y)]:
  tot=z.Sample_area.sum()
  for lv in levels:
   k='Historical_CANOPUS_'+lv
   cls=z[k];pr=z[k+'_probability']
   if case=='extended':
    if lv!=levels[0]:continue
    cls=cls.fillna(z.Additional_NEG_recomputed_rank1_ClassyFire_superclass)
    pr=pr.fillna(z.Additional_NEG_recomputed_rank1_ClassyFire_probability)
   for p in [.5,.7,.9]:
    lab=cls.where(pr>=p);h=z[lab.notna()]
    cov.append([pol,case,lv,p,len(z),tot,len(h),100*len(h)/len(z),100*h.Sample_area.sum()/tot])
    for v,a in z.groupby(lab.fillna('Unclassified')):
     top=a.loc[a.Sample_area.idxmax()]
     prof.append([pol,case,lv,p,v,len(a),a.Sample_area.sum(),100*a.Sample_area.sum()/tot,a.match.sum(),a.priority.sum(),top.Feature,100*top.Sample_area/a.Sample_area.sum()])
c=pd.DataFrame(cov,columns='mode scenario level threshold total_n total_area n count_pct area_pct'.split())
f=pd.DataFrame(prof,columns='mode scenario level threshold label n area area_pct primary_matches priority top_id top_share_pct'.split())
e=pd.DataFrame(evidence,columns='mode metric n area_pct'.split())
ref=pd.read_csv(D/'reference.csv');ref=ref[ref.Subset=='All_retained']
print(c['mode'].unique(),ref.Polarity.unique())
for r in ref.itertuples():
 t=c[(c['mode']==r.Polarity)&(c.level==r.Classification_level)&(c.scenario=='all')&(c.threshold==.7)].iloc[0]
 assert t.n==r.Classified_features and abs(t.area_pct-r.Classified_signal_percent_of_subset)<1e-8
assert len(ref)==14
assert np.allclose(f.groupby(['mode','scenario','level','threshold']).area_pct.sum(),100)
save(c,'coverage');save(f,'profiles');save(e,'evidence')
cols='Feature Polarity Provisional_group_ID Aligned_mz Aligned_RT_min Sample_area area_pct Curation_tier Raw_background_category Persistent_blank_signal flag14 spectral_review Cosine Accession Still_pass report_as Priority_publication_confidence Confirmed_identity review'.split()+[k for lv in levels for k in [lv,lv+'_p']]
save(x[cols],'inventory');save(x.loc[x.priority,cols],'priority')
save(x[x.ClassyFire_superclass.isna()].sort_values('Sample_area',ascending=False).groupby('Polarity').head(10)[cols],'unclassified_leaders')
print(e.to_string(index=False))
print(c[(c.level==levels[0])&((c.threshold==.7)|(c.scenario=='all'))].round(3).to_string(index=False))
u=f[(f.level==levels[0])&(f.threshold==.7)&(f.label!='Unclassified')].sort_values('area_pct',ascending=False)
print(u.groupby(['mode','scenario']).head(2).round(2).to_string(index=False))
focus=x[(x.Polarity=='NEG')&(abs(x.Aligned_mz-134.894645)<=134.894645e-5)]
save(focus[cols],'mass134');print('134',len(focus),focus.area_pct.sum(),focus.Persistent_blank_signal.value_counts())
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
navy='#19344a';green='#00766d';red='#b94819'
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.3),gridspec_kw={'width_ratios':[1,1.18]})
fig.subplots_adjust(left=.126,right=.964,bottom=.22,top=.73,wspace=.74)
fig.text(.04,.91,'Chemical classification of 1,780 retained ion features',size=17,weight='bold',color=navy)
fig.text(.04,.838,'Positive and negative modes use separate area totals. ClassyFire superclass predictions require probability ≥ 0.70.',color=navy)
labs=['POS features','POS area','NEG features','NEG area'];vals=[]
for mode in ('POS','NEG'):
 t=c[(c['mode']==mode)&(c.scenario=='all')&(c.level==levels[0])&(c.threshold==.7)].iloc[0]
 vals.extend([t.count_pct,t.area_pct])
a.barh(range(4),[100]*4,color='#edf1f4',height=.57);a.barh(range(4),vals,color=[green,green,red,red],height=.57)
for i,v in enumerate(vals):a.text(v+2,i,f'{v:.1f}%',va='center',color=navy)
a.set(yticks=range(4),yticklabels=labs,xlim=(0,100),xlabel='Classified share (%)');a.invert_yaxis()
v=u[u.scenario=='all'].pivot(index='label',columns='mode',values='area_pct').fillna(0)
v=v.loc[v.max(axis=1).sort_values(ascending=False).index[:6]]
for pol,off,col in [('POS',-.18,green),('NEG',.18,red)]:
 y=np.arange(len(v))+off;b.barh(y,v[pol],height=.32,color=col,label=pol)
 for j,k in zip(y,v[pol]):
  if k:b.text(k+.4,j,f'{k:.1f}',va='center',fontsize=8,color=navy)
b.set(yticks=range(len(v)),yticklabels=[i.replace(' and derivatives',' & deriv.').replace('Lipids and lipid-like molecules','Lipids & lipid-like') for i in v.index],xlim=(0,33),xlabel='Share of all retained area in mode (%)');b.invert_yaxis();b.legend(frameon=False,loc='lower right')
for ax,title in [(a,'A    Coverage by count and area'),(b,'B    Leading predicted superclasses')]:
 ax.tick_params(axis='y',length=0);ax.set_title(title,loc='left',weight='bold',pad=12,color=navy)
fig.text(.04,.053,'B   Six superclasses ranked by their larger area share across modes. Grey in A denotes unclassified features or area.',fontsize=9,color=navy)
for ext in ['png','svg']:fig.savefig(D/('Step58.'+ext),dpi=320)
