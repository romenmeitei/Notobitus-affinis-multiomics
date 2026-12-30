from pathlib import Path
import zipfile, hashlib
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator
root=Path('.'); out=Path(__file__).parent
z=zipfile.ZipFile(root/'Chemical_Characterization_Review_v1.zip')
assert z.testzip() is None
manifest=pd.read_csv(z.open('Review_SHA256_Manifest.csv'))
for r in manifest.itertuples():
 b=z.read(r.Relative_Path); assert len(b)==r.Bytes and hashlib.sha256(b).hexdigest().upper()==r.SHA256.upper()
print('Verified',len(manifest),'files')
def read(s): return pd.read_csv(z.open(s.replace('/','\\')),low_memory=False)
m=read('harmonized_master/Final_1780_Harmonized_Feature_Master.csv'); c=read('chemical_class/Chemical_Class_Primary_P070.csv'); v=read('chemical_class/Chemical_Class_Probability_Coverage.csv'); b=pd.read_csv(root/'Background_Sensitivity_v1/Class_profiles.csv'); p=pd.read_csv(root/'Final_Biological_Annotation_Inventory.csv')
mpl.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'figure.dpi':140})
def save(fig,n,data):
 data.to_csv(out/(n+'_data.csv'),index=False)
 for ext in ['png','svg','pdf','tiff']:
  fig.savefig(out/(n+'.'+ext),dpi=600 if ext=='tiff' else 300,bbox_inches='tight',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
 plt.close(fig)
def bar(ax,d,cat,val,group='Polarity',limit=None):
 t=d.pivot_table(index=cat,columns=group,values=val,aggfunc='sum',fill_value=0); t=t.loc[t.sum(axis=1).sort_values(ascending=False).index]; t=t.head(limit) if limit else t; t=t.iloc[::-1]; t=t.reindex(columns=['POS','NEG'] if group=='Polarity' else ['Original Tier A','Targeted exclusion']); t.plot.barh(ax=ax); ax.set_ylabel(''); ax.legend(frameon=False,title=''); ax.grid(axis='x',alpha=.18); return t
# workflow
stages=[('Aligned features',2945,1088),('Retained after conventional blank screen',1240,540),('Original Tier A features',340,140),('SIRIUS-processed features',138,84),('Rank-1 CANOPUS records',125,51),('Superclass predictions (P ≥ 0.70)',117,50),('Priority biological records',12,4)]
d=pd.DataFrame(stages,columns=['Stage','POS','NEG']);fig,ax=plt.subplots(figsize=(8,7));ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(0,1)
ax.text(.5,.97,'LC–MS/MS analytical workflow',ha='center',weight='bold',fontsize=14)
for i,r in enumerate(d.itertuples()):
 y=.88-i*.125;ax.text(.5,y,r.Stage,ha='center',va='center',weight='bold');ax.text(.5,y-.043,f'ESI+  {r.POS:,}     |     ESI−  {r.NEG:,}',ha='center',va='center',bbox=dict(boxstyle='round,pad=.35',fc='white',ec='.5'))
 if i in [0,3,4]: ax.annotate('',(.5,y-.101),(.5,y-.071),arrowprops={'arrowstyle':'->','color':'.4'})
ax.text(.5,.015,'Tier A, SIRIUS and priority selections are overlapping branches, not a nested funnel.',ha='center',fontsize=8)
save(fig,'Fig01_Workflow',d)
# curation
m['Mode']=m.Polarity.map({'Positive':'POS','Negative':'NEG'});d=m.groupby(['Mode','Curation_tier']).agg(Features=('Stable_Feature_ID','size'),Area=('Sample_area','sum')).reset_index();d['Signal_pct']=100*d.Area/d.groupby('Mode').Area.transform('sum');fig,axs=plt.subplots(1,2,figsize=(8,3.6),layout='constrained');
for ax,val,label in zip(axs,['Features','Signal_pct'],['Feature count','Relative peak area (%)']):
 d.pivot(index='Curation_tier',columns='Mode',values=val)[['POS','NEG']].plot.bar(ax=ax,rot=0);ax.set_xlabel('Original curation tier');ax.set_ylabel(label);ax.legend(frameon=False);ax.grid(axis='y',alpha=.2)
save(fig,'Fig02_Curation',d)
# class and NPC
for n,levels in [('Fig03_ClassyFire',['ClassyFire_superclass','ClassyFire_class']),('Fig04_NPC',['NPC_pathway','NPC_class'])]:
 d=c[(c.Subset=='Tier_A')&c.Classification_level.isin(levels)].copy();fig,axs=plt.subplots(2,1,figsize=(9,11),layout='constrained');
 for ax,lev in zip(axs,levels):
  x=d[d.Classification_level==lev];bar(ax,x,'Chemical_class','Feature_count',limit=15);ax.set_title(lev.replace('_',' ')+' (up to 15 classes)');ax.set_xlabel('Classified feature count');ax.xaxis.set_major_locator(MaxNLocator(integer=True))
 save(fig,n,d)
# sensitivity
 d=None
s=v[(v.Subset=='Tier_A')&v.Classification_level.isin(['ClassyFire_superclass','ClassyFire_class','NPC_pathway','NPC_class'])].copy();fig,axs=plt.subplots(2,2,figsize=(8,6),layout='constrained');
for ax,(lev,g) in zip(axs.flat,s.groupby('Classification_level')):
 for pol in ['POS','NEG']:
  h=g[g.Polarity==pol]; ax.plot(h.Probability_threshold,h.Classified_features,'o-',label=pol)
 ax.set(title=lev.replace('_',' '),xlabel='Probability threshold',ylabel='Classified features',xticks=[.5,.7,.9]);ax.set_ylim(bottom=0);ax.legend(frameon=False);ax.grid(alpha=.2)
save(fig,'Fig05_Probability_sensitivity',s)
d=b[(b.Polarity=='POS')&b.Subset.isin(['Tier_A','Tier_A_exclude14'])&(b.Level=='ClassyFire_superclass')&(b.Threshold==.7)].copy();d['Scenario']=d.Subset.map({'Tier_A':'Original Tier A','Tier_A_exclude14':'Targeted exclusion'});fig,axs=plt.subplots(2,1,figsize=(8,8),layout='constrained');
for ax,val,label in zip(axs,['Count','Signal_pct_original'],['Classified feature count','Peak area (% of original POS total)']):bar(ax,d,'Class',val,'Scenario');ax.set_xlabel(label)
save(fig,'Fig06_Background_sensitivity',d)
fig,axs=plt.subplots(2,1,figsize=(8,8),gridspec_kw={'height_ratios':[3,1.4]},layout='constrained');
for ax,pol in zip(axs,['POS','NEG']):
 d=p[p.Polarity==pol].sort_values('Relative_signal_pct');ax.barh(d.Reporting_name,d.Relative_signal_pct);ax.set_title(pol+' priority annotations');ax.set_xlabel('Relative peak area (% of retained polarity signal)');ax.grid(axis='x',alpha=.2)
save(fig,'Fig07_Priority_annotations',p)
print('Generated seven figures')
