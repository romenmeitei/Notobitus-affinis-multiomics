from pathlib import Path
import pandas as pd, numpy as np,zipfile
D=Path(__file__).resolve().parent
def read(n):return pd.read_csv(D/(n+'.tsv'),sep='\t').set_index('Feature')
def save(df,n):df.to_csv(D/(n+'.tsv'),sep='\t',index=False,float_format='%.10g')
a=read('inventory');d=read('decisions').loc[a.index];s=read('spectral')
S,C,B='ClassyFire_superclass','ClassyFire_class','ClassyFire_subclass'
L='Lipids and lipid-like molecules';F='Fatty amides';A='Sample_area'
assert len(a)==1780 and d.notna().all().all()
q=a[a[S]==L].join(s[['Passing_keys','Winner_key','Best_key','Second_key','Margin','SIRIUS_top_key']])
q['key_agreement']=q.Best_key.eq(q.SIRIUS_top_key)&q.Best_key.notna()
save(q.reset_index(),'lipid_review')
print(q.groupby(['Polarity','spectral_review']).size(),q.groupby('Polarity').key_agreement.sum())
results=[];ranks=[]
for k in d.columns[4:]:
 bg,g=k.split('_')
 for rule in (['largest'] if g=='Individual' else ['largest','consensus']):
  for mode in ['POS','NEG']:
   y=a[(a.Polarity==mode)&(d[k]=='retained')].copy()
   if rule=='consensus':
    for col in (S,C,B):
     conflict=a.groupby(d[g])[col].nunique()>1
     y.loc[d.loc[y.index,g].map(conflict),col]=np.nan
   lip=y[y[S]==L];tot=y[A].sum()
   for (cl,sub),v in lip.fillna({C:'Unassigned',B:'Unassigned'}).groupby([C,B]):
    results.append([mode,bg,g,rule,cl,sub,len(v),v[A].sum(),100*v[A].sum()/tot,100*v[A].sum()/lip[A].sum(),v.area_pct.sum()])
   am=lip[lip[B]==F]
   z=y.drop(am.index)
   u=z.groupby(S)[A].sum().sort_values(ascending=False)
   ranks.append([mode,bg,g,rule,len(y),len(lip),len(am),100*lip[A].sum()/tot,100*am[A].sum()/tot,100*am[A].sum()/lip[A].sum(),am.area_pct.sum(),u.index[0],100*u.iloc[0]/z[A].sum(),100*u.get(L,0)/z[A].sum(),100*(lip[A].sum()-am[A].sum())/tot])
p=pd.DataFrame(results,columns='mode background grouping rule class subclass n area pct_mode pct_lipid pct_original'.split())
r=pd.DataFrame(ranks,columns='mode background grouping rule total_n lipid_n amide_n lipid_pct amide_pct amide_share original_amide_pct leader_without_amides leader_pct_remaining lipid_pct_remaining lipid_pct_fixed_without_amides'.split())
save(p,'profiles');save(r,'sensitivity')
assert np.allclose(p.groupby(['mode','background','grouping','rule']).pct_lipid.sum(),100)
ref=pd.read_csv(D/'reference.tsv',sep='\t');check=r.merge(ref,on=['mode','background','grouping','rule'],validate='1:1');assert len(check)==70 and np.allclose(check.lipid_pct,check.lipids_pct) and (check.total_n==check.remaining).all()
pos=r[r['mode']=='POS'];print(pos.groupby('leader_without_amides').size());print(pos[['amide_pct','amide_share']].agg(['min','max']))
print(pos[(pos.rule=='largest')&(pos.grouping.isin(['Individual','Expanded']))].round(3).to_string(index=False))
t=pd.read_csv(D/'links.csv')
save(t[t.Lower_mz_ID.isin(q.index)|t.Higher_mz_ID.isin(q.index)],'links_review')
z=zipfile.ZipFile(D/'queries.zip')
hits=[]
for n in z.namelist():
 k=Path(n).stem;blocks=[]
 for line in z.read(n).decode().splitlines():
  if line.startswith('>parentmass'):pm=float(line.split()[1])
  if line.startswith('>collision'):blocks.append((line.split()[1],[]))
  if blocks and line and line[0].isdigit():blocks[-1][1].append(tuple(map(float,line.split()[:2])))
 for j,(ce,h) in enumerate(blocks,1):
  top=max(i for x,i in h)
  for m in [338.342688,313.273865,104.107104,184.07332,281.24860,253.2173,140.01182,196.03803,pm-141.019094,pm-18.010565]:
   if m>=pm-1:continue
   v,x=max([(i,x) for x,i in h if abs(x-m)<=m*1e-5],default=(0,np.nan))
   hits.append([k,pm,j,ce,m,x,100*v/top,v>=top*.01])
h=pd.DataFrame(hits,columns='feature parent block CE probe observed pct_base hit'.split());save(h,'product_checks')
print(h[h.hit].groupby(['feature','probe']).size().to_string())
base=a[a.Polarity=='POS'];am=base[(base[S]==L)&(base[B]==F)]
v=[];pair=['POS_A_F1348','POS_A_F1357']
for test,exclude in [('Original',[]),('G0003 pair',pair),('G0003 and F0933',pair+['POS_A_F0933']),('Persistent amides',am[am.Persistent_blank_signal=='YES'].index),('Persistent or flagged amides',am[(am.Persistent_blank_signal=='YES')|am.flag14].index),('All predicted fatty amides',am.index)]:
 y=base.drop(exclude);w=y.groupby(S)[A].sum().sort_values(ascending=False);t=y[A].sum()
 v.append([test,len(exclude),t,w[L]*100/base[A].sum(),w[L]*100/t,w['Organic acids and derivatives']*100/t,w.index[0],','.join(exclude)])
tests=pd.DataFrame(v,columns='test excluded_n retained_area lipid_pct_original lipid_pct_retained organic_acid_pct_retained leading_superclass omitted'.split())
save(tests,'amide_exclusions');print(tests.iloc[:,:7].round(3).to_string(index=False))
print(q[q.key_agreement][['Passing_keys','Best_key','Persistent_blank_signal']])
import matplotlib.pyplot as plt
navy='#17354b';teal='#00796d';orange='#b54b1e'
plt.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'text.color':navy})
fig,(ax,b)=plt.subplots(1,2,figsize=(12,5.6),gridspec_kw={'width_ratios':[.93,1.07]})
fig.subplots_adjust(left=.19,right=.97,bottom=.25,top=.74,wspace=.62)
fig.text(.035,.915,'Fatty amides drive the positive-mode lipid profile',size=17,weight='bold')
fig.text(.035,.838,'Predicted classes in the powder extract   /   Positive-ion mode   /   1,240 retained features',color=navy)
j=q[q.Polarity=='POS'];r1=j.groupby(j[C].fillna('Unassigned')).area_pct.sum()
r1['Fatty Acyls']-=am.area_pct.sum()
values=[am.area_pct.sum(),r1['Unassigned'],r1['Glycerolipids'],r1['Fatty Acyls'],r1['Steroids and steroid derivatives'],r1['Glycerophospholipids']]
assert np.isclose(sum(values),j.area_pct.sum())
bars=ax.barh(range(6),values,color=[orange]+[navy]*5,height=.56)
ax.bar_label(bars,fmt='%.2f',padding=3,fontsize=9)
ax.set_yticks(range(6),['Fatty amides','Class unresolved','Glycerolipids','Other fatty acyls','Steroids and derivatives','Glycerophospholipids'])
ax.set_xlim(0,29);ax.set_xlabel('Share of original positive area (%)')
for k,col,label,off in [('lipid_pct_retained',teal,'Lipid-like',-.16),('organic_acid_pct_retained',navy,'Organic acids and derivatives',.16)]:
 bars=b.barh(np.arange(6)+off,tests[k],height=.29,color=col,label=label)
 b.bar_label(bars,fmt='%.1f',padding=3,fontsize=8)
b.set_yticks(range(6),['None','G0003 pair','Pair + F0933','Persistent amides','Persistent or\nflagged amides','All fatty amides'])
b.set_xlim(0,33);b.set_xlabel('Share of remaining positive area (%)')
b.legend(frameon=False,ncol=2,fontsize=9,loc='upper center',bbox_to_anchor=(.45,-.19))
for x,title in [(ax,'A    Lipid-like features'),(b,'B    Effect of exclusions')]:
 x.set_title(title,loc='left',weight='bold',pad=12);x.tick_params(axis='y',length=0,pad=7);x.invert_yaxis()
fig.text(.035,.032,'Exclusions test sensitivity to uncertain origin. Each row starts from the same inventory. G0003 groups the erucamide-like signal with a possible dimer.',size=9)
for ext in ['png','svg']:fig.savefig(D/('Step61.'+ext),dpi=320)
