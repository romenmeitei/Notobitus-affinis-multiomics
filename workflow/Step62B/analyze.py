from pathlib import Path
import numpy as np,pandas as pd,sys,json,hashlib,zipfile
D=Path(__file__).resolve().parent
p=Path(sys.argv[1]);assert hashlib.sha256(p.read_bytes()).hexdigest()=='ce2843a1e00c538a000513549770911fe67b4c2d62f2aaadd13a6091025010f5'
z=zipfile.ZipFile(p);assert not z.testzip() and z.read('targets.tsv')==(D/'targets.tsv').read_bytes()
ref=json.loads((D/'expected.json').read_text());meta=json.loads(z.read('audit.json'))
T=pd.read_csv(D/'targets.tsv',sep='\t').set_index('Stable_Feature_ID')
def save(t,n):t.to_csv(D/(n+'.tsv'),sep='\t',index=False,float_format='%.11g')
def near(x,m,w=10):return abs(x-m)<=m*w/1e6
def area(x,l,r):
 t=x.index.values;u=np.r_[l,t[(t>l)&(t<r)],r];v=np.interp(u,t,x)
 return np.dot(np.diff(u),v[1:]+v[:-1])/2
X={};MS={};E={};B={}
for role in ['sample','blank']:
 name='POS_'+role;r=meta[name]
 def read(n):return pd.read_csv(z.open(name+'_'+n+'.tsv'),sep='\t',float_precision='round_trip')
 s=read('scans');f=read('peaks');a=s[s.level==1];assert len(a)==r['MS1']==ref[name]['MS1_scans'] and r['sha256']==ref[name]['sha256']
 assert s['index'].is_unique and f['index'].isin(s['index']).all() and np.array_equal(f.groupby('index').size().reindex(s['index'],fill_value=0),s.exported)
 assert a.exported.sum()==r['MS1_points'] and (a['mode']=='centroid').all()
 m=MS[role]=f[f['index'].isin(a['index'])].merge(a[['index','seconds']])
 e=s[s.level==2].copy();e['pre']=e.selected.fillna(e.isolation);E[role]=e
 B[role]={idx:h for idx,h in f[~f['index'].isin(a['index'])].groupby('index')}
 print(role,len(B[role]),r['selected_MS2'])
 for w in (5,10,20):
  x=pd.DataFrame(index=pd.Index(a.seconds,name='seconds'))
  for k,u in T.Sample_mz.items():x[k]=m[near(m.mz,u,w)].groupby('seconds').intensity.sum().reindex(x.index,fill_value=0)
  X[role,w]=x
  if w==10:save(x.reset_index(),role+'_traces')
grid=[];data=[];events=[]
for k,v in T.iterrows():
 t=v.Sample_rt*60;mass=v.Sample_mz
 row=dict(feature=k,mz=mass,t_s=t,original_pct=v.Relative_peak_area_percent,persistent=v.Persistent_blank_signal)
 for w in (5,10,20):
  a,b=[X[role,w][k] for role in ('sample','blank')]
  for h in (6,12,18,0):
   l,r=(t-h,t+h) if h else (max(a.index.min(),b.index.min()),min(a.index.max(),b.index.max()))
   A,C=area(a,l,r),area(b,l,r);ratio=A/C if C else np.nan
   grid.append([k,w,h,l,r,A,C,ratio])
   if w==10:row['ratio_'+str(h or 'full')]=ratio
  if w!=10:continue
  for role,y in [('sample',a),('blank',b)]:
   loc=y.loc[t-12:t+12];off=y[abs(y.index-t)>18]
   ev=E[role];ev=ev[near(ev.pre,mass)]
   row.update({role+'_'+n:val for n,val in dict(local_nonzero=sum(loc>0),local_n=len(loc),local_max=loc.max(),local_apex=loc.idxmax() if loc.max() else np.nan,full_apex=y.idxmax() if y.max() else np.nan,full_max=y.max(),off_median=off.median(),off_max=off.max(),detected=sum(y>0),events=len(ev),local_events=sum(abs(ev.seconds-t)<=12)).items()})
   m=MS[role];g=m[near(m.mz,mass)&(abs(m.seconds-t)<=12)].sort_values('intensity',ascending=False).drop_duplicates('index')
   err=(g.mz/mass-1)*1e6
   row[role+'_median_ppm']=err.median();row[role+'_sd_ppm']=err.std()
   for i in ev.itertuples(index=False):events.append([k,role,i.index,i.seconds,i.seconds-t,i.pre,i.energy,i.exported])
 row['apex_diff']=row['blank_local_apex']-row['sample_local_apex']
 data.append(row)
g=pd.DataFrame(grid,columns='feature ppm halfwidth_s_zero_full left_s right_s sample_area blank_area ratio'.split());save(g,'windows')
u=pd.DataFrame(data);save(u,'audit')
h=pd.DataFrame(events,columns='feature role idx seconds delta_s precursor energy n'.split());save(h,'events')
print(u[['feature','ratio_12','ratio_full','sample_local_apex','blank_local_apex','blank_full_apex','blank_full_max','blank_local_max','blank_events']].round(2).to_string(index=False))
print('counts',sum(u.blank_local_nonzero>0),sum(u.blank_detected>0),sum(abs(u.apex_diff)<2.24),sum(u.ratio_full>10),sum(u.ratio_full<1))
print(h[h.role=='blank'].groupby('feature').seconds.agg(['min','max','size']))
def score(sa,sb,pre):
 def peaks(role,i):
  f=B[role][i];return [(m,v) for m,v in zip(f.mz,f.intensity) if m<pre-1]
 a=peaks('sample',sa);b=peaks('blank',sb)
 pairs=sorted(((v*w,i,j) for i,(m,v) in enumerate(a) for j,(n,w) in enumerate(b) if abs(m-n)<=max(.002,(m+n)*5e-6)),reverse=True)
 used=set();other=set();dot=0
 for val,i,j in pairs:
  if i not in used and j not in other:used.add(i);other.add(j);dot+=val
 den=np.sqrt(sum(v*v for _,v in a)*sum(v*v for _,v in b))
 return len(used),dot/den if den else np.nan
pairs=[]
for k,ev in h.groupby('feature'):
 for s1 in ev[ev.role=='sample'].itertuples():
  for b1 in ev[(ev.role=='blank')&(ev.energy==s1.energy)].itertuples():
   pairs.append([k,s1.energy,s1.idx,b1.idx,s1.seconds,b1.seconds,abs(s1.seconds-b1.seconds),*score(s1.idx,b1.idx,T.loc[k].Sample_mz)])
c=pd.DataFrame(pairs,columns='feature energy sample_idx blank_idx sample_s blank_s gap_s matches cosine'.split());save(c,'matched_energy')
print(c[(c.feature=='POS_A_F1348')&(c.sample_s<603)].round(3).to_string(index=False))
for k in ['POS_A_F1348','POS_A_F1397']:
 d=c[(c.feature==k)&(c.gap_s<=2.24)];print(k,len(d),d.cosine.median(),sum((d.matches>=6)&(d.cosine>=.7)))
for k in ['POS_A_F1348','POS_A_F0933','POS_A_F1397','POS_A_F1329']:
 d=g[(g.feature==k)&(g.halfwidth_s_zero_full>0)];print(k,d.ratio.min(),d.ratio.max())
for role in ['sample','blank']:
 a=X[role,10];print('identical',np.array_equal(a.POS_A_F1329,a.POS_A_F1397))
for k,l,r in [('POS_A_F1348',522,546),('POS_A_F1329',570,588),('POS_A_F1329',588,608)]:
 v=[area(X[role,10][k],l,r) for role in ('sample','blank')];print(k,l,r,v[0]/v[1])
allpos=pd.read_csv(D/'inventory.tsv',sep='\t').query("Polarity=='POS'").set_index('Feature')
sensitivity=[]
for label,ids in [('Original',[]),('538 pair',['1329','1397']),('338 pair plus 282',['1348','1357','0933']),('All five',['1329','1397','1348','1357','0933'])]:
 y=allpos.drop(['POS_A_F'+i for i in ids]);s=y.groupby('ClassyFire_superclass').Sample_area.sum()*100/y.Sample_area.sum()
 sensitivity.append([label,','.join(ids),y.Sample_area.sum(),s['Lipids and lipid-like molecules'],s['Organic acids and derivatives'],s.idxmax()])
print(sensitivity)
save(pd.DataFrame(sensitivity,columns='test suffixes retained_area lipid_pct acid_pct leader'.split()),'sensitivity')
import matplotlib.pyplot as plt
navy='#17354b';teal='#007869';orange='#b64c19'
plt.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':navy})
fig,axs=plt.subplots(2,2,figsize=(11.6,7.2));fig.subplots_adjust(left=.09,right=.965,top=.845,bottom=.14,wspace=.26,hspace=.55)
fig.text(.04,.935,'Fatty-amide candidates in the extract and solvent',weight='bold',size=17)
for ax,(id,l,r,title) in zip(axs.flat,[('1348',500,640,'A    Erucamide-like channel, m/z 338.34269'),('0933',450,560,'B    Oleamide-like channel, m/z 282.27949'),('1397',535,645,'C    Shared trace, m/z 538.52')]):
 for role,col,lab in [('sample',teal,'Extract'),('blank',orange,'Solvent')]:
  y=X[role,10]['POS_A_F'+id].loc[l:r];ax.plot(y.index,y/1000,lw=1.7,color=col,label=lab)
 ax.set(xlabel='Retention time (s)',ylabel='MS1 signal (× 1,000)',xlim=(l,r))
 ax.set_title(title,weight='bold',loc='left',pad=10)
axs[0,0].legend(frameon=False,loc='upper left')
ax=axs[1,1];a1=np.arange(4)
for j,(name,col) in enumerate([('Lipid-like',teal),('Organic acids and derivatives',navy)]):
 bars=ax.barh(a1+(j-.5)*.34,[i[3+j] for i in sensitivity],height=.32,label=name,color=col)
 ax.bar_label(bars,fmt='%.2f',padding=2,fontsize=8)
ax.set_yticks(a1,['None','538 pair','338 pair\n+ 282','All five']);ax.set_xlim(0,34);ax.set_ylim(3.6,-1.2)
ax.legend(ncol=2,frameon=False,fontsize=8,loc='upper left')
ax.set_xlabel('Share of remaining positive-ion area (%)')
ax.set_title('D    Effect of excluding selected features',weight='bold',loc='left',pad=10)
fig.text(.04,.037,'A–C   Summed MS1 intensities within ±10 ppm, with separate scales across panels.   D   Each exclusion starts from the original inventory.',size=9)
for ext in ['png','svg']:fig.savefig(D/('Step62B.'+ext),dpi=320)
