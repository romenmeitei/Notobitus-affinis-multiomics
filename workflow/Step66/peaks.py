import numpy as np,pandas as pd,matplotlib.pyplot as plt
from pathlib import Path
plt.rcParams.update({'font.size':10,'text.color':'#1b3746','axes.labelcolor':'#1b3746','svg.fonttype':'none','axes.spines.right':False,'axes.spines.top':False})
d=pd.read_csv('powder_local.tsv',sep='\t')
p=d[d.role=='sample'].pivot(index='seconds',columns='target',values='summed').iloc[:,:2]
def scan(t,y):
 assert np.all(y.max(axis=0)>0)
 a=np.argmax(y,axis=0)
 return [t[a[0]],t[a[1]],t[a[1]]-t[a[0]],a[1]-a[0],y[a[0],1]/y[:,1].max(),y[a[1],0]/y[:,0].max()]
rows=[['Powder',10,*scan(p.index.values,p.values)]]
fig,ax=plt.subplots(1,3,figsize=(11,4.6),gridspec_kw={'width_ratios':[1,1.1,.8]})
fig.subplots_adjust(top=.73,bottom=.28,left=.07,right=.97,wspace=.34)
colors=['#006e76','#bd501d']
for j,c in enumerate(colors):
 y=p.values[:,j];ax[0].plot(p.index,y/y.max(),'.-',lw=1.9,color=c,label=['m/z 104.1071','m/z 258.1104'][j])
for n in sorted(Path('.').glob('CK_*.npz')):
 z=np.load(n);t=z['time']
 for k,ppm in enumerate([5,10,20]):
  y=z['intensity'][:,k,-2:]
  rows.append([n.stem,ppm,*scan(t,y)])
  if ppm==10:
   for j,c in enumerate(colors):ax[1].plot(t,y[:,j]/y[:,j].max(),'.-',ms=3.5,lw=1.2,c=c,alpha=.62)
r=pd.DataFrame(rows,columns='run ppm apex104_s apex258_s delta_s delta_scans fraction258_at104 fraction104_at258'.split())
r.to_csv('apices.tsv',sep='\t',index=False)
for a,limits in zip(ax[:2],[(16,46),(30,60)]):
 a.set(xlim=limits,ylim=(-.025,1.07),xlabel='Run time (s)')
ax[0].set_ylabel('Fraction of channel maximum')
b=r.query('ppm==10')
ax[2].barh(range(len(b)),b.delta_s,color=['#334566']+['#80b5b1']*6,height=.52)
ax[2].set_yticks(range(len(b)),['Powder']+['Bee '+str(i) for i in range(1,7)])
ax[2].invert_yaxis();ax[2].set(xlim=(0,5.4),xlabel='Apex gap (s)')
for i,v in enumerate(b.delta_s):ax[2].text(v+.07,i,f'{v:.2f}',va='center',fontsize=9)
for a,title in zip(ax,['A   Insect powder','B   Bee hemolymph','C   258 minus 104']):
 a.set_title(title,loc='left',weight='bold',fontsize=11,pad=10)
fig.text(.045,.9,'At ±10 ppm, m/z 104 peaked before m/z 258',weight='bold',fontsize=17)
fig.legend(*ax[0].get_legend_handles_labels(),loc='upper right',bbox_to_anchor=(.99,.97),ncol=2,frameon=False)
fig.text(.045,.09,'Positive MS1, ±10 ppm. Each trace is scaled separately. Points mark scans from one powder extract and six honey bee control pools.',fontsize=9)
fig.text(.045,.044,'At ±5 ppm, only three of six bee pools retained this order. The powder gap spans one scan. Peak order cannot establish free choline.',fontsize=9)
for ext in ['png','svg']:fig.savefig('Step66.'+ext,dpi=300)
