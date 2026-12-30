import csv,matplotlib.pyplot as plt
from pathlib import Path
d=Path(__file__).parent
plt.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(11,5.1),gridspec_kw={'width_ratios':[1,1.13]})
fig.subplots_adjust(top=.77,bottom=.24,left=.155,right=.96,wspace=.36)
navy='#183449';teal='#00796b';orange='#ba521e'
f=list(csv.DictReader(open(d/'all_features.tsv'),delimiter='\t'))
for j,(n,sel) in enumerate([('Queries',lambda r:True),('Primary match',lambda r:r['Winner_key']),('With a key',lambda r:int(r['Passing_keys'])),('One key',lambda r:int(r['Passing_keys'])==1)]):
 for k,(pol,col) in enumerate([('POS',teal),('NEG',navy)]):
  x=sum(1 for r in f if r['Feature'].startswith(pol) and sel(r));y=j+.31*k
  a.barh(y,x,height=.28,color=col,label=pol if not j else None);a.text(x+2,y,str(x),va='center',color=col)
a.set_yticks([i+.155 for i in range(4)],['Queries','Primary match','With a passing key','One passing key']);a.set_ylim(3.7,-.4);a.set_xlim(0,156);a.legend(frameon=False,ncol=2,loc='lower right');a.set_xlabel('Features')
s=list(csv.DictReader(open(d/'same_scan.tsv'),delimiter='\t'))
for id,col,name in [('POS_A_F0006',orange,'Choline-like'),('POS_A_F0041',teal,'GPC'),('POS_A_F0796',navy,'LPC 18:1')]:
 r=[t for t in s if t['Feature']==id];v=[len(r)]+[sum(t['Pass'+i]=='True' for t in r) for i in ['1','2']]
 b.plot(range(3),v,'o-',lw=2,color=col,label=name)
 for j,t in enumerate(v):b.text(j,t+(2 if id=='POS_A_F0006' else -3) if j==2 and t<=1 else t+1.5 if id!='POS_A_F0006' else t-3,str(t),ha='center',color=col)
b.set_xticks(range(3),['Original','One removed','Two removed']);b.set_xlim(-.22,2.23);b.set_ylim(-5,42);b.set_yticks(range(0,41,10));b.legend(frameon=False);b.set_ylabel('Passing reference records');b.set_xlabel('Sequential removal of leading ion windows')
for ax,title in zip([a,b],['A   Library competition','B   Same-scan sensitivity']):
 ax.set_title(title,loc='left',weight='bold',color=navy,pad=13)
fig.text(.045,.92,'Spectral evidence across 222 query features',weight='bold',size=16,color=navy)
fig.text(.045,.084,'A   Keys group candidate structures by connectivity. A single passing key does not confirm molecular identity.',size=9,color=navy)
fig.text(.045,.04,'B   Fixed scans and standard weighting. Counts include related library records.'+' GPC = glycerophosphocholine.',size=9,color=navy)
for ext in ['png','svg']:fig.savefig(d/('Step54B.'+ext),dpi=360)
fig.savefig('proof.png',dpi=85)
