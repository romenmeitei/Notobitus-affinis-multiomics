from pathlib import Path
import csv,matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
with (D/'subsets.tsv').open() as f:r=list(csv.DictReader(f,delimiter='\t'))
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.8))
fig.subplots_adjust(left=.09,right=.96,bottom=.24,top=.73,wspace=.24)
fig.text(.04,.91,'When does the leading positive-ion superclass change?',weight='bold',size=16,color='#193752')
fig.text(.04,.823,'All possible exclusions of one to five predicted fatty-amide features from the original inventory',size=10)
for ax,pool,title,color in [(a,'All','A    All 28 predicted fatty amides','#00786c'),(b,'Persistent_or_flagged','B    Nine flagged fatty amides','#ac491c')]:
 t=[v for v in r if v['inventory']=='Original' and v['pool']==pool]
 y=[float(v['pct']) for v in t]
 ax.bar(range(1,6),y,color=color,width=.6)
 for i,v in enumerate(t):ax.text(i+1,y[i]+.025*max(y),v['reversals']+'/'+format(int(v['combinations']),','),ha='center',fontsize=9)
 ax.set(xlabel='Number of features excluded',ylim=(0,1.24*max(y)),xticks=range(1,6))
 ax.set_title(title,loc='left',pad=9,size=11,weight='bold',color=color);ax.spines[['top','right']].set_visible(False)
a.set_ylabel('Exclusions reversing the ranking (%)')
fig.text(.04,.054,'Labels show reversals / subsets examined. Panels use different scales. These shares describe the inventory and are not probabilities of contamination.',fontsize=9)
for ext in ('png','svg'):fig.savefig(D/('Step64.'+ext),dpi=300)
