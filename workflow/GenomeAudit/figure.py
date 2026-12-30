"""Create the phosphotransferase sensitivity figure from the split comparison."""
import csv,matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from pathlib import Path
D=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none','svg.hashsalt':'GenomeAudit'})
navy,teal,amber,gray='#142F47','#00776B','#AD4F12','#526475'
data={(r['Analysis'],r['Matrix'],r['Group']):r for r in csv.DictReader((D/'placements.tsv').open(),delimiter='\t')}
fig=plt.figure(figsize=(10,5.8))
fig.text(.04,.932,'Phosphotransferase placement across alignment choices',size=17,weight='bold',color=navy)
fig.text(.04,.875,'Comparative genome   •   $\\it{Leptoglossus}$ $\\it{phyllopus}$   •   GCA_041002905.1',color=gray,size=11)
rows=[('Full_70','Full 70%'),('Full_70_reduced','Full 70%, reduced'),('Full_80','Full 80%')]
for j,(group,title) in enumerate([('MP24 + R56','A    MP000024 + bbc reference'),('SELENOI side','B    MP000027 + SELENOI group')]):
    ax=fig.add_axes([.195+.432*j,.28,.342,.47])
    ax.set_title(title,loc='left',weight='bold',color=navy,pad=15,fontsize=11)
    ax.set(xlim=(80,103),ylim=(-.7,3.55),xticks=[80,85,90,95,100],yticks=[3,2,1,0])
    ax.set_yticklabels([r[1] for r in rows]+['391 aa, full 70%'] if j==0 else [])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7,colors=gray)
    ax.axvline(95,color=gray,lw=1,ls='--')
    ax.set_xlabel('Ultrafast bootstrap support (%)',color=gray,labelpad=10)
    for i,(n,l) in enumerate(rows+[rows[0]]):
        y=3-i
        ax.axhline(y,color='#E0E7EA',lw=.8,zorder=0)
        runs=[('selected',teal,'o',.13),('sensitivity',amber,'s',-.13)] if i<3 else [('extension',navy,'D',0)]
        for stage,c,mark,dy in runs:
            val=data[stage,'Phosphotransferase_'+n,group]['Fresh']
            x=float(val.split('/')[1])
            ax.scatter(x,y+dy,s=52,color=c,marker=mark,zorder=3)
            ax.text(x-0.72,y+dy,f'{x:g}',va='center',ha='right',size=9,color=c,weight='bold',bbox=dict(fc='white',ec='none',pad=.4))
for x,t,c in [(.045,'●  Original matrix, rerun',teal),(.327,'■  Realigned matrix',amber),(.575,'◆  Extended query',navy),(.809,'– –  95% cutoff',gray)]:
    fig.text(x,.126,t,color=c,weight='bold',size=9)
fig.text(.043,.063,'Full panels use 70% or 80% column occupancy. Reduced panels omit R0045 and R0123. Panel B includes R0123 when sampled.',color=gray,size=9)
fig.savefig(D/'placement.svg',metadata={'Date':None})
fig.savefig(D/'placement.png',dpi=300)
