import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np

d = Path(__file__).resolve().parent
with (d/'POS_A_F0006_Choline_Sample_XIC.csv').open() as f:
    rows=list(csv.DictReader(f))
t=np.array([float(r['retention_time_min']) for r in rows])
y=np.array([float(r['base_peak_intensity']) for r in rows])
apex=int(np.argmax(y))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
fig,axes=plt.subplots(1,2,figsize=(7.2,3.35),layout='constrained')
c='#245C83'
for ax in axes:
    ax.plot(t,y/1e6,color=c,linewidth=1.45)
    ax.set_ylim(0,1.32)
    ax.set_xlabel('Retention time (min)')
    ax.yaxis.set_major_locator(MultipleLocator(.3))
    ax.tick_params(direction='out',length=3)
axes[0].set_ylabel('Base peak intensity (×10⁶)')
axes[0].set_xlim(0,15)
axes[0].set_xticks([0,3,6,9,12,15])
axes[0].axvspan(.35,.75,color='#D9E7EE',alpha=.8,zorder=0)
axes[0].set_title('A  Full chromatogram',loc='left',weight='bold')
axes[1].set_xlim(.35,.75)
axes[1].set_xticks([.35,.45,.55,.65,.75])
axes[1].plot(t,y/1e6,'o',color=c,markersize=3.2)
axes[1].set_title('B  Peak detail',loc='left',weight='bold')
axes[1].annotate(f'{t[apex]:.4f} min\nm/z 104.10712',xy=(t[apex],y[apex]/1e6),xytext=(.57,1.18),ha='left',va='center',fontsize=8,arrowprops={'arrowstyle':'-','lw':.8,'color':'#555555'})
fig.suptitle('Putative choline | POS_A_F0006 | m/z 104.1071',fontsize=11,weight='bold')
fig.supxlabel('Sample only • solvent blank not included',fontsize=8,color='#555555')
for ext in ('pdf','svg','png','tiff'):
    fig.savefig(d/f'POS_A_F0006_Choline_Preliminary_XIC.{ext}',dpi=600,facecolor='white')
plt.close(fig)
