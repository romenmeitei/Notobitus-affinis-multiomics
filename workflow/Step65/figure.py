import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib.colors import Normalize
plt.rcParams.update({'font.size':10,'text.color':'#17324a','axes.labelcolor':'#17324a','svg.fonttype':'none'})
fig,axs=plt.subplots(1,2,figsize=(10,5.5))
fig.subplots_adjust(top=.76,bottom=.23,left=.14,right=.9,wspace=.35)
fig.text(.045,.9,'Lipid-like features retain the largest area share',fontsize=19,weight='bold')
fig.text(.045,.835,'Notobitus powder   /   Positive mode   /   Only predicted fatty amides were screened against the solvent blank',fontsize=10)
d=pd.read_csv('grid.tsv',sep='\t')
for ax,(name,g),title in zip(axs,d.groupby('inventory'),['A   Original inventory','B   After ion grouping']):
 g=g.copy();g['gap']=g.lipid-g.acid
 a=g.pivot(index='ppm',columns=['halfwidth_s_zero_full','threshold'],values='gap').values
 im=ax.imshow(a,aspect='auto',norm=Normalize(0,13),cmap='BuGn')
 ax.set_xticks([1,4,7,10],['Full run','±6 s','±12 s','±18 s'])
 ax.set_yticks(range(3),['5 ppm','10 ppm','20 ppm'])
 ax.set_title(title,loc='left',fontsize=12,weight='bold',pad=12)
 for (y,x),v in np.ndenumerate(a):ax.text(x,y,f'{v:.1f}',fontsize=8.3,color='white' if v>8 else '#102736',ha='center',va='center')
 for x in [2.5,5.5,8.5]:ax.axvline(x,color='white',lw=2)
 ax.tick_params(length=0,pad=7)
 for s in ax.spines.values():s.set_visible(False)
fig.colorbar(im,cax=fig.add_axes([.92,.23,.012,.53])).outline.set_visible(False)
fig.text(.045,.105,'Cells show lipid-like minus organic-acid area shares in percentage points. Positive values favor lipid-like features.',fontsize=10)
fig.text(.045,.052,'Within each window, columns run left to right from 3× to 5× to 10× sample-to-blank thresholds. One extract and one blank.',fontsize=9)
for ext in ['png','svg']:fig.savefig('Step65.'+ext,dpi=300)
