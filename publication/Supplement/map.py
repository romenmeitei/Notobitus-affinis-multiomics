"""Figure 3. Qualitative synthesis of S01, S25, S38 and S40."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
D=Path(__file__).resolve().parent/'figures'
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'pathway'})
fig,ax=plt.subplots(figsize=(10,6.5))
fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,10),ylim=(0,6.5));ax.axis('off')
ink='#152f43';teal='#006858';rust='#963f1b';gray='#4a6170'
def t(x,y,s,c=ink,sz=12,b=False,ha='center'):
 ax.text(x,y,s,ha=ha,va='center',fontsize=sz,color=c,weight='bold' if b else 'normal')
def box(x,y,s,c,bg):
 ax.add_patch(FancyBboxPatch((x-1.52,y-.23),3.04,.46,boxstyle='round,pad=.02,rounding_size=.07',fc=bg,ec='none'))
 t(x,y,s,c,12,True)
t(.18,6.19,'A    Archived powder attributed to $\\it{Notobitus}$ $\\it{affinis}$',ink,15,True,'left')
for x,a,b in [(1.71,'Choline-like ion','m/z 104.1071   •   source unclear'),(5,'Putative GPC','m/z 258.1104   •   MS/MS'),(8.29,'Phosphoethanolamine?','m/z 140.0117   •   mass only')]:
 box(x,5.62,a,rust,'#fcf0e7');t(x,5.14,b,rust,10)
ax.plot([.2,9.8],[4.8]*2,color='#aec0c9',lw=1)
t(.18,4.44,'B    Kennedy pathway candidates in $\\it{Leptoglossus}$ $\\it{phyllopus}$',ink,15,True,'left')
for x,nodes,enz in [(1.9,['Choline','Phosphocholine','CDP-choline','Phosphatidylcholine'],['MP000004 / MP000005','MP000013','MP000024 ?']),(8.1,['Ethanolamine','Phosphoethanolamine','CDP-ethanolamine','Phosphatidylethanolamine'],['MP000006','MP000017','MP000027'])]:
 for i,s in enumerate(nodes):
  y=3.84-1.1*i
  t(x,y,s,ink,12,True)
  if i<3:
   ax.annotate('',(x,y-.94),(x,y-.775),arrowprops=dict(arrowstyle='->',color=teal,lw=1.5))
   box(x,y-.52,enz[i],teal,'#e0f3ef')
for i,s in enumerate(['Kinase','Cytidylyltransferase','Phosphotransferase']):t(5,3.32-1.1*i,s,gray,11)
t(5,.14,'Proposed enzyme-family placements only. The terminal substrate preference of MP000024 is unresolved.',gray,10)
for ext in ['svg','png']:fig.savefig(D/('Fig3.'+ext),dpi=320,metadata={'Date':None} if ext=='svg' else {})
