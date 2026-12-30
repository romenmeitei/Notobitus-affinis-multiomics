import matplotlib.pyplot as plt,csv
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none'})
r=[x for x in csv.DictReader(open('signals.tsv'),delimiter='\t') if x['Relationship']!='other']
fig=plt.figure(figsize=(10,8.3),facecolor='white');a=fig.add_axes([0,0,1,1]);a.set(xlim=(0,100),ylim=(0,83));a.axis('off')
ink='#142F46';t='#006F68';b='#405AA0';g='#486175'
def tx(x,y,s,size=10,c=ink,bold=False,align='left'):
 a.text(x,y,s,ha=align,va='center',color=c,fontsize=size,weight='bold' if bold else 'normal')
def line(y):a.plot([4,96],[y,y],lw=.8,c='#C6D4DB')
tx(4,79,'A    Lipid-related signals in $\\it{Notobitus\\ affinis}$',15,ink,True)
tx(4,75.7,'Peak area as a percentage of all retained signal within each ionization mode',10,g)
for x,s in [(4,'Annotation'),(29,'Mode'),(41,'Relative signal'),(81,'Area rank')]:tx(x,71.7,s,9,g,True)
line(70)
for j,x in enumerate(r):
 y=67.5-3.65*j-(.85 if j==5 else 0);v=float(x['Signal_pct']);c=t if j<5 else b
 if j==5:line(y+2.35)
 tx(4,y,x['Name'].replace('Tentative ',''),10,ink,j==0);tx(29,y,'POS' if j<5 else 'NEG',9,c,True)
 a.barh(y,v*18,left=41,height=1.8,color=c)
 tx(42+v*18,y,f'{v:.3f}%',9,c,True);tx(81,y,x['Rank_retained']+(' / 1,240' if j<5 else ' / 540'),10)
tx(4,44.8,'Choline, glycerophosphocholine and LPC assignments are putative. Both LPE assignments are tentative.',9.4,g)
line(42)
tx(4,38.7,'B    Kennedy pathway candidates in $\\it{Leptoglossus\\ phyllopus}$',15,ink,True)
tx(4,35.5,'Arrows show canonical reactions. Labels identify comparative protein candidates for each step.',10,g)
for j,(names,genes) in enumerate([(['Choline','Phosphocholine','CDP-choline','Phosphatidylcholine'],['CHK-like\nMP000004 / MP000005','PCYT1-like\nMP000013','bbc-like*\nMP000024']),(['Ethanolamine','Phosphoethanolamine','CDP-ethanolamine','Phosphatidylethanolamine'],['ETNK-like\nMP000006','PCYT2-like\nMP000017','EPT-like*\nMP000027'])]):
 y=30-j*12
 for i,name in enumerate(names):
  x=[12,36,60,86][i];w=[16,18.5,17,21][i];hit=i==j==0
  a.add_patch(FancyBboxPatch((x-w/2,y-2),w,4,boxstyle='round,pad=.15,rounding_size=.55',fc='#DDF3ED' if hit else '#F0F4F7',ec=t if hit else '#C8D4DB',lw=.9))
  tx(x,y,name,9,t if hit else ink,True if hit else False,'center')
  if i<3:
   a.annotate('',xy=([26.5,51.3,75.3][i],y),xytext=(x+w/2+.2,y),arrowprops=dict(arrowstyle='->',color=g,lw=1.25))
   tx([23.6,48.5,72][i],y-5.2,genes[i],9,b,True,'center')
line(9.3)
tx(4,6.7,'Only choline (green) appears among the 16 priority annotations from N. affinis across the eight pathway nodes shown.',9.1,g)
tx(4,4.2,'* Terminal enzyme labels describe sequence relationships. Substrate specificity and pathway activity remain unverified.',9.1,g)
tx(4,1.9,'LPC, lysophosphatidylcholine.  LPE, lysophosphatidylethanolamine.  CDP, cytidine diphosphate.',9.1,g)
fig.savefig('Step50_Integration.svg');fig.savefig('Step50_Integration.png',dpi=450);fig.savefig('../proof50.png',dpi=93)
