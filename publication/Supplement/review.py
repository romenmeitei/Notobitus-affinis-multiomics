"""Run with Python 3.12, pandas 2.2.3 and matplotlib 3.10.8."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
D=Path(__file__).resolve().parent
def t(n):return pd.read_csv(next((D/'tables').glob(n+'_*.tsv')),sep='\t')
a=t('S01')
assert a.Feature.is_unique and len(a)==1780 and a.shortlist.sum()==4
assert a.groupby('Polarity').size().to_dict()=={'NEG':540,'POS':1240}
q=t('S03')
assert len(q)==222 and q.Primary.sum()==48 and set(q.Feature[q.Shortlist])==set(a.Feature[a.shortlist])
g=t('S11')
assert len(g)==72 and (g.lipid>g.acid).all() and (g.leader=='Lipids and lipid-like molecules').all()
m=t('S12')
s=m.query('removed==5 and inventory=="Original" and pool=="All"').iloc[0]
assert s.combinations==98280 and s.reversals==1693
pos=a[a.Polarity=='POS']
def shares(x):
    y=x[x.ClassyFire_superclass_p>=.7].groupby('ClassyFire_superclass').Sample_area.sum()*100/x.Sample_area.sum()
    return [y[k] for k in ('Lipids and lipid-like molecules','Organic acids and derivatives')]
def grid(w):
    r=g.query('inventory=="original" and ppm==10 and threshold==5 and halfwidth_s_zero_full==@w').iloc[0]
    x=pos[~pos.Feature.isin(r.removed_ids.split(','))]
    u,v=shares(x)
    assert abs(u-r.lipid)<1e-6 and abs(v-r.acid)<1e-6
    return u,v
r=pos[~pos.Feature.str[-4:].isin(['1348','1357','0933','1329','1397'])]
vals=[shares(pos),grid(12),grid(0),shares(r)]
print(vals,'minimum gap',min(g.lipid-g.acid))
assert [[round(x,2) for x in row] for row in vals]==[[27.99,15.42],[25.26,16.0],[23.27,16.43],[15.3,18.13]]
print('PASS')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none','svg.hashsalt':'Notobitus'})
fig,ax=plt.subplots(figsize=(8,3.6))
fig.subplots_adjust(left=.28,right=.98,top=.79,bottom=.23)
ax.set_xlim(0,33)
ax.set_ylim(-.55,3.55)
ax.set_yticks([3,2,1,0],['Baseline','Local blank screen','Full-run blank screen','Five signals removed'])
ax.set_xlabel('Share of remaining positive-ion area (%)',labelpad=9)
ax.grid(axis='x',color='#e4e8ed')
ax.spines[:].set_visible(False)
ax.tick_params(length=0,pad=6)
ax.axhspan(-.5,.5,color='#f2f4f7',zorder=-1)
for i,(u,v) in enumerate(vals):
    y=3-i
    ax.plot([u,v],[y,y],color='#94a4ad',lw=1.7)
    for x,c,s,l in [(u,'#00796B','o','Lipid-like'),(v,'#AA4919','s','Organic acids and derivatives')]:
        ax.scatter(x,y,s=65,color=c,marker=s,zorder=5,label=l if i==0 else None)
        ax.text(x+(.8 if x==max(u,v) else -.8),y,f'{x:.2f}',ha='left' if x==max(u,v) else 'right',va='center',color=c,weight='bold')
ax.legend(loc='upper center',bbox_to_anchor=(.36,1.35),ncol=2,frameon=False)
fig.savefig(D/'figures/Fig2.png',dpi=350)
fig.savefig(D/'figures/Fig2.svg',metadata={'Date':None})
