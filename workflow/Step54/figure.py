import matplotlib.pyplot as plt,csv
from pathlib import Path
root=Path(__file__).parent
d=sorted(csv.DictReader(open(root/'fragment_dependence.tsv'),delimiter='\t'),key=lambda r:-float(r['Cosine_removed']))
fig,ax=plt.subplots(figsize=(9.4,5.2));fig.subplots_adjust(left=.29,right=.94,bottom=.22,top=.77)
navy='#16344e';teal='#007869';rust='#ba5026'
for i,r in enumerate(d):
 x,y=map(float,[r['Cosine_removed'],r['Cosine']])
 ax.plot([x,y],[i,i],c='#a7bcc4',lw=2);ax.scatter([x,y],[i,i],color=[rust,teal],zorder=3,s=48)
 for v,c,sign in [(x,rust,-1),(y,teal,1)]:ax.text(v+.018*sign,i,f'{v:.3f}',ha='right' if sign<0 else 'left',va='center',color=c,fontsize=9)
ax.set_yticks(range(8),[r['Name']+(' (NEG)' if r['Feature'].startswith('NEG') else ' (POS)') for r in d]);ax.set_ylim(7.6,-.6);ax.set_xlim(.15,1.12);ax.set_xticks([.2,.4,.6,.8,1]);ax.set_xlabel('Spectral cosine');ax.grid(axis='x',alpha=.15);ax.spines[['right','left','top']].set_visible(False);ax.tick_params(axis='y',length=0)
fig.text(.045,.91,'Dependence of spectral similarity on the leading ion',weight='bold',color=navy,fontsize=16)
fig.text(.045,.83,'●  Archived spectrum pair',color=teal,fontsize=11);fig.text(.4,.83,'●  After excluding ±0.010 Da around the leading ion',color=rust,fontsize=11)
fig.text(.045,.065,'The leading matched ion contributes the most to the weighted dot product. Each pair is rescored after removal.',fontsize=9,color=navy)
fig.text(.045,.03,'Selected spectra only. Taurine is a diagnostic match. Names indicate candidate annotations, not confirmed identities.',fontsize=9,color=navy)
fig.savefig(root/'Step54.svg');fig.savefig(root/'Step54.png',dpi=360);fig.savefig('preview54.png',dpi=82)
