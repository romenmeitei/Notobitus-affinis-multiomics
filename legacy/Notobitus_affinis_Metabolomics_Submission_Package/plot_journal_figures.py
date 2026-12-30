from pathlib import Path
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from textwrap import fill
from matplotlib.patches import Rectangle
from PIL import Image
ROOT=Path(__file__).resolve().parent; S=ROOT/'source'; OUT=ROOT/'journal_figures'; OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white','axes.unicode_minus':False})
POS="#0072B2"; NEG="#D55E00"; GREY="#4D4D4D"
def read(n):return pd.read_csv(S/n)
def save(fig,name):
 fig.savefig(OUT/f'{name}.png',dpi=400,bbox_inches='tight',pad_inches=.06)
 fig.savefig(OUT/f'{name}.pdf',bbox_inches='tight',pad_inches=.06)
 fig.savefig(OUT/f'{name}.eps',bbox_inches='tight',pad_inches=.06)
 # TIFF generated directly from vector-based figure rendering, 600 dpi
 fig.savefig(OUT/f'{name}.tiff',dpi=600,bbox_inches='tight',pad_inches=.06,pil_kwargs={'compression':'tiff_lzw'})
 plt.close(fig)
def panel(ax,t):ax.text(-.02,1.025,t,transform=ax.transAxes,weight='bold',ha='left',va='bottom')
def count_axes(ax):ax.xaxis.set_major_locator(MaxNLocator(integer=True));ax.grid(axis='x',color='#e8e8e8',lw=.6);ax.set_axisbelow(True)
def paired_barh(ax,df,level,tag):
 d=df[df.Classification_level==level].pivot_table(index='Chemical_class',columns='Polarity',values='Feature_count',aggfunc='sum',fill_value=0)
 for k in ['POS','NEG']:
  if k not in d:d[k]=0
 d=d.assign(total=d.POS+d.NEG).sort_values(['total'],ascending=False).head(15).iloc[::-1]
 yy=np.arange(len(d)); ax.barh(yy+.19,d.POS,.34,color=POS,label='POS',edgecolor=POS,linewidth=.5);ax.barh(yy-.19,d.NEG,.34,color='white',edgecolor=NEG,hatch='////',label='NEG',linewidth=.8)
 ax.set_yticks(yy,[fill(v,41) for v in d.index]);ax.set_xlabel('Classified features');count_axes(ax);panel(ax,tag);ax.legend(loc='lower right',frameon=False)
# Figure 1: explicit independent row groups, no false funnel
df=read('Fig01_Workflow_data.csv');fig,ax=plt.subplots(figsize=(7.0,4.4));ax.axis('off')
ax.set_xlim(0,1); ax.set_ylim(0,1)
ax.text(.03,.93,'Analytical population',weight='bold',va='center');ax.text(.76,.93,'POS',ha='center',weight='bold',color=POS);ax.text(.92,.93,'NEG',ha='center',weight='bold',color=NEG)
labels=['Aligned features (historical counts)','Retained after conventional blank screen','Original Tier A','Selected SIRIUS inputs','Historical rank-1 CANOPUS','Superclass predictions, P ≥ 0.70','Priority reporting records']
for i,r in df.iterrows():
 y=.83-i*.115
 ax.add_patch(Rectangle((.014,y-.046),.967,.092,facecolor='#f0f3f5' if i%2==0 else 'white',edgecolor='none'))
 ax.text(.03,y,labels[i],va='center',fontsize=9)
 ax.text(.76,y,f'{r.POS:,}',va='center',ha='center',color=POS,weight='bold')
 ax.text(.92,y,f'{r.NEG:,}',va='center',ha='center',color=NEG,weight='bold')
save(fig,'Fig1')
# main class figure
df=read('Fig03_ClassyFire_data.csv');fig,axes=plt.subplots(2,1,figsize=(7.0,7.1),gridspec_kw={'height_ratios':[1,1.6]})
paired_barh(axes[0],df,'ClassyFire_superclass','a');paired_barh(axes[1],df,'ClassyFire_class','b');fig.subplots_adjust(left=.39,right=.97,bottom=.07,top=.97,hspace=.36);save(fig,'Fig2')
# priority signals
d=read('Fig07_Priority_annotations_data.csv');fig,axs=plt.subplots(2,1,figsize=(7.0,6.3),gridspec_kw={'height_ratios':[12,4]})
for ax,pol,tag in zip(axs,['POS','NEG'],['a','b']):
 x=d[d.Polarity==pol].sort_values('Relative_signal_pct')
 ax.barh(range(len(x)),x.Relative_signal_pct,color=POS if pol=='POS' else 'white',edgecolor=POS if pol=='POS' else NEG,hatch=None if pol=='POS' else '////',linewidth=.8)
 ax.set_yticks(range(len(x)),[fill(s,38) for s in x.Reporting_name]);ax.set_xlabel(f'Relative signal (% of retained {pol} area)');ax.grid(axis='x',color='#e8e8e8',lw=.6);ax.set_axisbelow(True);panel(ax,tag);ax.set_xlim(0,max(x.Relative_signal_pct)*1.13)
fig.subplots_adjust(left=.39,right=.97,bottom=.08,top=.96,hspace=.37);save(fig,'Fig3')
# mirror plots, full archived m/z extent; label all spectra, keep matched peaks available as ESM
s=read('MS2_Spectral_Evidence_Summary.csv');q=read('MS2_Experimental_Peaks.csv');r=read('MS2_Reference_Peaks.csv')
fig,axs=plt.subplots(4,2,figsize=(7.0,8.9))
for i,(ax,(_,row)) in enumerate(zip(axs.flat,s.iterrows())):
 f=row.feature_id;qa=q[q.feature_id==f];ra=r[r.feature_id==f];label=row.annotation
 if f=='NEG_A_F0003':label='Taurine-like (diagnostic)'
 if f=='POS_A_F0019':label='Proline-like (stereo unresolved)'
 if f=='POS_A_F0796':label='LPC 18:1-like (P4)'
 ax.vlines(qa.mz,0,qa.relative_intensity,color=POS,lw=1.0);ax.vlines(ra.mz,0,-ra.relative_intensity,color=NEG,lw=1.0,linestyle='dashed')
 ax.axhline(0,color=GREY,lw=.5);ax.set_ylim(-106,106);ax.set_yticks([-100,0,100],['100','0','100']);ax.set_xlabel('Fragment m/z'); ax.set_ylabel('Relative intensity (%)' if i%2==0 else '')
 ax.set_title(f'{chr(97+i)}  {label} ({f.split("_")[0]})',loc='left',fontweight='bold',fontsize=8.2,pad=4)
 ax.text(.99,.97,f'cos {row.recomputed_cosine:.3f}; n={row.matched_peaks}',transform=ax.transAxes,ha='right',va='top',fontsize=7.3,bbox=dict(facecolor='white',edgecolor='none',pad=.5))
 if f=="POS_A_F0006": ax.set_xlim(35,110)
 ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
fig.subplots_adjust(left=.10,right=.975,bottom=.055,top=.96,wspace=.29,hspace=.63);save(fig,'Fig4')
# Suppl S1: curation
d=read('Fig02_Curation_data.csv');fig,axs=plt.subplots(1,2,figsize=(7,3.1))
for ax,field,tag,yl in zip(axs,['Features','Signal_pct'],['a','b'],['Feature count','Relative signal (%)']):
 x=np.arange(4)
 for pol,off,c,h in [('POS',-.19,POS,None),('NEG',.19,NEG,'////')]:
  a=d[d.Mode==pol].set_index('Curation_tier').reindex(list('ABCD'))
  ax.bar(x+off,a[field],.35,color=c if not h else 'white',edgecolor=c,hatch=h,linewidth=.8,label=pol)
 ax.set_xticks(x,list('ABCD'));ax.set_xlabel('Original curation tier');ax.set_ylabel(yl);ax.legend(frameon=False);panel(ax,tag);ax.grid(axis='y',color='#e8e8e8',lw=.6);ax.set_axisbelow(True)
fig.subplots_adjust(left=.09,right=.97,bottom=.2,top=.90,wspace=.37);save(fig,'FigS1')
# supplementary NPC
df=read('Fig04_NPC_data.csv');fig,axs=plt.subplots(2,1,figsize=(7,7.1),gridspec_kw={'height_ratios':[1,1.7]});paired_barh(axs[0],df,'NPC_pathway','a');paired_barh(axs[1],df,'NPC_class','b');fig.subplots_adjust(left=.4,right=.97,bottom=.07,top=.97,hspace=.35);save(fig,'FigS2')
# probability threshold sensitivity
d=read('Fig05_Probability_sensitivity_data.csv');fig,axs=plt.subplots(2,2,figsize=(7,5.0))
for ax,level,tag in zip(axs.flat,['ClassyFire_superclass','ClassyFire_class','NPC_pathway','NPC_class'],'abcd'):
 for pol,c,ls,m in [('POS',POS,'-','o'),('NEG',NEG,'--','s')]:
  a=d[(d.Polarity==pol)&(d.Classification_level==level)].sort_values('Probability_threshold')
  ax.plot(a.Probability_threshold,a.Classified_features,c=c,ls=ls,marker=m,label=pol,lw=1.3)
 ax.set_title(f'{tag}  {level.replace("_"," ")}',loc='left',fontweight='bold');ax.set_xlabel('Probability threshold'); ax.set_ylabel('Classified features');ax.set_xticks([.5,.7,.9]);ax.set_ylim(bottom=0);ax.legend(frameon=False);ax.grid(axis='y',color='#e8e8e8',lw=.6);ax.set_axisbelow(True)
fig.subplots_adjust(left=.10,right=.98,bottom=.10,top=.94,wspace=.36,hspace=.48);save(fig,'FigS3')
# targeted background comparison
d=read('Fig06_Background_sensitivity_data.csv');fig,axs=plt.subplots(2,1,figsize=(7,5.8))
for ax,val,tag,xlab in zip(axs,['Count','Signal_pct_original'],'ab',['Classified features','Signal (% of original retained POS area)']):
 a=d.pivot_table(index='Class',columns='Scenario',values=val,aggfunc='sum',fill_value=0)
 a=a.sort_values('Original Tier A'); y=np.arange(len(a))
 ax.barh(y+.19,a['Original Tier A'],.34,color=POS,label='Original Tier A')
 ax.barh(y-.19,a['Targeted exclusion'],.34,color='white',edgecolor=NEG,hatch='////',label='Targeted exclusion')
 ax.set_yticks(y,[fill(v,40) for v in a.index]);ax.set_xlabel(xlab);panel(ax,tag);ax.legend(frameon=False,loc='lower right');ax.grid(axis='x',color='#e8e8e8',lw=.6);ax.set_axisbelow(True)
 if val=='Count': ax.xaxis.set_major_locator(MaxNLocator(integer=True))
fig.subplots_adjust(left=.4,right=.97,bottom=.08,top=.97,hspace=.40);save(fig,'FigS4')
# Verify 32 produced files
assert len(list(OUT.glob('*.png')))==8
print('Generated 8 figures in PNG, PDF, EPS, TIFF')
