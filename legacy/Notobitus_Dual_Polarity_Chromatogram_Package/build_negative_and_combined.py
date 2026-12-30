from pathlib import Path
import csv,json,hashlib
import numpy as np
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, ScalarFormatter, MultipleLocator

root=Path(__file__).resolve().parent
D=root/'NEG'; C=root/'Combined'
src=D/'NEG_ALL.xlsx'
targets=[
(14,'Uric acid','Putative structure',167.0212,.5359),
(3,'Taurine','Tentative structure',124.0075,.49871665),
(53,'Protocatechuic aldehyde','Putative structure',137.0246,2.4327166),
(198,'LPE 18:1','Tentative lipid species',478.2931,7.1595836)]
w=openpyxl.load_workbook(src,data_only=True,read_only=True)
rows=list(w['xydata'].values)
assert len(rows[0])==16 and rows[0][12]=='neg-Rojen_powder_MS2.mzML'
neg={}
for i,(fid,name,conf,mz,rt) in enumerate(targets):
 k=3*i
 assert f'm/z {mz:.4f}' in rows[0][k]
 pts=np.array([(r[k],r[k+1]) for r in rows[2:] if isinstance(r[k],(int,float)) and isinstance(r[k+1],(int,float))])
 assert (np.diff(pts[:,0])>0).all() and np.isfinite(pts).all() and (pts[:,1]>=0).all()
 assert abs(pts[pts[:,1].argmax(),0]-rt)<1e-6
 neg[fid]=(name,conf,mz,rt,pts)
bpc=np.array([(r[12],r[13],r[14]) for r in rows[2:] if all(isinstance(r[i],(int,float)) for i in (12,13,14))])
assert len(bpc)==404 and (np.diff(bpc[:,0])>0).all()
order=[3,14,53,198]
with (D/'NEG4_feature_segments.csv').open('w',newline='') as f:
 writer=csv.writer(f);writer.writerow(['feature_id','candidate_annotation','confidence','target_mz','retention_time_min','exported_intensity'])
 for fid in order:
  name,conf,mz,rt,pts=neg[fid]
  for t,y in pts:writer.writerow([f'NEG_A_F{fid:04d}',name,conf,mz,t,y])
with (D/'NEG_sample_BPC.csv').open('w',newline='') as f:
 writer=csv.writer(f);writer.writerow(['retention_time_min','base_peak_intensity','base_peak_mz']);writer.writerows(bpc)
with (D/'NEG4_peak_summary.csv').open('w',newline='') as f:
 writer=csv.writer(f);writer.writerow(['feature_id','candidate_annotation','confidence','target_mz','apex_rt_min','apex_intensity','points','start_rt_min','end_rt_min'])
 for fid in order:
  name,conf,mz,rt,pts=neg[fid]
  writer.writerow([f'NEG_A_F{fid:04d}',name,conf,mz,*pts[pts[:,1].argmax()],len(pts),pts[0,0],pts[-1,0]])
posaudit=json.loads((root/'POS'/'audit.json').read_text())
assert hashlib.sha256((root/'POS'/'All.xlsx').read_bytes()).hexdigest()==posaudit['source_sha256']
with (root/'POS'/'POS_sample_BPC.csv').open() as f:
 pbpc=np.array([[float(r[k]) for k in ('retention_time_min','base_peak_intensity','base_peak_mz')] for r in csv.DictReader(f)])
assert len(pbpc)==404
with (root/'POS'/'POS12_peak_summary.csv').open() as f:psummary=list(csv.DictReader(f))
assert len(psummary)==12
colors={3:'#0072B2',14:'#D55E00',53:'#009E73',198:'#7857A4'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelpad':4})
def save(fig,stem):
 for ext in ('png','pdf','svg','tiff'):
  kw={'dpi':600,'facecolor':'white'}
  if ext=='tiff':kw['pil_kwargs']={'compression':'tiff_lzw'}
  fig.savefig(stem.with_suffix('.'+ext),**kw)
 plt.close(fig)
def plot_region(ax,ids,limits,normalized=False):
 for fid in ids:
  name,conf,mz,rt,p=neg[fid]
  y=p[:,1]/p[:,1].max()*100 if normalized else p[:,1]
  ax.plot(p[:,0],y,'o-',ms=3,lw=1.3,color=colors[fid],label=f'{fid} · {name}')
 ax.set(xlim=limits,ylim=(0,108) if normalized else (0,None),xlabel='Retention time (min)',ylabel='Relative peak intensity (%)' if normalized else 'Exported intensity (a.u.)')
 ax.xaxis.set_major_locator(MaxNLocator(4))
 if not normalized:
  sf=ScalarFormatter(useMathText=True);sf.set_powerlimits((0,0));ax.yaxis.set_major_formatter(sf)
  ax.yaxis.set_major_locator(MaxNLocator(4))
fig=plt.figure(figsize=(8.25,5.75),layout='constrained');gs=fig.add_gridspec(2,3,height_ratios=(1,1))
ax=fig.add_subplot(gs[0,:]);ax.plot(bpc[:,0],bpc[:,1]/1e6,color='#555A62',lw=1.15);ax.set(xlim=(0,15),ylim=(0,.72),xlabel='Retention time (min)',ylabel='Base peak intensity (×10⁶)')
for a,b,c in [(.35,.75,'#DCEBFA'),(2.22,2.62,'#DDF1E4'),(6.98,7.38,'#EDE3F5')]:ax.axvspan(a,b,color=c,alpha=.85,zorder=0)
ax.set_title('A  Negative-ion sample base peak chromatogram',loc='left',weight='bold')
for k,(ids,lims,title) in enumerate([([3,14],(.35,.75),'B  Early features'),([53],(2.22,2.62),'C  Feature 53'),([198],(6.98,7.38),'D  Feature 198')]):
 ax=fig.add_subplot(gs[1,k]);plot_region(ax,ids,lims);ax.set_title(title,loc='left',weight='bold')
 if len(ids)>1:ax.legend(['3','14'],title='Row ID',loc='upper right',fontsize=7,title_fontsize=7,frameon=False)
fig.suptitle('Negative-ion chromatographic profile of $\\it{Notobitus\\ affinis}$',fontsize=12,weight='bold')
fig.supxlabel('Sample only; detected feature segments shown on their own retention-time ranges.',fontsize=8,color='#555555')
save(fig,D/'NEG4_BPC_and_feature_segments')

fig,axs=plt.subplots(2,2,figsize=(7.5,5.6),layout='constrained')
for i,(fid,ax) in enumerate(zip(order,axs.flat)):
 name,conf,mz,rt,p=neg[fid]
 ax.plot(p[:,0],p[:,1],'o-',ms=3.5,lw=1.3,color=colors[fid]);ax.set(xlim=(p[0,0]-.02,p[-1,0]+.02),ylim=(0,None))
 ax.axvline(rt,color='#A2A5AB',lw=.7,ls=':',zorder=0)
 ax.xaxis.set_major_locator(MaxNLocator(4));ax.yaxis.set_major_locator(MaxNLocator(4))
 sf=ScalarFormatter(useMathText=True);sf.set_powerlimits((0,0));ax.yaxis.set_major_formatter(sf)
 ax.set_title(f'{chr(65+i)} | {name}\nm/z {mz:.4f}  ·  ID {fid}',loc='left',fontsize=9,weight='bold')
 ax.tick_params(labelsize=8)
fig.suptitle('Detected negative-ion peak segments — four priority annotations\nSample only; candidate identities remain provisional',fontsize=11,weight='bold')
fig.supxlabel('Retention time (min)');fig.supylabel('Exported intensity (a.u.)')
save(fig,D/'NEG4_individual_peak_profiles')

fig,axs=plt.subplots(1,3,figsize=(8.25,3.2),layout='constrained')
for ax,(ids,limits,title) in zip(axs,[([3,14],(.35,.75),'A  Early features'),([53],(2.22,2.62),'B  Feature 53'),([198],(6.98,7.38),'C  Feature 198')]):
 plot_region(ax,ids,limits,True);ax.set_title(title,loc='left',weight='bold')
 if len(ids)>1:ax.legend(['3 · Taurine','14 · Uric acid'],loc='upper right',frameon=False,fontsize=7)
fig.suptitle('Normalized detected feature profiles — negative-ion sample',fontsize=11,weight='bold')
fig.supxlabel('Each feature scaled to its own maximum; not a comparison of abundance.',fontsize=8,color='#555555')
save(fig,D/'NEG4_normalized_peak_profiles')

# Combined overview: two full BPC plots with regions of selected features distinguished.
fig,axs=plt.subplots(2,1,figsize=(8.25,5.2),layout='constrained',sharex=True)
for ax,p,pol,regions,label,clr in [
 (axs[0],pbpc,'Positive ion',[(.345,1.35),(6.2,8.75)],'A  Positive-ion BPC (12 priority features)','#245C83'),
 (axs[1],bpc,'Negative ion',[(.35,.75),(2.22,2.62),(6.98,7.38)],'B  Negative-ion BPC (4 priority features)','#8A5436')]:
 for l,h in regions:ax.axvspan(l,h,color=clr,alpha=.12,zorder=0)
 ax.plot(p[:,0],p[:,1]/1e6,color=clr,lw=1.1)
 ax.set(xlim=(0,15),ylim=(0,p[:,1].max()/1e6*1.12),ylabel='Base peak intensity (×10⁶)')
 ax.set_title(label,loc='left',weight='bold')
 ax.xaxis.set_major_locator(MultipleLocator(2))
axs[1].set_xlabel('Retention time (min)')
fig.suptitle('Dual-polarity LC–MS chromatographic profiles of $\\it{Notobitus\\ affinis}$',fontsize=12,weight='bold')
fig.supxlabel('Shading identifies retention-time regions of priority features; independent intensity scales.',fontsize=8,color='#555555')
save(fig,C/'Dual_polarity_BPC_overview')

with (C/'Priority16_peak_summary.csv').open('w',newline='') as f:
 with (D/'NEG4_peak_summary.csv').open() as g:ns=list(csv.DictReader(g))
 writer=csv.DictWriter(f,fieldnames=['polarity']+list(psummary[0]))
 writer.writeheader();writer.writerows([dict(polarity='POS',**r) for r in psummary]+[dict(polarity='NEG',**r) for r in ns])
audit={'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'n_features':len(neg),'feature_points':sum(len(x[-1]) for x in neg.values()),'bpc_points':len(bpc),'apex_rt_matches':4,'sample_only':True,'blank_included':False,'identity_confirmed':False,'pos_source_hash_verified':True,'combined_features':16,'combined_bpc_points':808,'data_changes':'None; lines connect measured points; normalized figure scales each feature to its own maximum.'}
(D/'audit.json').write_text(json.dumps(audit,indent=2))
print(audit)
