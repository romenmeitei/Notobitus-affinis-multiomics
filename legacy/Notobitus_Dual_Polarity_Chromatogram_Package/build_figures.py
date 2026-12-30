from pathlib import Path
import csv, hashlib, json, re, shutil
import numpy as np
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, ScalarFormatter

D=Path(__file__).resolve().parent
source=D/'All.xlsx'
targets=[
(6,'Choline','Putative',104.1071,.49536666),
(19,'Proline','Putative; stereochemistry unresolved',116.0708,.53255),
(41,'Glycerophosphocholine','Putative',258.1104,.53255),
(55,'Adenine','Putative',136.0620,.68128335),
(56,'Uric acid','Putative',169.0359,.68128335),
(59,'Adenine-containing\nnucleoside isomer','Isomer ambiguity',268.1045,.71846664),
(69,'Leucine/isoleucine-like','Isomer or ion ambiguity',132.1021,.7928333),
(86,'Phenylalanine-like','Tentative',166.0864,1.1274667),
(629,'LPE 16:1','Tentative lipid species',452.2774,6.373017),
(651,'LPC 16:1','Putative lipid species',494.3245,6.744983),
(796,'LPC 18:1','Putative lipid species',522.3555,7.8999166),
(947,'MAG 16:0','Tentative lipid species',331.2845,8.4953)]
w=openpyxl.load_workbook(source, read_only=True,data_only=True)
rows=list(w['xydata'].values)
assert len(rows[0])==40 and rows[0][36]=='Rojen_powder_MS2.mzML'
segments=[]
for j,(fid,name,conf,mz,rt) in enumerate(targets):
    k=j*3
    assert f'm/z {mz:.4f}' in rows[0][k]
    pts=np.asarray([(r[k],r[k+1]) for r in rows[2:] if isinstance(r[k],(int,float)) and isinstance(r[k+1],(int,float))],float)
    assert np.all(np.diff(pts[:,0])>0)
    assert abs(pts[pts[:,1].argmax(),0]-rt)<1e-6
    segments.append(pts)
bpc=np.array([(r[36],r[37],r[38]) for r in rows[2:] if all(isinstance(r[i],(int,float)) for i in (36,37,38))])
assert len(bpc)==404 and np.all(np.diff(bpc[:,0])>0)
with (D/'POS12_feature_segments.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['feature_id','candidate_annotation','confidence','target_mz','retention_time_min','exported_intensity'])
    for (fid,name,conf,mz,rt),pts in zip(targets,segments):
        for t,y in pts:writer.writerow([f'POS_A_F{fid:04d}',name.replace('\n',' '),conf,mz,t,y])
with (D/'POS_sample_BPC.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['retention_time_min','base_peak_intensity','base_peak_mz']);writer.writerows(bpc)
with (D/'POS12_peak_summary.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['feature_id','candidate_annotation','confidence','target_mz','apex_rt_min','apex_intensity','points','start_rt_min','end_rt_min'])
    for (fid,name,conf,mz,rt),pts in zip(targets,segments):
        a=pts[pts[:,1].argmax()];writer.writerow([f'POS_A_F{fid:04d}',name.replace('\n',' '),conf,mz,*a,len(pts),pts[0,0],pts[-1,0]])

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelpad':4})
colors=['#0072B2','#D55E00','#009E73','#CC79A7','#7857A4','#B37400','#376D81','#6B7A22','#0072B2','#D55E00','#009E73','#7857A4']
def save(fig,stem):
    for ext in ['png','pdf','svg','tiff']:
        kw={'dpi':600,'facecolor':'white'}
        if ext=='tiff':kw['pil_kwargs']={'compression':'tiff_lzw'}
        fig.savefig(D/f'{stem}.{ext}',**kw)
    plt.close(fig)
def label(i):return f'{targets[i][0]} · {targets[i][1].replace(chr(10)," ")}'
fig=plt.figure(figsize=(8.25,6.35),layout='constrained')
gs=fig.add_gridspec(2,2,height_ratios=(1.05,1))
ax=fig.add_subplot(gs[0,:])
ax.plot(bpc[:,0],bpc[:,1]/1e6,color='#555A62',lw=1.1)
ax.axvspan(.35,1.35,color='#DCEBFA',alpha=.7,zorder=0);ax.axvspan(6.2,8.75,color='#FCE8D8',alpha=.7,zorder=0)
ax.set(xlim=(0,15),ylim=(0,3.2),ylabel='Base peak intensity (×10⁶)',xlabel='Retention time (min)')
ax.set_title('A  Positive-ion sample base peak chromatogram',loc='left',weight='bold')
ax.text(.02,.94,'Early target region',transform=ax.transAxes,fontsize=8,color='#315C90',va='top')
ax.text(.44,.94,'Later target region',transform=ax.transAxes,fontsize=8,color='#A35C2D',va='top')
for ids,pos,lims,title in [(range(8),gs[1,0],(.35,1.35),'B  Early detected feature segments'),(range(8,12),gs[1,1],(6.2,8.75),'C  Later detected feature segments')]:
    ax=fig.add_subplot(pos)
    for i in ids:
        pts=segments[i]
        ax.plot(pts[:,0],pts[:,1]/1e6,'o-',ms=2,lw=1.25,color=colors[i],label=str(targets[i][0]))
    ax.set_xlim(lims);ax.set_ylim(bottom=0);ax.set_xlabel('Retention time (min)');ax.set_ylabel('Exported intensity (×10⁶)')
    ax.set_title(title,loc='left',weight='bold',fontsize=9)
    ax.legend(title='Row ID',loc=('upper right' if len(ids)==8 else 'upper left'),ncol=2,fontsize=7,title_fontsize=7,frameon=False,handlelength=1.4,columnspacing=.8)
fig.suptitle('Positive-ion chromatographic profile of Notobitus affinis',fontsize=12,weight='bold')
fig.supxlabel('Sample only; feature segments plotted on their own retention-time ranges.',fontsize=8,color='#555555')
save(fig,'POS12_BPC_and_feature_segments')

fig,axs=plt.subplots(4,3,figsize=(8.25,10.0),layout='constrained')
for i,ax in enumerate(axs.flat):
    fid,name,conf,mz,rt=targets[i];pts=segments[i]
    ax.plot(pts[:,0],pts[:,1],'-o',ms=3.0,lw=1.2,color=colors[i])
    ax.set_ylim(bottom=0);ax.set_xlim(pts[0,0]-.02,pts[-1,0]+.02)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=3))
    sf=ScalarFormatter(useMathText=True);sf.set_powerlimits((0,0));ax.yaxis.set_major_formatter(sf)
    ax.set_title(f'{chr(65+i)} | {name}\nm/z {mz:.4f}  ·  ID {fid}',loc='left',fontsize=8.5,weight='bold',pad=5)
    ax.axvline(rt,color='#A2A5AB',lw=.7,ls=':',zorder=0)
    ax.tick_params(labelsize=7)
fig.supxlabel('Retention time (min)');fig.supylabel('Exported intensity (a.u.)')
fig.suptitle('Detected chromatographic peak segments — 12 priority annotations\nSample only; candidate identities remain provisional',fontsize=12,weight='bold')
save(fig,'POS12_individual_peak_profiles')

fig,axs=plt.subplots(2,1,figsize=(8.25,6.6),layout='constrained')
for ax,ids,lims,title in [(axs[0],range(8),(.35,1.35),'A  Early eluting features'),(axs[1],range(8,12),(6.2,8.75),'B  Later eluting features')]:
    for i in ids:
        p=segments[i];ax.plot(p[:,0],p[:,1]/p[:,1].max()*100,'o-',color=colors[i],ms=2.8,lw=1.3,label=label(i))
    ax.set(xlim=lims,ylim=(0,108),xlabel='Retention time (min)',ylabel='Relative peak intensity (%)')
    ax.set_title(title,loc='left',weight='bold')
    ax.legend(loc='upper left',bbox_to_anchor=(1.01,1),frameon=False,fontsize=7,handlelength=1.5)
fig.suptitle('Normalized detected feature profiles — positive-ion sample',fontsize=12,weight='bold')
fig.supxlabel('Each feature scaled to its own maximum; not a comparison of abundance.',fontsize=8,color='#555555')
save(fig,'POS12_normalized_peak_profiles')

audit={'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'n_features':len(segments),'feature_points':sum(map(len,segments)),'bpc_points':len(bpc),'apex_rt_matches':12,'sample_only':True,'blank_included':False,'identity_confirmed':False,'data_changes':'None; lines connect exported points; normalized figure scales each segment to own maximum.'}
(D/'audit.json').write_text(json.dumps(audit,indent=2))
print(audit)
