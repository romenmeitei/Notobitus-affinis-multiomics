"""Run with the dual-polarity chromatogram ZIP, submission package ZIP and final publication audit ZIP, in that order."""
import zipfile,csv,io,sys,hashlib
from pathlib import Path
import matplotlib.pyplot as plt
c,m,a=map(zipfile.ZipFile,sys.argv[1:])
def read(z,k):return list(csv.DictReader(io.StringIO(z.read(k).decode('utf-8-sig'))))
p=read(a,'tables/Publication_16_Priority_Annotations.csv')
q=read(a,'tables/Publication_1780_Feature_Evidence.csv')
s=read(c,'POS/POS12_feature_segments.csv')+read(c,'NEG/NEG4_feature_segments.csv')
def save(f,h,d):
 with open(f+'.tsv','w') as o:
  w=csv.writer(o,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(d)
save('sources','File SHA256',[[Path(i).name,hashlib.sha256(Path(i).read_bytes()).hexdigest()] for i in sys.argv[1:]])
segments={};rows=[]
for r in p:
 k=r['Feature_ID'];x=sorted((float(v['retention_time_min']),float(v['exported_intensity'])) for v in s if v['feature_id']==k)
 seg=sum((t-u)*(y+z)/2 for (u,y),(t,z) in zip(x,x[1:]));orig=float(r['Sample_area'])
 apex,peak=max(x,key=lambda z:z[1]);segments[k]=dict((u,y*100/peak) for u,y in x)
 area=[float(v['Sample_area']) for v in q if v['Stable_Feature_ID'].startswith(k[:3])]
 assert abs(100*orig/sum(area)-float(r['Relative_signal_pct']))<1e-9
 rows.append([k,r['Reporting_name'],len(x),sum(z>=peak/2 for t,z in x),apex,orig,seg,100*(seg-orig)/orig,1+sum(v>orig for v in area)])
save('area_check','ID Annotation Points Points_at_least_half_maximum Apex_min Reported_area Integrated_intensity_min Difference_pct Rank_in_mode',rows)
print(max(abs(r[-2]) for r in rows),rows[-1])
ids=['POS_A_F0006','POS_A_F0041'];ms=read(m,'Reproducibility/source/MS2_Experimental_Peaks.csv')
base=max((r for r in ms if r['feature_id']==ids[1]),key=lambda r:float(r['relative_intensity']))
mz=float(next(r['Precursor_mz'] for r in p if r['Feature_ID']==ids[0]))
print('GPC base peak',base['mz'],'choline precursor',mz,'absolute ppm',abs(float(base['mz'])-mz)*1e6/mz)
plt.rcParams['svg.fonttype']='none'
fig,ax=plt.subplots(figsize=(8.2,3.85));fig.subplots_adjust(left=.11,right=.96,top=.77,bottom=.21)
for k,label,color,mk in zip(ids,['Putative choline','Putative glycerophosphocholine'],['#00796f','#994518'],['o','s']):
 x=segments[k];ax.plot(x.keys(),x.values(),marker=mk,color=color,label=label,ms=5,lw=1.6)
 t=max(x,key=x.get);ax.text(t+(-.006 if k==ids[0] else .006),104,f'{t:.4f}',ha='right' if k==ids[0] else 'left',fontsize=9,color=color)
ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.21);ax.set_ylim(-4,118);ax.set_xlabel('Retention time (min)');ax.set_ylabel('Within-feature maximum (%)');ax.legend(frameon=False,loc='upper right',fontsize=9)
fig.text(.04,.91,'Choline and GPC peak one recorded interval apart',size=15,weight='bold',color='#173250')
fig.text(.04,.83,'Positive mode   /   MZmine feature segments   /   Apex separation 2.23 s',size=10,color='#405871')
fig.text(.04,.03,'Each trace is scaled to its own maximum. Lines connect exported points. No blank trace was supplied in this export.',size=8.4)
fig.savefig('Apex_check.png',dpi=340);fig.savefig('Apex_check.svg');fig.savefig('../check51.png',dpi=95)
