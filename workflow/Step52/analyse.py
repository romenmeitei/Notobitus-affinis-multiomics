"""python analyse.py in directory with the four archives named in sources.tsv, or supply the archive directory."""
from pathlib import Path
import zipfile,csv,sys,io,hashlib,math
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
paths=[next(root.glob(k)) for k in ['Notobitus_Final_Publication*zip','Notobitus_Dual*zip','Notobitus_affinis*Submission*zip','POS_A_F0006*zip']]
a,c,m,x=map(zipfile.ZipFile,paths)
def rows(z,n):return list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig'))))
def save(n,h,r):
 with open(n+'.tsv','w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(r)
save('sources','Source SHA256',[[p.name,hashlib.sha256(p.read_bytes()).hexdigest()] for p in paths])
A=rows(a,'historical_inventory/Final_1780_Analytical_Feature_Master.csv')
A={r['Stable_Feature_ID']:r for r in A if r['Polarity']=='Positive'}
assert len(A)==1240
C='POS_A_F0006';G='POS_A_F0041'
X=rows(x,'POS_A_F0006_Choline_Sample_XIC.csv')
S=rows(c,'POS/POS12_feature_segments.csv')
P=rows(m,'Reproducibility/source/MS2_Experimental_Peaks.csv')
D={k:sorted((float(r['retention_time_min']),float(r['exported_intensity'])) for r in S if r['feature_id']==k) for k in set(r['feature_id'] for r in S)}
def integ(x):return sum((v-u)*(b+a)/2 for (u,a),(v,b) in zip(x,x[1:]))
def apex(x):return max(x,key=lambda v:v[1])
F=[(float(r['retention_time_min']),float(r['base_peak_intensity'])) for r in X]
assert len(F)==404
for u,v in D[C]:
 t,i=min(F,key=lambda p:abs(p[0]-u));assert abs(t-u)<1e-7 and abs(i-v)<.01
checks=[]
for k,s in sorted(D.items()):
 t,v=apex(s);i=s.index((t,v));ar=integ(s);b=A[k];drop=100*(1-integ(s[:i]+s[i+1:])/ar)
 checks.append([k,len(s),t,ar,drop,100*(1-integ(s[1:-1])/ar),b['Raw_Sample_XIC_area'],b['Raw_Blank_XIC_area'],b['Raw_XIC_area_ratio'],b['Raw_Blank_Apex_RT'],b['Raw_Sample_Nonzero_scans'],b['Raw_Blank_Nonzero_scans']])
save('stress','Feature Points Apex_min Area Loss_pct_remove_apex Loss_pct_trim_endpoints Archived_sample_area Archived_blank_area Archived_ratio Blank_apex_min Sample_nonzero Blank_nonzero',checks)
s,g=D[C],D[G];t,h=apex(s);u,j=apex(g);sh=sorted(set(dict(s))&set(dict(g)))
o=[(v,dict(s)[v],dict(g)[v],dict(s)[v]/h,dict(g)[v]/j) for v in sh]
save('coelution','RT_min Choline GPC Choline_relative GPC_relative',o)
print('apex offset sec',60*(u-t),'ratios at apices',[b/c for a,b,c,d,e in o if a in [t,u]])
print('outside',max((v,r) for r,v in F if not s[0][0]-1e-6<=r<=s[-1][0]+1e-6))
print('fraction of full trace',integ(s)/integ(F),'rank apex stress',sorted((r[4],r[0]) for r in checks)[::-1])
# Screen only archived experimental product lists. No chemical identity assigned by matching mass.
hits=[]
for p in P:
 k=p['feature_id'];mz=float(p['mz']);rel=float(p['relative_intensity'])
 if k not in A or rel<1:continue
 for l,r in A.items():
  mass=float(r['Aligned_mz']);delta=60*(float(r['Aligned_RT_min'])-float(A[k]['Aligned_RT_min']));ppm=1e6*(mz-mass)/mass
  if abs(delta)<=2.24 and abs(ppm)<=10 and float(A[k]['Aligned_mz'])>mass+1:
   hits.append([k,l,mz,rel,ppm,delta,abs(ppm)<=5])
save('fragment_screen','Precursor_feature Possible_product_feature MS2_mz MS2_pct ppm Delta_seconds Within_5ppm',hits)
print(hits)
