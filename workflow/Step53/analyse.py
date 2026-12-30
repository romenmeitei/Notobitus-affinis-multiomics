"""python analyse.py Step52_raw_kozrdvcs.zip [Notobitus_affinis_Metabolomics_Submission_Package.zip]"""
import sys,io,csv,json,zipfile,hashlib,math,itertools
from pathlib import Path
import numpy as np
from collections import defaultdict,Counter
Z=zipfile.ZipFile(sys.argv[1]);assert Z.testzip() is None
def rows(n):return list(csv.DictReader(io.StringIO(Z.read(n).decode()),delimiter='\t'))
def save(n,h,r):
 with open(n+'.tsv','w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(r)
save('sources','File SHA256',[[Path(i).name,hashlib.sha256(Path(i).read_bytes()).hexdigest()] for i in sys.argv[1:]])
meta=json.loads(Z.read('verified.json'));tol=[5,10,20]
centers={'choline':.49536666,'GPC':.53255,'GPC_Na':.53255,'adenine':.68128335,'F0058':.71846664,'LPC18_1':7.8999166,'LPC16_1':6.744983,'headgroup184':.53255}
tr=defaultdict(list);mass={};allms=[];allp=[];spectra={};prods=[]
for role,base,count in [('sample','Rojen_powder_MS2',404),('blank','Solvent_MS2',412)]:
 assert meta[base+'.mzML'][1]==count
 for r in rows(base+'_MS1.tsv'):
  k=r['Target'];p=int(r['ppm']);mass[k]=float(r['Target_mz']);assert r['Mode']=='centroid'
  tr[role,k,p].append([float(r[f]) if r[f] else 0 for f in ['RT_min','Sum_intensity','Max_intensity','Max_mz','Index']])
 for k,p in itertools.product(centers,tol):
  v=tr[role,k,p]=np.array(tr[role,k,p]);assert len(v)==count and np.all(np.diff(v[:,0])>0) and np.all(v[:,1]>=v[:,2])
  assert np.array_equal(v[:,4],tr[role,'choline',5][:,4])
  if p>5:assert np.all(v[:,1]>=tr[role,k,p//2][:,1])
 peaks=defaultdict(list)
 for r in rows(base+'_peaks.tsv'):peaks[int(r['Index'])].append((float(r['mz']),float(r['Intensity'])))
 events=rows(base+'_events.tsv');assert len(events)==(99 if role=='sample' else 90)
 assert set(peaks)<=set(int(r['Index']) for r in events)
 for e in events:
  idx=int(e['Index']);rt=float(e['RT_min']);ce=float(e['CE']);pre=float(e['Precursor']);k=min(mass,key=lambda k:abs(pre-mass[k]));ppm=1e6*(pre/mass[k]-1)
  spec=peaks[idx];top=max(spec,key=lambda t:t[1],default=(0,0))
  allms.append([role,idx,rt,ce,pre,k,ppm,abs(ppm)<=20,60*(rt-centers[k]),len(spec),*top])
  if abs(ppm)>20:continue
  spectra[idx]=(k,pre,ce,spec)
  for target in [58.065,60.08075,86.0964,104.107104,119.034944,125.000,184.07332]:
   matches=[(m,i) for m,i in spec if abs(m-target)<=.005 and m<pre-1]
   if matches:
    m,i=max(matches,key=lambda t:t[1]);prods.append([role,idx,k,rt,ce,target,m,i,100*i/top[1]])
save('events','Role Index RT CE Precursor Nearest Offset_ppm Within20 Delta_sec Peaks Base_mz Base_intensity',allms)
save('products','Role Index Target RT CE Probe Observed_mz Intensity Base_pct',prods)
print(Counter((r[0],r[5],r[7]) for r in allms))
def area(t,y,l,h):
 x=np.r_[l,t[(t>l)&(t<h)],h];s=np.interp(x,t,y);return np.sum(np.diff(x)*(s[1:]+s[:-1])/2)
for k,p,width,j in itertools.product(centers,tol,[.1,.2,.3],[1,2]):
 l=centers[k]-width;h=centers[k]+width;data=[]
 for role in ['sample','blank']:
  v=tr[role,k,p];t=v[:,0];y=v[:,j];mask=(t>=l)&(t<=h);w=v[mask];ap=w[np.argmax(w[:,j])];err=(ap[3]/mass[k]-1)*1e6 if ap[3] else 'NA'
  data.extend([area(t,y,l,h),len(w),np.count_nonzero(w[:,j]),ap[0] if ap[j] else 'NA',ap[j],err])
 allp.append([k,p,width,['','sum','max'][j],*data,data[0]/data[6] if data[6] else 'NA'])
save('windows','Target ppm Half_min Channel S_area S_scans S_nonzero S_apex_min S_height S_offset_ppm B_area B_scans B_nonzero B_apex_min B_height B_offset_ppm Area_ratio',allp)
for r in allp:
 if r[3]=='sum' and (r[2]==.3 and (r[1]==10 or r[0]=='GPC') or r[0]=='choline'):print(r[0:3],*[round(float(r[j]),5) if r[j]!='NA' else '-' for j in [4,7,9,10,16]])
corr=[]
for a,b in [('choline','GPC'),('GPC','GPC_Na'),('GPC','headgroup184'),('adenine','F0058')]:
 for p in tol:
  for width in [.1,.2,.3]:
   t=tr['sample',a,p][:,0];mask=abs(t-(centers[a]+centers[b])/2)<=width
   x,y=[tr['sample',k,p][mask,1] for k in [a,b]]
   for lag in (-1,0,1):
    v,w=(x[:-1],y[1:]) if lag==1 else (x[1:],y[:-1]) if lag==-1 else (x,y)
    corr.append([a,b,p,width,lag,len(v),np.corrcoef(v,w)[0,1]])
save('correlations','First Second ppm Half_min Lag_second_scans Pairs Pearson_r',corr)
if len(sys.argv)>2:
 z=zipfile.ZipFile(sys.argv[2]);refs=defaultdict(list)
 for r in csv.DictReader(io.StringIO(z.read('Reproducibility/source/MS2_Reference_Peaks.csv').decode())):refs[r['feature_id']].append((float(r['mz']),float(r['relative_intensity'])))
 scores=[]
 for idx,(k,pre,ce,sp) in spectra.items():
  n={'choline':6,'GPC':41,'adenine':55,'LPC18_1':796}.get(k)
  if not n:continue
  ref='POS_A_F%04d'%n
  for da in [.005,.01]:
   for cut in [0,1]:
    x,y=[[(m,i) for m,i in s if i>0 and m<pre-1 and i>=max(i for m,i in s)*cut/100] for s in (sp,refs[ref])]
    links=sorted([(i*j,h,l) for h,(m,i) in enumerate(x) for l,(u,j) in enumerate(y) if abs(m-u)<=da],reverse=True)
    I=set();J=set();dot=0
    for d,h,l in links:
     if h not in I and l not in J:I.add(h);J.add(l);dot+=d
    den=math.sqrt(sum(i*i for m,i in x)*sum(i*i for m,i in y))
    scores.append([idx,k,ce,ref,da,cut,len(x),len(y),len(I),dot/den if den else 'NA'])
 save('library_sensitivity','Index Target CE Archived_reference_for Da Base_cut_pct Query_n Reference_n Matched Cosine',scores)
if len(sys.argv)>2:
 leave=[]
 for idx,ion in [(126,60.08075),(139,104.107104),(179,119.03494),(2107,104.107104)]:
  k,pre,ce,sp=spectra[idx];ref=next(r[3] for r in scores if r[0]==idx)
  for omit in (False,True):
   x,y=[[(m,i) for m,i in s if i>0 and m<pre-1 and (not omit or abs(m-ion)>.01)] for s in (sp,refs[ref])]
   I=set();J=set();dot=0
   for d,h,l in sorted([(i*j,h,l) for h,(m,i) in enumerate(x) for l,(u,j) in enumerate(y) if abs(m-u)<=.005],reverse=True):
    if h not in I and l not in J:I.add(h);J.add(l);dot+=d
   leave.append([idx,k,ion if omit else '-',len(I),dot/math.sqrt(sum(i*i for m,i in x)*sum(i*i for m,i in y))])
 save('leave_one_ion','Index Feature Removed_center Matched Cosine',leave)
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(2,2,figsize=(10,6.7));fig.subplots_adjust(left=.1,right=.964,bottom=.16,top=.89,wspace=.34,hspace=.60)
colors=['#006e69','#ba4f24','#3d5690'];ink='#18324a'
for ax,title in zip(axes.flat,['A    Sample peak profiles','B    Choline-like signal and solvent blank','C    Sample / blank area ratio at m/z 104','D    Product ions from the GPC precursor']):
 ax.set_title(title,loc='left',fontsize=11,weight='bold',color=ink,pad=12)
a,b,c,d=axes.flat
for k,col,label in zip(['choline','GPC','GPC_Na'],colors,['104.1071','258.1104','280.0925']):
 t,s=tr['sample',k,10][:,:2].T;mask=(t>.35)&(t<.81)
 a.plot(t[mask]*60,s[mask]/max(s[mask])*100,'o-',color=col,label=label,ms=4)
a.legend(frameon=False);a.set_ylabel('Within-trace maximum (%)')
for role,col in zip(['sample','blank'],colors):
 t,s=tr[role,'choline',10][:,:2].T;mask=(t>.35)&(t<.81)
 b.plot(t[mask]*60,s[mask],'o-',color=col,label=role.title(),ms=4)
b.set_yscale('symlog',linthresh=1000);b.set_yticks([0,1000,10000,100000,1000000],['0','1k','10k','100k','1M']);b.legend(frameon=False);b.set_ylabel('Intensity (linear below 1,000)')
for ax in (a,b):ax.set_xlabel('Retention time (s)')
for p,col in zip(tol,colors):
 vals=[r[-1] for r in allp if r[:2]==['choline',p] and r[3]=='sum']
 c.plot([6,12,18],vals,'o-',color=col,label=f'±{p} ppm')
c.set_xticks([6,12,18]);c.set_ylim(0,1350);c.legend(frameon=False,loc='lower left',ncol=3,fontsize=8);c.set_xlabel('Window half-width (s)');c.set_ylabel('Area ratio')
for i,(ion,col) in enumerate(zip([104.107104,125.,86.0964],colors)):
 vals=[next(r[-1] for r in prods if r[1]==idx and r[5]==ion) for idx in [139,140,141]]
 d.bar(np.arange(3)+.24*(i-1),vals,width=.23,color=col,label=f'{ion:.3f}')
d.set_ylim(0,127);d.legend(ncol=3,frameon=False,fontsize=8,loc='upper center');d.set_xticks(range(3),['20','30','40']);d.set_xlabel('Recorded collision energy');d.set_ylabel('Base peak (%)')
fig.text(.10,.05,'A–B   Summed centroids at ±10 ppm. Lines connect scans.     C   Matched integration limits.     D   Sample spectra 139–141.',color=ink)
fig.savefig('Step53.png',dpi=400);fig.savefig('Step53.svg');fig.savefig('../p53.png',dpi=88)
