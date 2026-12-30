from pathlib import Path
import csv,io,zipfile,json,sys
D=Path(__file__).resolve().parent
a,z=map(zipfile.ZipFile,sys.argv[1:])
def get(z,n):return list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig')),delimiter='\t' if n.endswith('tsv') else ','))
def save(n,r):
 with (D/(n+'.tsv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=r[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(r)
ref=json.loads(a.read('stage_audit_snapshots/XIC_Validation_Audit.json'))['raw_files']
(D/'expected.json').write_text(json.dumps({k:v for k,v in ref.items() if k.startswith('POS')},indent=2))
x={i['Stable_Feature_ID']:i for i in get(a,'historical_inventory/Final_1780_Analytical_Feature_Master.csv')}
events={n:get(z,n+'_MS2_events.tsv') for n in ['Rojen_powder','Solvent']}
r=[];hits=[]
with (D/'lipid_review.tsv').open() as f:
 for i in csv.DictReader(f,delimiter='\t'):
  if i['ClassyFire_subclass']!='Fatty amides':continue
  k=i['Feature'];j=x[k];u=float(j['Sample_mz']);t=float(j['Raw_Sample_Apex_RT'])*60
  v={c:j[c] for c in 'Stable_Feature_ID Sample_mz Sample_rt Sample_area Relative_peak_area_percent Raw_Sample_Apex_RT Raw_Blank_Apex_RT Raw_Sample_XIC_area Raw_Blank_XIC_area Raw_XIC_area_ratio Raw_Blank_MS1_scans Raw_Blank_Nonzero_scans Persistent_blank_signal Raw_background_category'.split()}
  v['flag14']=i['flag14'];v['spectral_review']=i['spectral_review']
  v['offset_s']=float(j['Raw_Blank_Apex_RT'])*60-t if j['Raw_Blank_Apex_RT'] else ''
  for role,ev in events.items():
   h=[e for e in ev if abs(float(e['selected'] or e['isolation'] or 0)-u)<=u*1e-5]
   v[role+'_all']=len(h);v[role+'_local']=sum(abs(float(e['seconds'])-t)<=18 for e in h)
   for e in h:hits.append(dict(feature=k,role=role,delta_s=float(e['seconds'])-t,index=e['index'],seconds=e['seconds'],selected=e['selected'],energy=e['energy']))
  r.append(v)
assert len(r)==28
save('targets',r);save('precursor_hits',hits)
for key in ['Raw_Blank_Nonzero_scans','Solvent_all','Solvent_local','Rojen_powder_local']:
 print(key,sum(int(i[key])>0 for i in r))
for i in r[:9]:print(i['Stable_Feature_ID'],i['offset_s'],i['Rojen_powder_local'],i['Solvent_local'],i['Solvent_all'])
for k in ['Persistent_blank_signal','flag14']:
 print(k,sum(float(i['Relative_peak_area_percent']) for i in r if i[k] in ('YES','True')))
