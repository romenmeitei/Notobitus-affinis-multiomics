from pathlib import Path
import csv,io,zipfile,json,statistics as st,sys
D=Path(__file__).resolve().parent
a,q,e=map(zipfile.ZipFile,sys.argv[1:])
def rows(z,n):return list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig')),delimiter='\t' if n.endswith('tsv') else ','))
def save(n,r):
 with (D/(n+'.tsv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=r[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(r)
f=rows(a,'historical_inventory/Final_1780_Analytical_Feature_Master.csv')
h=rows(a,'historical_inventory/Within_Polarity_Relationship_Evidence.csv')
save('relationships',[r for r in h if 'POS_A_F1257' in [r['Lower_mz_ID'],r['Higher_mz_ID']]])
r=[]
for v in f:
 k=v['Stable_Feature_ID'];m=float(v['Sample_mz'])
 if k in ['NEG_A_F0317','NEG_A_F0362'] or (k.startswith('POS') and 8.8<float(v['Sample_rt'])<10.2 and any(abs(m-u)<.008 for u in [684.20383,685.20460,686.20268,687.20254,688.20115,689.20016,691.15739])):
  r.append({j:v[j] for j in 'Stable_Feature_ID Sample_mz Sample_rt Sample_area Sample_fwhm Relative_peak_area_percent Sample_ms2_count Raw_Sample_XIC_area Raw_Blank_XIC_area Raw_XIC_area_ratio Raw_Blank_Detection_frequency Persistent_blank_signal Curation_tier'.split()})
save('features',r)
b=[]
for k in ['NEG_A_F0317','NEG_A_F0362','POS_A_F1255','POS_A_F1256','POS_A_F1270']:
 blocks=[]
 for l in q.read(k+'.ms').decode().splitlines():
  if l.startswith('>parentmass'):pm=float(l.split()[1])
  if l.startswith('>collision'):blocks.append((l.split()[1],[]))
  if blocks and l and l[0].isdigit():blocks[-1][1].append(tuple(map(float,l.split()[:2])))
 for j,(ce,hits) in enumerate(blocks,1):
  mz,y=max(hits,key=lambda t:t[1])
  b.append(dict(feature=k,block=j,energy=ce,parent=pm,base_mz=mz,base_intensity=y,delta_mz=pm-mz,base_pct_sum=100*y/sum(i for x,i in hits)))
 if k.startswith('NEG'):
  z=[t for t in b if t['feature']==k];print(k,len(z),[(t,min(v[t] for v in z),st.median(v[t] for v in z),max(v[t] for v in z)) for t in ['base_mz','delta_mz','base_pct_sum']])
save('spectra',b)
v=[]
for name in ['Rojen_powder','Solvent']:
 for t in rows(e,name+'_MS2_events.tsv'):
  u=float(t['selected'] or t['isolation'] or 0)
  if abs(u-686.202679)<.006863:print('direct',name,t['index'])
  if 680<=u<=693 and 480<=float(t['seconds'])<=630:v.append(dict(file=name,**t))
save('positive_events',v)
(D/'expected.json').write_text(json.dumps(json.loads(a.read('stage_audit_snapshots/XIC_Validation_Audit.json'))['raw_files'],indent=2))
