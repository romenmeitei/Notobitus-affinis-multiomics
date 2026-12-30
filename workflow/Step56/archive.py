import zipfile,csv,io,sys
from pathlib import Path
out=Path(__file__).resolve().parent
a,q=map(zipfile.ZipFile,sys.argv[1:3])
rows=list(csv.DictReader(io.TextIOWrapper(a.open('historical_inventory/Final_1780_Analytical_Feature_Master.csv'),encoding='utf-8-sig')))
M=104.10710397550646
Q={}
for n in q.namelist():
 if not Path(n).name.startswith('POS_') or not n.endswith('.ms'):continue
 blocks=[]
 for l in q.read(n).decode('utf-8-sig').splitlines():
  if l.startswith('>parentmass'):pm=float(l.split()[1])
  if l.startswith('>collision'):blocks.append((l.split()[1],[]))
  if blocks and l and l[0].isdigit():blocks[-1][1].append(tuple(map(float,l.split()[:2])))
 Q[Path(n).stem]=(pm,blocks)
assert len(Q)==138 and sum(len(b) for p,b in Q.values())==738
F=[];H=[]
for r in rows:
 if r['Polarity']!='Positive':continue
 k=r['Stable_Feature_ID'];m=float(r['Sample_mz']);rt=float(r['Sample_rt'])*60
 pm,blocks=Q.get(k,(m,[]))
 if blocks:assert abs(pm-m)<.00001
 if m<=M+1:continue
 hits=[]
 for j,(ce,b) in enumerate(blocks,1):
  peak=max([i for x,i in b] or [0])
  for x,i in b:
   ppm=1e6*(x/M-1)
   if abs(ppm)<=20 and i>0:
    v=[k,m,rt,rt-29.722,j,ce,x,ppm,100*i/peak];H.append(v)
    if abs(ppm)<=10 and v[-1]>=1:hits.append(j)
 F.append([k,m,rt,rt-29.722,r['Raw_background_category'],len(blocks),len(set(hits))])
assert len(set(x[0] for x in F if x[5]))==sum(p>M+1 for p,b in Q.values())
for name,h,v in [('features','id mz seconds offset_s background blocks passing_blocks',F),('products','id mz seconds offset_s block energy product ppm pct_base',H)]:
 with (out/(name+'.tsv')).open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(sorted(v,key=lambda r:abs(r[3])))
for t in [2.24,9,9999]:
 f=[x for x in F if abs(x[3])<=t];print(t,len(f),sum(bool(x[5]) for x in f),sum(x[5] for x in f),[(x[0],x[-1]) for x in f if x[-1]])
