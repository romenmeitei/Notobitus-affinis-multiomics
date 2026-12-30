import glob,zipfile,io
a=zipfile.ZipFile(glob.glob('Not*Final*zip')[0])
def sub(z,n):return zipfile.ZipFile(io.BytesIO(z.read(next(i for i in z.namelist() if n in i and i.endswith('zip')))))
z=sub(a,'Independent_Evidence')
import csv,collections
def read(z,n):return list(csv.DictReader(io.StringIO(z.read(next(i for i in z.namelist() if n in i)).decode('utf-8-sig'))))
p=read(z,'POS_322');ng=read(z,'NEG_Full_Connectivity');pr=read(a,'Publication_16')
import hashlib,sys,math,itertools,random,re
from pathlib import Path
m=zipfile.ZipFile('MS2_Mirror_Plot_Review_v1.zip')
def save(name,header,data):
 with open('Step54/'+name+'.tsv','w',newline='',encoding='utf-8') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header.split());w.writerows(data)
sha=lambda d:hashlib.sha256(d).hexdigest().upper()
checks={r['Feature_ID']:r['SIRIUS_input_SHA256'] for r in read(z,'Spectral_Search_Input')}
for r in read(m,'Review_SHA'):
 assert sha(m.read(r['Relative_Path']))==r['SHA256'].upper()
queries={Path(i).stem:m.read(i) for i in m.namelist() if i.endswith('.ms')}
print([(k,sha(d)==checks[k]) for k,d in queries.items()])
assert all(sha(d)==checks[k] for k,d in queries.items())
if len(sys.argv)>1:
 ext=zipfile.ZipFile(sys.argv[1])
 for i in ext.namelist():
  if i.endswith('.ms'):
   k=Path(i).stem;d=ext.read(i);assert sha(d)==checks[k];queries[k]=d
def clean(peaks,pm):
 d=collections.defaultdict(float)
 for u,v in peaks:
  if v>0 and u>0 and abs(u-pm)>max(.002,(u+pm)*5e-6):d[u]+=v
 return sorted(d.items())
def parse(d):
 blocks=[];pm=None
 for l in d.decode('utf-8-sig').splitlines():
  if l.startswith('>parentmass'):pm=float(l.split()[1])
  elif l.startswith('>collision'):blocks.append((l.split()[1],[]))
  elif blocks and l and l[0].isdigit():blocks[-1][1].append(tuple(map(float,l.split()[:2])))
 return pm,[(ce,clean(s,pm)) for ce,s in blocks]
Q={k:parse(d) for k,d in queries.items()}
def score(x,y,tol=.002,power=1):
 i=0;hits=[]
 for j,(u,a1) in enumerate(x):
  while i<len(y) and y[i][0]<u-max(tol,u*1.001e-5):i+=1
  for h in range(i,len(y)):
   v,b1=y[h];w=max(tol,(u+v)*5e-6)
   if v>u+w:break
   if abs(v-u)<=w:hits.append(((a1*b1)**power,j,h))
 left=set();right=set();best=[]
 for d,j,h in sorted(hits,reverse=True):
  if j not in left and h not in right:left.add(j);right.add(h);best.append((d,x[j][0],y[h][0]))
 den=math.sqrt(sum(i**(2*power) for _,i in x)*sum(i**(2*power) for _,i in y))
 return sum(t[0] for t in best)/den if den else 0,len(best),best
def msp(path):
 it=iter(m.read(path).decode('utf-8-sig').splitlines());rec={}
 for l in it:
  if not l.strip():continue
  k,v=l.split(':',1);rec[k.lower()]=v.strip()
  if k.lower()=='num peaks':
   s=[tuple(map(float,next(it).split()[:2])) for _ in range(int(v))]
   yield rec,s;rec={}
best={};counts=collections.Counter();candidates=collections.Counter()
for path in m.namelist():
 if not path.endswith('.msp'):continue
 pol=path[:3]
 for r,s in msp(path):
  counts[pol]+=1;pm=float(r['precursormz'])
  for k,(qm,blocks) in Q.items():
   if k[:3]!=pol or abs(pm-qm)>max(.002,(pm+qm)*5e-6):continue
   candidates[k]+=1;y=clean(s,pm);key=r.get('inchikey','')[:14];key=key if re.fullmatch('[A-Z]{14}',key) else 'UNKEYED'
   for idx,(ce,x) in enumerate(blocks,1):
    if len(x)<3 or len(y)<3:continue
    for tol in (.002,.005):
     for wt in ['standard','massbank']:
      if wt=='standard':cos,n,_=score(x,y,tol)
      else:cos,n,_=score([(u,u*u*math.sqrt(i)) for u,i in x],[(u,u*u*math.sqrt(i)) for u,i in y],tol)
      if n<3:continue
      for min_n in ([3,6] if tol==.002 else [3]):
       if n<min_n:continue
       id1=(k,min_n,key)
       val=(cos,n,r['name'],r['db#'],idx,ce,tol,wt)
       if id1 not in best or val>best[id1]:best[id1]=val
print(counts,candidates)
out=[]
for k in sorted(Q):
 for limit in (3,6):
  for rank,(v,key) in enumerate(sorted([(v,b) for (f,l,b),v in best.items() if f==k and l==limit],reverse=True),1):
   out.append([k,limit,rank,key,*v,candidates[k]])
   if rank<=2 and limit==6:print(k,rank,key,round(v[0],4),v[1],v[2][:26])
save('competition','Feature Min_pairs Rank Key Best_cosine Matches Name Accession Block CE Da Weight Precursor_eligible',out)
save('coverage','Feature Library_records Precursor_eligible Blocks',[[k,counts[k[:3]],candidates[k],len(Q[k][1])] for k in Q])
fig=sub(a,'MS2_Figure8')
def peaks(n,k):return [(float(r['mz']),float(r['relative_intensity'])) for r in read(fig,n) if r['feature_id']==k]
rng=random.Random(541);res=[];frag=[]
for f in read(fig,'Evidence_Summary'):
 k=f['feature_id'];x=peaks('Experimental_Peaks',k);y=peaks('Reference_Peaks',k)
 def weight(s):return [(u,u*u*math.sqrt(i)) for u,i in s] if f['weighting']!='standard' else s
 da=float(f['fragment_tolerance_Da'])
 def sc(x,y):return score(weight(x),weight(y),da)
 c,n,hits=sc(x,y)
 assert abs(c-float(f['cosine_score']))<1e-6 and n==int(f['matched_peaks']),(k,c,n)
 for val,u,v in hits:
  w,b,_=sc([(i,j) for i,j in x if abs(i-u)>.01],[(i,j) for i,j in y if abs(i-u)>.01])
  frag.append([k,u,v,val/sum(t[0] for t in hits),w,b])
 def shuffled():
  ints=[i for u,i in y];rng.shuffle(ints)
  return sc(x,[(t[0],i) for t,i in zip(y,ints)])[0]
 sims=sorted(shuffled() for _ in range(1000))
 res.append([k,f['annotation'],f['primary_pass'],f['weighting'],da,n,c,hits[0][1],frag[-n][3],frag[-n][4],frag[-n][5],sims[949],sum(i>=c-1e-12 for i in sims)])
save('fragment_dependence','Feature Name Primary Weight Da Matches Cosine Leading_query_mz Dot_share Cosine_removed Pairs_left Shuffled_P95 Shuffles_ge_observed',res)
save('ion_removals','Feature Query_mz Reference_mz Dot_share Cosine_removed Pairs_left',frag)
summary=[]
for r in pr:
 k=r['Feature_ID']
 for scn in (['S1','S2','S3'] if k.startswith('POS') else ['NEG']):
  v=[(float(i.get('Best_primary_cosine',i['Best_cosine'])),i['Connectivity_key'],i.get('Candidate_name',i.get('Best_match_name')),i['Recomputed_structure_ranks']) for i in p+ng if i['Feature_ID']==k and i.get('Scenario','NEG')==scn and i['Connectivity_key'] and int(i['Primary_match_records'])]
  v.sort(reverse=True);summary.append([k,r['Reporting_name'],r['Confidence'],scn,len(v),*(v[0] if v else ['']*4),*(v[1] if len(v)>1 else ['']*4),v[0][0]-v[1][0] if len(v)>1 else 'NA'])
save('priority_review','ID Reporting_name Confidence Scenario Key_count Top_cosine Key Name SIRIUS_ranks Second_cosine Second_key Second_name Second_ranks Margin',summary)
