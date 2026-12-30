from pathlib import Path
exec(Path('Step54/audit.py').read_text().split('best={};counts=')[0])
def table(n):return list(csv.DictReader(open('Step54/'+n+'.tsv'),delimiter='\t'))
assert set(Path(i).stem for i in ext.namelist() if i.endswith('.ms'))==set(checks) and len(ext.namelist())==223 and not ext.testzip()
A=read(a,'Publication_1780')
info={i['Stable_Feature_ID']:i for i in A}
top=collections.defaultdict(list)
for r in table('competition'):
 if r['Min_pairs']=='6' and float(r['Best_cosine'])>=.70:top[r['Feature']].append(r)
lookup=collections.defaultdict(list)
for k,v in top.items():lookup[v[0]['Accession']].append(k)
def W(x,w):return x if w=='standard' else [(u,u*u*math.sqrt(i)) for u,i in x]
drop={}
for path in m.namelist():
 if not path.endswith('.msp'):continue
 for r,s in msp(path):
  for k in lookup.get(r['db#'],[]):
   t=top[k][0];wt=t['Weight'];x=W(Q[k][1][int(t['Block'])-1][1],wt);y=W(clean(s,float(r['precursormz'])),wt)
   c,n,h=score(x,y)
   if abs(c-float(t['Best_cosine']))>1e-7:continue
   ion=h[0][1];w,b,_=score(*[[(u,i) for u,i in q if abs(u-ion)>.01] for q in (x,y)])
   drop[k]=[ion,h[0][0]/sum(v[0] for v in h),w,b,w>=.7 and b>=6]
assert len(drop)==48
rows=[];priority={r['Feature_ID']:r for r in pr}
for k in sorted(Q):
 v=top.get(k,[]);t=v[0] if v else {};u=[i for i in v if i['Key']!='UNKEYED'];g=info[k]
 rows.append([k,priority.get(k,{}).get('Reporting_name',''),g['Curation_tier'],g['Raw_background_category'],g['Review_flags'],len(u),t.get('Key',''),t.get('Best_cosine',''),t.get('Accession',''),t.get('Weight',''),*drop.get(k,['']*5),u[0]['Key'] if u else '',u[1]['Key'] if len(u)>1 else '',float(u[0]['Best_cosine'])-float(u[1]['Best_cosine']) if len(u)>1 else '',g['Recomputed_structure_rank1_connectivity']])
save('all_features','Feature Reported_name Tier Background Flags Passing_keys Winner_key Cosine Accession Weight Ion Dot_share Remaining_cosine Remaining_pairs Still_pass Best_key Second_key Margin SIRIUS_top_key',rows)
for pol in ['POS','NEG']:
 w=[r for r in rows if r[0].startswith(pol) and r[6]]
 print(pol,len(w),collections.Counter('one' if r[5]==1 else 'multiple' if r[5]>1 else 'none' for r in w),sum(r[14] for r in w),sum(r[6]=='UNKEYED' for r in w))
for r in rows:
 if r[1]:print(r[0],r[5],r[6],r[11:15])
