from pathlib import Path
import csv,itertools,collections
D=Path(__file__).resolve().parent
with (D/'inventory.tsv').open(encoding='utf8') as f:x=[r for r in csv.DictReader(f,delimiter='\t') if r['Polarity']=='POS']
assert len(x)==1240
L='Lipids and lipid-like molecules';A='Organic acids and derivatives'
chosen={'POS_A_F'+i for i in ('1348','1357','0933','1329','1397')}
out=[];impact=[];minimal=[]
for label in ('Original','Reviewed'):
 y=[r for r in x if label=='Original' or r['All_Reviewed']=='retained']
 counts=collections.Counter()
 for r in y:counts[r['ClassyFire_superclass']]+=float(r['Sample_area'])
 del counts['']
 assert [k for k,v in counts.most_common(2)]==[L,A]
 gap=counts[L]-counts[A]
 am={r['Feature']:float(r['Sample_area']) for r in y if r['ClassyFire_superclass']==L and r['ClassyFire_subclass']=='Fatty amides'}
 risk={r['Feature'] for r in y if r['Persistent_blank_signal']=='YES' or r['flag14']=='True'}
 print(label,len(am),gap,sum(am[i] for i in chosen&am.keys()))
 for category,pool in [('All',set(am)),('Persistent_or_flagged',set(am)&risk)]:
  for k in range(1,6):
   n=w=0;freq=collections.Counter();best=0;high=0
   for subset in itertools.combinations(sorted(pool),k):
    n+=1;area=sum(am[i] for i in subset)
    if area>=sum(am[i] for i in sorted(chosen))-1e-5 if len(chosen&set(am))==5 else False:high+=1
    if area>gap:
     w+=1;freq.update(subset)
     if all(area-am[i]<=gap for i in subset):minimal.append([label,category,k,','.join(subset),area])
    best=max(area,best)
   out.append([label,category,len(pool),k,n,w,100*w/n,gap,best,high if label=='Original' and k==5 else ''])
   if k==5:impact.extend([[label,category,i,freq[i],w] for i in sorted(pool)])
for name,cols,data in [('subsets','inventory pool pool_n removed combinations reversals pct gap_area max_removed_area at_least_selected_area',out),('influence','inventory pool id included_in_reversals total_reversals',impact),('minimal','inventory pool n ids removed_area',minimal)]:
 with (D/(name+'.tsv')).open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(data)
