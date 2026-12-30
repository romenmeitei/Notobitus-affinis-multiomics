from pathlib import Path
exec(Path('Step54/audit.py').read_text().split('best={};counts=')[0])
rows=[]
for path in m.namelist():
 if not path.endswith('POS_diagnostic.msp'): continue
 for r,s in msp(path):
  pm=float(r['precursormz'])
  for k in ['POS_A_F0006','POS_A_F0041','POS_A_F0796']:
   pre,blocks=Q[k]
   if abs(pm-pre)>max(.002,(pm+pre)*5e-6):continue
   y=clean(s,pm)
   if len(y)<6:continue
   for i in ([1] if k.endswith('0796') else [0]):
    ce,x=blocks[i];c,n,h=score(x,y)
    if n<6 or c<.7:continue
    loss=[];u=x;v=y
    for j in range(2):
     ion=h[0][1];u,v=[[(mz,z) for mz,z in q if abs(mz-ion)>.01] for q in [u,v]]
     d,b,h=score(u,v);loss.extend([ion,d,b,d>=.7 and b>=6])
    rows.append([k,r['db#'],ce,c,n,*loss,100*sum(j for m0,j in u)/sum(j for m0,j in x),100*sum(j for m0,j in v)/sum(j for m0,j in y)])
save('same_scan','Feature Accession CE Initial N Drop1 Score1 N1 Pass1 Drop2 Score2 N2 Pass2 Query_pct_left Ref_pct_left',rows)
for k in sorted(set(v[0] for v in rows)):
 t=[v for v in rows if v[0]==k];print(k,len(t),sum(v[8] for v in t),sum(v[12] for v in t))
