from extract import *
rows=[]
for n in sorted(Path('.').glob('CK_*.npz')):
 z=np.load(n);t=z['time'];idx=z['intensity'][:,1,-2:].argmax(axis=0)
 y=z['intensity'][:,1,-1]
 early=np.where((t>37)&(t<42)&(y>np.roll(y,1))&(y>np.roll(y,-1)))[0]
 k=early[y[early].argmax()]
 ids=[*idx,k];ii=-1
 for _,e in ET.iterparse(base/(n.stem+'.mzML')):
  if not e.tag.endswith('}spectrum'):continue
  if e.find('{*}cvParam[@accession="MS:1000511"]').get('value')=='1':
   ii+=1
   for j,index in enumerate(ids):
    if ii!=index:continue
    x,v=map(np.array,data(e));mass=m[-2] if j==0 else m[-1];s=abs(x/mass-1)<=1e-5
    obs=x[s][v[s].argmax()]
    rows.append([n.stem,['104','258','258_early'][j],t[ii],obs,(obs/mass-1)*1e6,v[s].max(),v[s].sum()/z['intensity'][:,1,-2 if j==0 else -1].max()])
  e.clear()
  if ii>=max(ids):break
pd.DataFrame(rows,columns='sample channel sec observed ppm intensity fraction'.split()).to_csv('mass_check.tsv',sep='\t',index=False)
