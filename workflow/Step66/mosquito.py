import pandas as pd,hashlib,io,urllib.request,sys
from pathlib import Path
name='m_MTBLS9881_LC-MS_hilic_metabolite_profiling_v2_maf.tsv'
url='https://www.ebi.ac.uk/metabolights/ws/studies/MTBLS9881/download?file='+name
raw=Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urllib.request.urlopen(url,timeout=120).read()
assert hashlib.sha256(raw).hexdigest()=='51060c0ab190ee34231c0c4662575597b2cf3fdcc01b3b95f24f9a364613e79d'
d=pd.read_csv(io.BytesIO(raw),sep='\t')
out=[]
for label in ['Choline','Glycerylphosphorylcholine','Phosphocholine','Phosphocholine, based on RT','CDP-Choline, potentially','Erucamide','Oleamide','Uric acid','Protocatechuic aldehyde']:
 a=d[d.metabolite_identification==label]
 if a.empty:out.append([label,'no exact label']);continue
 for _,r in a.iterrows():
  for t in ['06','24','38']:
   v=r[[f'GFP_Met_{t}h_{j}' for j in [1,2,3]]].astype(float)
   out.append([label,r.reliability,r.database,r.retention_time,t+'h',v.count(),(v>0).sum(),v.median(),r.filter(regex='^Blank_Met_').count()])
pd.DataFrame(out,columns='label deposited_level source RT time_group reported positive median_signal blank_entries'.split()).to_csv('mosquito.tsv',sep='\t',index=False)
