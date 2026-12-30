"""Run python3 recalculate.py Notobitus_Final_Publication_Dataset_Audit_v1.zip Background_Sensitivity_v1.zip"""
import csv,io,zipfile,sys,json,hashlib
from decimal import Decimal as D
from pathlib import Path
z,b=map(zipfile.ZipFile,sys.argv[1:3])
def read(k):return list(csv.DictReader(io.StringIO(z.read('tables/'+k+'.csv').decode('utf-8-sig'))))
a=read('Publication_1780_Feature_Evidence')
p=read('Publication_16_Priority_Annotations')
ms={x['Stable_Feature_ID']:x for x in read('Figure08_Independent_Spectral_Verification')}
exc=set(json.loads(b.read('Background_Sensitivity_v1/Audit.json'))['excluded_ids'])
f={x['Stable_Feature_ID']:x for x in a}
assert len(f)==len(a)==1780 and len(p)==16 and len(exc)==14 and exc<=set(f)
def area(i):return D(f[i]['Sample_area'])
def save(k,h,rows):
 with open(k+'.tsv','w') as o:
  w=csv.writer(o,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(rows)
def total(ids):return sum(map(area,ids))
ch=['POS_A_F'+n for n in ('0006','0041','0796','0651')]
rel=ch+['POS_A_F0629','NEG_A_F0198']
assert not set(rel)&exc
rows=[];summary=[]
for pol,n in [('POS',1240),('NEG',540)]:
 ids={k for k in f if k.startswith(pol+'_')};assert len(ids)==n
 den=total(ids)
 for i in ids:assert abs(100*area(i)/den-D(f[i]['Relative_peak_area_percent']))<D('1e-9')
 sub=[r for r in p if r['Polarity']==pol]
 for r in sub:
  i=r['Feature_ID'];q=f[i];v=100*area(i)/total(ids)
  assert abs(v-D(r['Relative_signal_pct']))<D('1e-10') and r['Confirmed']=='False' and r['Reporting_name']==q['Priority_publication_reporting_name']
  s=ms.get(i,{})
  rows.append([i,r['Reporting_name'],r['Confidence'],r['Group_ID'],r['Precursor_mz'],r['RT_min'],area(i),round(v,7),1+sum(area(j)>area(i) for j in ids),1+sum(area(j['Feature_ID'])>area(i) for j in sub),q['Raw_background_category'],r['Raw_XIC_ratio'] or 'NA',q['Persistent_blank_signal'],r['QC_flags'],s.get('Independent_cosine','NA'),s.get('Matched_fragments','NA'),s.get('Reference_accession','NA'),q['Review_flags'],r['Annotation_note'], 'substrate' if i==ch[0] else 'related' if i in rel else 'other'])
 for label,I in [('retained',ids)]+([('remove_14_flagged',ids-exc)] if pol=='POS' else []):
  for t,L in [('choline',ch[:1]),('choline_related_four',ch),('independently_rescored_three',ch[:3]),('tentative_LPE16_1',rel[4:5])] if pol=='POS' else [('tentative_LPE18_1',rel[5:])]:
   assert set(L)<=I
   summary.append([pol,label,len(I),total(I),t,','.join(L),total(L),round(100*total(L)/total(I),7)])
save('signals','Feature Name Confidence Group mz RT_min Area Signal_pct Rank_retained Rank_priority Background XIC_ratio Persistent_blank QC Panel_cosine Matched_fragments Panel_accession Review_flags Note Relationship',rows)
save('sensitivity','Mode Set N Area_denominator Summary Included_features Area Percent',summary)
save('sources','Archive SHA256',[[Path(i).name,hashlib.sha256(Path(i).read_bytes()).hexdigest()] for i in sys.argv[1:3]])
