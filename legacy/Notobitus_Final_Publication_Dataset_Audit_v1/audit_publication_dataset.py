#!/usr/bin/env python3
"""Final archive-based publication data reconciliation for Notobitus affinis.
Uses Python standard library only; does not change the historical feature or group tables."""
import argparse,csv,hashlib,io,json,math,zipfile
from pathlib import Path
from decimal import Decimal as D,getcontext
from collections import Counter,defaultdict
getcontext().prec=50
PIN={
'SIRIUS_Combined_Full_Library_Master_Audit_v1.zip':'a241310012d979394fe2adcebdfb58cd73676a9edfea07bfa7e07492d532f25b',
'Independent_Evidence_Integration_Final_v2.zip':'8cea05124324d1ce67e32f4d86c49b701916402f05d35894222e12f53e05cbc1',
'Independent_Relative_Quantification_Audit_v1.zip':'8dd6c9b8a33af167d333ddc3725fbf63103265f4c91cdab339407d81d408e5d0',
'Independent_Chemical_Class_Profiling_Audit_v1.zip':'b7741bf595307939a1da3a41750f73b6e11eb4a539c148bdd45cebd4190f65f9',
'Chemical_Characterization_Review_v1.zip':'155abd51964cab091eb0b80064bbc9375d7949983b2c45a5fa1ae7ba77d1e72a',
'Final_Provisional_Inventory_v1.zip':'247b400be2eced42a95f93cdb960b656026f5bf11c325a41708c8ed0fd803fc6',
'Comprehensive_Reproducibility_Audit_v1.zip':'1f4960fa70021e18184171d8ea3a37ee22d3b2dcf1fc6640c545bbf58bc62bdd',
'SIRIUS_Full_Library_Input_Final_Acceptance_v1.zip':'bbdb99d3a859e3a2342c44517242a42802d732492c7deef5aa061023219780fe',
'Chromatographic_Validation_Review_v1.zip':'b55b02689442a8cb50adc845d09085e575e432e8ef9b422c261a92b2d5ac44e0',
'Cross_Polarity_XIC_Final_Review_v2.zip':'02b2596dd6aaee91e3f576c884cd82e47b161e1d5d580f25cc6a7d01c959f375',
'MS2_Mirror_Plot_Review_v1.zip':'0c33d1ab5d24fa138c43492b40270d4b8e1ca824567f97e9105a5956e7e1a778',
'Within_Polarity_Redundancy_Review_v1.zip':'edc34a45ea9f848df232213924d1efe0359b34745a53d8d8693a849808052065',
'Background_Sensitivity_v1.zip':'0acbae8ef658c5be7e6e4dd2892c6b6b5ebcbfe5ea7e845a79910bd172ac7dab',
'Notobitus_Publication_Figures.zip':'6004a464cbe4c85ad919e925ae4bc13308cc68b7900919ae88d531eef7422e4d',
'MS2_Figure8.zip':'ffabe676a8fa69ce1974f49601d7e07ae920877377f7d57aa8701f48ae63d70f',
'Final_Biological_Annotation_Inventory.csv':'0b5dd5fa7412d64d323ec2dca20ba1b6c1dfa80c3e8470bf5de5a475f27f7ee4',
'Biological_Inventory_Audit.json':'29ada3592e39e09afb886749469b67652fef7caac57423478954f669316ffbf7',
'SIRIUS_Upstream_Source_Review_v1.zip':'d357d4d05893d6878dd0484a815198fc33267b25ef67638f4d080e74f123914b',
'POS_Provenance_Source_Review_v1.zip':'476c158ba90cae930704198a854f717878792ae964a00e74fc71337fd01f504f'}
def req(c,m):
 if not c:raise RuntimeError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def rows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def zread(b):
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  req(z.testzip() is None,'ZIP CRC failed')
  r=[(x.replace('\\','/'),z.read(x)) for x in z.namelist() if not x.endswith(('/','\\'))]
  req(len(dict(r))==len(r),'Duplicate normalized ZIP path')
  return dict(r)
def get(z,name):
 r=[v for k,v in z.items() if k.rsplit('/',1)[-1]==name];req(len(r)==1,'Missing/ambiguous '+name);return r[0]
def read(z,name):return rows(get(z,name))
def jread(z,name):return json.loads(get(z,name))
def idx(rs,k):
 d={r[k]:r for r in rs};req(len(d)==len(rs),'Duplicate key '+k);return d
def d(v):
 x=D(str(v));req(x.is_finite(),'Nonfinite numeric value');return x
def approx(a,b,t='1e-10'):
 return abs(d(a)-d(b))<=D(t)
def fnear(a,b,tol=1e-10):return math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol)
def group(rs,k):
 out=defaultdict(list)
 for r in rs:out[r[k]].append(r)
 return dict(out)
def clean(peaks,precursor):
 merged=defaultdict(float)
 for mz,i in peaks:
  if math.isfinite(mz) and math.isfinite(i) and mz>0 and i>0 and abs(mz-precursor)>max(.002,(mz+precursor)*.5*1e-5):merged[mz]+=i
 mx=max(merged.values());return [(m,v/mx) for m,v in sorted(merged.items())]
def ms_parse(b,f):
 energy=None;prec=None;charge=None;peaks=[];blocks=[]
 def flush():
  if energy is not None:
   req(prec is not None and bool(peaks),'Empty MS2 block');blocks.append((energy,prec,clean(peaks,prec)))
 for raw in b.decode('utf-8-sig').splitlines():
  line=raw.strip()
  if not line or line.startswith('#'):continue
  if line.startswith('>'):
   flush();energy=None;peaks=[]
   tag,_,v=line.partition(' ')
   if tag=='>compound':req(v==f,'MS feature ID')
   elif tag=='>parentmass':prec=float(v)
   elif tag=='>charge':charge=int(v)
   elif tag=='>collision':energy=float(v)
  elif energy is not None:peaks.append(tuple(map(float,line.split()[:2])))
 flush();req(charge==(1 if f.startswith('POS') else -1),'MS charge');return blocks
def msp_record(b,ordinal):
 count=0;lines=[]
 for raw in io.StringIO(b.decode('utf-8-sig')):
  if raw.lower().startswith('name:'):
   count+=1
   if count>ordinal:break
  if count==ordinal and raw.strip():lines.append(raw.strip())
 meta={};peaks=[];active=False
 for line in lines:
  if active:peaks.append(tuple(map(float,line.split()[:2])))
  else:
   k,v=line.split(':',1);meta[k.lower()]=v.strip();active=k.lower()=='num peaks'
 req(len(peaks)==int(meta['num peaks']),'MSP declared peak count')
 return meta,clean(peaks,float(meta['precursormz']))
def cosine(q,r,da,weighting):
 mp,ip=(0,1) if weighting=='standard' else (2,.5)
 req(weighting in ('standard','massbank_weighted'),'Unknown weighting')
 a=[m**mp*i**ip for m,i in q];b=[m**mp*i**ip for m,i in r]
 cand=[(a[i]*b[j],i,j) for i,(m,x) in enumerate(q) for j,(n,y) in enumerate(r) if abs(m-n)<=max(da,(m+n)*.5e-5)]
 cand.sort(key=lambda x:(-x[0],x[1],x[2]))
 used1=set();used2=set();weights=[];p=[]
 for w,i,j in cand:
  if i in used1 or j in used2:continue
  used1.add(i);used2.add(j);weights.append(w);m,qi=q[i];n,ri=r[j]
  p.append({'query_mz':m,'reference_mz':n,'query_intensity':qi,'reference_intensity':ri,'mass_error_Da':m-n})
 return min(1,math.fsum(weights)/math.sqrt(math.fsum(x*x for x in a)*math.fsum(x*x for x in b))),p
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--source-root',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);a=ap.parse_args()
 files={};arcs={};source_stats=[]
 for name,h in PIN.items():
  matches=[p for p in a.source_root.rglob(name) if p.is_file() and sha(p.read_bytes())==h]
  req(matches,'Source missing/mismatched '+name);path=sorted(matches)[0];files[name]=path;b=path.read_bytes()
  z=zread(b) if name.endswith('.zip') else None
  manifest_count=0
  if z is not None:
   arcs[name]=z
   for n,v in z.items():
    if n.endswith('Archive_Content_Manifest.json'):
     for key,val in json.loads(v).items():
      req(key in z and sha(z[key])==val['SHA256'].lower() and len(z[key])==val['Bytes'],'Manifest '+name+' '+key);manifest_count+=1
    if n.endswith(('Review_SHA256_Manifest.csv','Inventory_SHA256_Manifest.csv','Audit_Package_SHA256.csv')):
     for r in rows(v):
      key=(r.get('Relative_Path') or str(Path(n).parent/r['File'])).replace('\\','/')
      req(key in z and sha(z[key])==r['SHA256'].lower() and len(z[key])==int(r['Bytes']),'Manifest '+name+' '+key);manifest_count+=1
    if n=='SHA256SUMS.txt':
     for line in v.decode().splitlines():
      hz,key=line.split(None,1);req(sha(z[key.strip()])==hz.lower(),'Figure hash '+key);manifest_count+=1
    if n.endswith(('XIC_Validation_Audit.json','Cross_XIC_Audit.json','Redundancy_Screening_Audit.json','Chemical_Class_Profiling_Audit.json')):
     for k,hz in json.loads(v).get('output_sha256',json.loads(v).get('output_hashes',{})).items():
      req(sha(get(z,k))==hz.lower(),'Audit output hash '+k);manifest_count+=1
    if n=='Upstream_Source_Audit.json':
     for k,hz in json.loads(v)['source_file_fingerprints'].items():
      req(sha(z[k])==hz.lower(),'Upstream script hash '+k);manifest_count+=1
  source_stats.append({'Source':name,'SHA256':h,'Bytes':len(b),'CRC':'PASS' if z is not None else 'Not applicable','Embedded_checksum_entries_verified':manifest_count})
 S=arcs['SIRIUS_Combined_Full_Library_Master_Audit_v1.zip']; E=arcs['Independent_Evidence_Integration_Final_v2.zip'];Q=arcs['Independent_Relative_Quantification_Audit_v1.zip'];C=arcs['Independent_Chemical_Class_Profiling_Audit_v1.zip'];H=arcs['Chemical_Characterization_Review_v1.zip'];I=arcs['Final_Provisional_Inventory_v1.zip'];W=arcs['Comprehensive_Reproducibility_Audit_v1.zip'];A=arcs['SIRIUS_Full_Library_Input_Final_Acceptance_v1.zip'];X=arcs['Chromatographic_Validation_Review_v1.zip'];Y=arcs['Cross_Polarity_XIC_Final_Review_v2.zip'];M=arcs['MS2_Mirror_Plot_Review_v1.zip'];R=arcs['Within_Polarity_Redundancy_Review_v1.zip'];F=arcs['Notobitus_Publication_Figures.zip'];F8=arcs['MS2_Figure8.zip'];PR=arcs['POS_Provenance_Source_Review_v1.zip']
 sa=jread(S,'Final_Combined_Full_Library_Reproducibility_Audit.json');ea=jread(E,'Final_Independent_Evidence_Reconciliation_Audit.json');qa=jread(Q,'Final_Relative_Quantification_Audit.json');ca=jread(C,'Final_Independent_Chemical_Class_Audit.json');ia=jread(A,'Final_Input_Acceptance_Audit.json');wa=jread(W,'Workstation_Integrity_Audit.json');ma=jread(PR,'Final_Matching_Reproducibility_Audit.json');pa=jread(PR,'POS_Reference_Provenance_Audit.json');psa=jread(PR,'POS_Provenance_Sensitivity_Audit.json')
 req(sa['status'].startswith('PASS_') and ea['Status'].startswith('PASS_') and qa['status'].startswith('PASS_') and ca['status'].startswith('PASS_') and ia['status'].startswith('PASS_'),'Prior stage status')
 req(ma['status']=='PASS_SPECTRAL_MATCHING_REPRODUCIBILITY' and ma['positive_upstream_conditional_dependencies'],'Matching status and condition')
 # Verify historical archived copies and stable-ID joins.
 for name in ['Final_1780_Analytical_Feature_Master.csv','Final_Molecular_Group_Membership.csv','Final_Provisional_Molecular_Inventory.csv','Final_Priority_Biological_Candidates.csv','Within_Polarity_Relationship_Evidence.csv','Cross_Polarity_Relationship_Evidence.csv']:
  req(get(H,name)==get(I,name),'Historical inventory copy mismatch '+name)
 m=idx(read(I,'Final_1780_Analytical_Feature_Master.csv'),'Stable_Feature_ID'); e=idx(read(E,'Integrated_1780_Feature_Evidence.csv'),'Stable_Feature_ID');q=idx(read(Q,'Independent_1780_Relative_Signal.csv'),'Stable_Feature_ID');c=idx(read(C,'Independent_Chemical_Class_Feature_Master.csv'),'Stable_Feature_ID');g=idx(read(I,'Final_Molecular_Group_Membership.csv'),'Stable_Feature_ID');gi=idx(read(I,'Final_Provisional_Molecular_Inventory.csv'),'Group_ID')
 req(len(m)==1780 and set(m)==set(e)==set(q)==set(c)==set(g),'1780 membership join')
 polcount=Counter(k.split('_')[0] for k in m);req(polcount=={'POS':1240,'NEG':540},'Polarity inventory')
 inputs=idx(read(A,'Accepted_Production_Input_Inventory.csv'),'Feature_ID'); mod=idx(read(S,'Feature_Module_Coverage.csv'),'Feature_ID')
 req(set(inputs)==set(mod)=={k for k,v in e.items() if v['SIRIUS_input_accepted']=='True'} and len(inputs)==222,'SIRIUS input ID coverage')
 spec_hash=idx(read(E,'Spectral_Search_Input_Checksums.csv'),'Feature_ID')
 req(set(spec_hash)==set(inputs),'Spectral hash ID coverage')
 # Prior spectral acceptance audit records 222 exact hashes; check input SHA with whichever field names are in archived table.
 for k,r in inputs.items():
  req(r['SHA256'].upper() in {str(v).upper() for v in spec_hash[k].values()},'Input checksum crosscheck '+k)
 totals={p:sum((d(r['Sample_area']) for k,r in m.items() if k.startswith(p+'_')),D(0)) for p in ('NEG','POS')}
 grouped=defaultdict(list); priority=idx(read(I,'Final_Priority_Biological_Candidates.csv'),'Stable_Feature_ID'); ep=idx(read(E,'Priority_16_Evidence.csv'),'Stable_Feature_ID');qp=idx(read(Q,'Independent_16_Priority_Relative_Signal.csv'),'Stable_Feature_ID');bio=idx(rows(files['Final_Biological_Annotation_Inventory.csv'].read_bytes()),'Feature_ID')
 ba=json.loads(files['Biological_Inventory_Audit.json'].read_text());req(ba['source_archive_sha256']==PIN['Chemical_Characterization_Review_v1.zip'] and ba['output_sha256']==PIN['Final_Biological_Annotation_Inventory.csv'],'Biological inventory hash')
 req(set(priority)==set(ep)==set(qp)==set(bio)=={k for k,r in e.items() if r['Priority_biological_candidate']=='True'} and len(priority)==16,'Priority feature membership')
 additional=idx(read(C,'Four_Additional_NEG_Rank1_Features.csv'),'Stable_Feature_ID')
 flags=group(read(E,'Feature_Review_Flags.csv'),'Feature_ID')
 final=[];join_checks=0
 for k,x in m.items():
  p=k.split('_')[0];r=e[k];qt=q[k];ct=c[k];gt=g[k];ar=d(x['Sample_area']);pct=ar*100/totals[p]
  req(p==ct['Profile_polarity'] and x['Polarity']==r['Polarity']==qt['Polarity']==gt['Polarity'],'Polarity agreement '+k)
  req(x['Curation_tier']==r['Curation_tier']==qt['Curation_tier']==ct['Curation_tier'],'Tier agreement '+k)
  req(x['Provisional_group_ID']==r['Provisional_group_ID']==gt['Provisional_group_ID'],'Group agreement '+k)
  req(all(d(v)==ar for v in [r['Sample_area'],qt['Sample_area'],ct['Sample_area'],gt['Sample_area']]),'Sample area '+k)
  req(all(approx(v,pct) for v in [x['Relative_area_all_retained_percent'],r['Relative_peak_area_percent'],qt['Independent_relative_signal_all_percent'],gt['Relative_area_all_retained_percent']]),'Relative area '+k)
  req(approx(x['Aligned_mz'],r['Aligned_mz']) and approx(x['Aligned_RT_min'],r['Aligned_RT_min']),'mz RT '+k)
  req(r['Confirmed_identity']=='False','Identity claim '+k)
  grouped[gt['Provisional_group_ID']].append(k)
  if k in mod:
   for module in ('Formula','Quality','CANOPUS','Structure'):
    for run in ('historical','recomputed'):req(int(r[f'{module}_{run}_count'])==int(mod[k][f'{module}_{run}']),'Module count '+k)
  if k in priority:
   pr=bio[k]
   req(pr['Group_ID']==gt['Provisional_group_ID']==ep[k]['Provisional_group_ID'] and pr['Polarity']==p and pr['Confirmed']=='False','Priority metadata '+k)
   req(d(pr['Sample_area'])==ar and approx(pr['Relative_signal_pct'],pct) and d(qp[k]['Sample_area'])==ar,'Priority area '+k)
   req(pr['SIRIUS_rank1_formula']==r['Formula_rank1'] and pr['SIRIUS_rank1_adduct']==r['Formula_rank1_adduct'],'Priority formula/adduct '+k)
  join_checks+=1
  base=dict(r)
  base['Relative_peak_area_percent_independently_recalculated']=qt['Independent_relative_signal_all_percent']
  base['TierA_relative_signal_percent']=qt['Independent_relative_signal_TierA_percent'];base['Within_polarity_priority_relative_signal_percent']=qt['Independent_relative_signal_priority_percent']
  for field,val in ct.items():
   if field not in ('Stable_Feature_ID','Profile_polarity','Curation_tier','Sample_area'):base['Historical_CANOPUS_'+field]=val
  base['Additional_NEG_recomputed_rank1_available']=str(k in additional)
  base['Additional_NEG_recomputed_rank1_formula']=additional[k]['Selected_formula'] if k in additional else ''
  base['Additional_NEG_recomputed_rank1_ClassyFire_superclass']=additional[k]['ClassyFire_superclass'] if k in additional else ''
  base['Additional_NEG_recomputed_rank1_ClassyFire_probability']=additional[k]['ClassyFire_superclass_probability'] if k in additional else ''
  base['Priority_publication_reporting_name']=bio[k]['Reporting_name'] if k in bio else ''
  base['Priority_publication_confidence']=bio[k]['Confidence'] if k in bio else ''
  base['Priority_publication_reporting_formula']=bio[k]['Reporting_formula'] if k in bio else ''
  base['Priority_publication_reporting_ion']=bio[k]['Reporting_ion'] if k in bio else ''
  base['Priority_publication_annotation_note']=bio[k]['Annotation_note'] if k in bio else ''
  base['Review_flags']=';'.join(z['Issue'] for z in flags.get(k,[]))
  final.append(base)
 req(set(grouped)==set(gi) and len(gi)==1772,'Group inventory keys')
 multi=[];single=0
 for groupid,members in grouped.items():
  r=gi[groupid];req(set(members)==set(r['Feature_IDs'].split(';')) and len(members)==int(r['Feature_count']),'Group membership '+groupid)
  req(sum(k.startswith('POS_') for k in members)==int(r['POS_feature_count']) and sum(k.startswith('NEG_') for k in members)==int(r['NEG_feature_count']),'Group polarity count')
  if len(members)>1:multi.append(r)
  else:single+=1
 req(len(multi)==6 and single==1766 and sum(int(r['Feature_count']) for r in multi)==14,'Group counts')
 wr=idx(read(I,'Within_Polarity_Relationship_Evidence.csv'),'Relationship_ID');cr=idx(read(I,'Cross_Polarity_Relationship_Evidence.csv'),'Pair_ID')
 wx=idx(read(X,'XIC_233_Relationship_Evidence.csv'),'Relationship_ID');cx=idx(read(Y,'Cross_XIC_41_Pairs.csv'),'Pair_ID')
 req(set(wr)==set(wx) and set(cr)==set(cx) and len(wr)==233 and len(cr)==41,'Relationship keys')
 for rs,vs,keys in [(wr,wx,['Lower_mz_ID','Higher_mz_ID','Chromatographic_status','Automatic_merge']),(cr,cx,['Positive_ID','Negative_ID','Chromatographic_status','Automatic_merge'])]:
  for k,r in rs.items():req(all(r[col]==vs[k][col] for col in keys),'Relationship endpoint/status '+k)
 pair=read(X,'XIC_220_Pair_Validation.csv');req(len(pair)==220 and len({(r['Lower_mz_ID'],r['Higher_mz_ID']) for r in pair})==220,'Within distinct pairs')
 req(sum(r['Chromatographic_status']=='Strong_chromatographic_agreement' for r in pair)==58,'Strong pairs')
 reviewed=read(E,'Reviewed_Group_Edges.csv');req(len(reviewed)==10,'Reviewed edges')
 selected_edges=[]
 for scope,rs,l,h in [('Within',wr,'Lower_mz_ID','Higher_mz_ID'),('Cross',cr,'Positive_ID','Negative_ID')]:
  for key,r in rs.items():
   req(r[l] in m and r[h] in m and r['Automatic_merge']=='False','Relationship endpoint or automatic merge')
   if r['Grouping_decision']=='Accepted reviewed group':selected_edges.append((scope,key,frozenset((r[l],r[h]))))
 req(set(selected_edges)=={(r['Scope'],r['Relationship_ID'],frozenset((r['Feature_A'],r['Feature_B']))) for r in reviewed},'Reviewed group edge source agreement')
 for r in reviewed:req(g[r['Feature_A']]['Provisional_group_ID']==g[r['Feature_B']]['Provisional_group_ID']==r['Group_ID'],'Reviewed cross-group edge')
 for r in multi:
  members=set(r['Feature_IDs'].split(';'));edges=[x for _,_,x in selected_edges if x<=members];seen={next(iter(members))}
  while True:
   new=seen|set().union(*(x for x in edges if x&seen))
   if new==seen:break
   seen=new
  req(seen==members,'Disconnected group '+r['Group_ID'])
 # Independently reconstruct 8 spectral comparisons from archived .ms and MSP bytes.
 f8s=read(F8,'MS2_Spectral_Evidence_Summary.csv');req(len(f8s)==8 and len({r['feature_id'] for r in f8s})==8,'Figure 8 feature IDs')
 qp8=group(read(F8,'MS2_Experimental_Peaks.csv'),'feature_id');rp8=group(read(F8,'MS2_Reference_Peaks.csv'),'feature_id');fp8=group(read(F8,'MS2_Matched_Fragments.csv'),'feature_id')
 msresults=[];source_match={p:group(read(M,p+'_Selected_Matches.csv'),'feature_id') for p in ('NEG','POS')}
 provenance=idx(read(M,'POS_Selected_Reference_Provenance.csv'),'reference_uid')
 for x in f8s:
  f=x['feature_id'];p=f[:3];req(f in bio,'Plot not a priority feature')
  source=x['source'];ordinal=int(x['reference_uid'].split('_')[1])
  ms=M[f'{p}/experimental/{f}.ms'];req(sha(ms)==inputs[f]['SHA256'].lower(),'Figure query not accepted input '+f)
  block=ms_parse(ms,f)[int(x['query_block'])-1]
  req(fnear(block[0],x['query_collision_energy']) and fnear(block[1],x['query_precursor_mz']),'Collision block '+f)
  qspec=block[2];lib=M[f'{p}/reference_libraries/{source}_{p}_{"primary" if p=="NEG" else "diagnostic"}.msp']
  meta,rspec=msp_record(lib,ordinal)
  req(meta['db#']==x['spectrum_id'] and meta['inchikey']==x['inchikey'] and fnear(meta['precursormz'],x['reference_precursor_mz']),'Reference identity '+f)
  score,pairs=cosine(qspec,rspec,float(x['fragment_tolerance_Da']),x['weighting'])
  req(fnear(score,x['cosine_score'],1e-8) and fnear(score,x['recomputed_cosine'],1e-8) and len(pairs)==int(x['matched_peaks']),'Cosine/fragment count '+f)
  for spectrum,old,k in [(qspec,qp8[f],'query'),(rspec,rp8[f],'reference')]:
   req(len(spectrum)==len(old)==int(x[k+'_peaks']),'Figure peak count '+f+' '+k)
   for (mz,intensity),rr in zip(spectrum,old):req(fnear(mz,rr['mz'],1e-8) and fnear(intensity*100,rr['relative_intensity'],1e-8),'Figure peak values '+f)
  def compare_pairs(a,b):
   req(len(a)==len(b),'Fragment count')
   for ar,br in zip(sorted(a,key=lambda r:float(r['query_mz'])),sorted(b,key=lambda r:float(r['query_mz']))):
    req(all(fnear(ar[k],br[k],1e-8) for k in ar),'Fragment assignment '+f)
  compare_pairs(pairs,[{k:v for k,v in r.items() if k!='feature_id'} for r in fp8[f]])
  eligible=[r for r in source_match[p][f] if r['inchikey'].startswith(x['inchikey'].split('-')[0]) and r['primary_pass']==x['primary_pass']]
  if p=='POS':
   eligible=[r for r in eligible if provenance[r['reference_uid']]['Provenance_category']==('P4' if f=='POS_A_F0796' else 'P1')]
   req(provenance[x['reference_uid']]['Provenance_category']==x['Provenance_category'],'Reference provenance '+f)
  else:req(x['Provenance_category']=='Not classified','NEG reference provenance')
  best=sorted(eligible,key=lambda r:(-float(r['cosine_score']),-int(r['matched_peaks']),r['reference_uid'],int(r['query_block'])))[0]
  req(all(best[k]==x[k] for k in ['reference_uid','query_block','weighting','fragment_tolerance_Da','primary_pass']) and fnear(best['cosine_score'],score,1e-8),'Selection differs '+f)
  compare_pairs(pairs,json.loads(best['matched_fragments_json']))
  msresults.append({'Stable_Feature_ID':f,'Reporting_name':bio[f]['Reporting_name'],'Figure_label':x['annotation'],'Reference_UID':x['reference_uid'],'Reference_accession':x['spectrum_id'],'Provenance_category':x['Provenance_category'],'Primary_pass':x['primary_pass'],'Weighting':x['weighting'],'Query_CE':x['query_collision_energy'],'Historical_cosine':x['cosine_score'],'Independent_cosine':format(score,'.17g'),'Absolute_difference':abs(score-float(x['cosine_score'])),'Matched_fragments':len(pairs),'Query_peaks':len(qspec),'Reference_peaks':len(rspec),'Source_spectra_reparsed':True,'Status':'PASS'})
 # Figure 7 uses the later biological reporting inventory, not legacy names. Verify labels/confidence plus numerical values.
 f7=idx(read(F,'Fig07_Priority_annotations_data.csv'),'Feature_ID');req(set(f7)==set(bio),'Figure 7 membership')
 for k,r in bio.items():
  req(f7[k]['Reporting_name']==r['Reporting_name'] and f7[k]['Confidence']==r['Confidence'] and f7[k]['Confirmed']==r['Confirmed'],'Figure 7 reporting labels '+k)
  req(approx(f7[k]['Relative_signal_pct'],r['Relative_signal_pct']) and d(f7[k]['Sample_area'])==d(r['Sample_area']),'Figure 7 numeric '+k)
 # Reconcile earlier quantitative/chemical class figure audits and check workflow counts (aligned counts lack independent raw aligned lists here).
 fo=idx(read(F,'Fig01_Workflow_data.csv'),'Stage')
 expected={'Retained after conventional blank screen':dict(polcount),'Original Tier A features':dict(Counter(k[:3] for k,r in m.items() if r['Curation_tier']=='A')),'SIRIUS-processed features':dict(Counter(k[:3] for k in inputs)),'Rank-1 CANOPUS records':dict(Counter(k[:3] for k,r in c.items() if r['Classification_status']=='Rank1_classification_selected')),'Superclass predictions (P ≥ 0.70)':dict(Counter(k[:3] for k,r in c.items() if r['ClassyFire_superclass_probability'] and d(r['ClassyFire_superclass_probability'])>=D('.7'))),'Priority biological records':dict(Counter(k[:3] for k in bio))}
 for stage,ct in expected.items():req(all(int(fo[stage][p])==ct[p] for p in ('POS','NEG')),'Workflow count '+stage)
 table_audit=read(C,'Table_Audit_Summary.csv')
 req(all(r['Status']=='PASS' for r in table_audit) and all(any(r['Table'].startswith('Fig0'+str(i)+'_') for r in table_audit) for i in range(2,8)),'Upstream figure data audit')
 # Validate theoretical aggregate counts rather than taking prior audit status on faith.
 sums=sa['totals'];modules=read(S,'Module_Reproducibility.csv')
 for k in ['Historical','Recomputed','Strict','Formatting_only','Full_normalized','Core','Residual_metadata','Additional']:req(sum(int(r[k]) for r in modules)==sums[k],'SIRIUS module aggregate '+k)
 req(sum(int(r['Formula_historical']) for r in mod.values())==1829 and sum(int(r['CANOPUS_historical']) for r in mod.values())==824 and sum(int(r['Structure_historical']) for r in mod.values())==1580,'SIRIUS feature/module reconciliation')
 req(sum(int(r['Formula_historical'])>0 for r in mod.values())==208 and sum(int(r['Structure_historical'])>0 for r in mod.values())==169,'Annotation population')
 req(sum(int(r['CANOPUS_historical'])>0 for r in mod.values())==180,'CANOPUS population')
 spectra=Counter(r['Spectral_search_status'] for r in e.values())
 req(spectra['Primary match']+spectra['Primary spectral evidence']==48 and spectra['Diagnostic only']+spectra['Diagnostic spectral evidence']==9 and spectra['Searched; no retained match']+spectra['No retained library match']==165,'Spectral support population')
 req(ma['all_match_records']==42923+964==43887 and ma['primary_match_records']==14773+44==14817 and ma['features_with_spectral_support']==57,'Archived matching audit aggregate')
 req(sum(int(r['MS2_headers']) for r in inputs.values())==ma['query_MS2_spectra'],'Archived matching spectrum count')
 pprio={p:sum((d(r['Sample_area']) for k,r in bio.items() if k.startswith(p+'_')),D(0))*100/totals[p] for p in totals}
 for p in totals:req(approx(qa['priority_signal_percent'][p],pprio[p]),'Priority total '+p)
 # Group signal table has *separate* within-polarity sums; not molecular concentration.
 gsignal=[]
 for gid,members in grouped.items():
  for p in ('NEG','POS'):
   ids=[k for k in members if k.startswith(p+'_')]
   if ids:
    ar=sum((d(m[k]['Sample_area']) for k in ids),D(0));gsignal.append({'Group_ID':gid,'Polarity':p,'Feature_count':len(ids),'Feature_IDs':';'.join(ids),'Sum_of_member_feature_peak_areas':str(ar),'Percent_of_retained_polarity_peak_area':str(ar*100/totals[p]),'Interpretation':'Descriptive member-feature signal sum, not molecular abundance'})
 req(len(gsignal)==1775,'Group/polarity descriptive rows')
 # Report all reporting-name changes without upgrading any confidence.
 priority_final=[]
 for k,r in bio.items():
  rr=dict(r);rr.update({'Legacy_inventory_reporting_name':priority[k]['Reporting_name'],'Legacy_review_category':priority[k]['Review_category'],'Legacy_study_annotation_category':priority[k]['Study_annotation_category'],'Independent_relative_signal_pct':q[k]['Independent_relative_signal_all_percent'],'Recomputed_structure_rank1_name':e[k]['Recomputed_structure_rank1_name'],'Recomputed_structure_rank1_connectivity':e[k]['Recomputed_structure_rank1_connectivity'],'Recomputed_rank1_formula':e[k]['Recomputed_structure_rank1_formula'],'Formula_structure_rank1_difference':e[k]['Rank1_formula_structure_formula_adduct_difference'],'Spectral_connectivity_review':e[k]['Spectral_connectivity_review'],'Spectral_reference_provenance':e[k]['Spectral_reference_provenance'],'Independent_MS2_panel_available':str(k in {r['Stable_Feature_ID'] for r in msresults}),'Reporting_decision':'Retain publication inventory name and confidence; no identity upgrade'})
  priority_final.append(rr)
 changed=[r for r in priority_final if r['Reporting_name']!=r['Legacy_inventory_reporting_name']]
 req(len(changed)==1 and changed[0]['Feature_ID']=='NEG_A_F0198','Unexpected publication reporting name change')
 # Claim registry separates independently reconciled records from prior documented audit and unresolved work.
 claims=[]
 def claim(section,metric,value,source,status,qualification):
  claims.append(dict(Section=section,Claim=metric,Value=str(value),Evidence=source,Status=status,Qualification=qualification))
 claim('Acquisition','Archived raw acquisition datasets',wa['raw_datasets'],'Workstation_Integrity_Audit.json','DOCUMENTED_PRIOR_AUDIT','6 raw dataset directories are recorded; raw acquisitions were not rehashed in this audit; not a biological replicate count.')
 claim('Acquisition','Historical mzML checksum matches',wa['mzML_historical_matches'],'mzML_Historical_Integrity_Check.csv','DOCUMENTED_PRIOR_AUDIT','4 historical mzML matched in prior workstation audit; raw bytes are not here.')
 claim('Extraction','Aligned POS features',fo['Aligned features']['POS'],'Fig01_Workflow_data.csv','HISTORICAL_ONLY','Raw aligned feature lists and independent MZmine rerun not verified here.')
 claim('Extraction','Aligned NEG features',fo['Aligned features']['NEG'],'Fig01_Workflow_data.csv','HISTORICAL_ONLY','Same qualification.')
 for p in ('NEG','POS'):
  claim('Curation',p+' retained analytical features',polcount[p],'Publication_1780_Feature_Evidence.csv','PASS_RECONCILED','Analytical features, not distinct metabolites.')
  for tier in ('A','B','C','D'):
   claim('Curation',p+' Tier '+tier,sum(k.startswith(p+'_') and r['Curation_tier']==tier for k,r in m.items()),'Publication_1780_Feature_Evidence.csv','PASS_RECONCILED','Original curation tier retained.')
  claim('Quantification',p+' total sample peak area',totals[p],'Independent_Relative_Quantification_Audit_v1.zip','PASS_RECONCILED','Archived integrated peak areas; no reintegration.')
  claim('Quantification',p+' priority signal percent',pprio[p],'Publication_16_Priority_Annotations.csv','PASS_RECONCILED','Polarity-specific peak area, not concentration.')
 claim('Grouping','Provisional groups',len(gi),'Final_Provisional_Molecular_Inventory.csv','PASS_RECONCILED','Not a unique molecular species count; six reviewed groups, including three mixed polarity groups.')
 claim('Grouping','Singleton groups',single,'Final_Provisional_Molecular_Inventory.csv','PASS_RECONCILED','Unconsolidated singleton features do not imply unique metabolite identities.')
 claim('Grouping','Within-polarity relationship records',len(wr),'Within_Polarity_Relationship_Evidence.csv','PASS_RECONCILED','233 hypotheses, 220 distinct pairs; no automatic merges.')
 claim('Grouping','Within-polarity strong chromatographic agreement pairs',58,'XIC_220_Pair_Validation.csv','PASS_RECONCILED','Archived XIC evidence; no raw re-extraction.')
 claim('Grouping','Cross-polarity candidate pairs',len(cr),'Cross_Polarity_Relationship_Evidence.csv','PASS_RECONCILED','No automatic merging; retain 5 reviewed cross edges.')
 claim('Grouping','Reviewed group edges',len(reviewed),'Reviewed_Group_Edges.csv','PASS_RECONCILED','5 within and 5 cross; no new consolidation.')
 claim('SIRIUS','Accepted selected SIRIUS inputs',len(inputs),'Accepted_Production_Input_Inventory.csv','PASS_RECONCILED','222 selected features, not all 1,780.')
 for k in ['Historical','Recomputed','Strict','Full_normalized','Core','Residual_metadata','Additional']:
  claim('SIRIUS',k+' records',sums[k],'Module_Reproducibility.csv','PASS_RECONCILED','Non-overlapping top-10 module comparisons; row-level comparison from prior master.')
 claim('SIRIUS','Historical core agreement percent',sums['Core_percent'],'Final_Combined_Full_Library_Reproducibility_Audit.json','PASS_RECONCILED','Document 20 POS lipid metadata exceptions and three timeout recovery features; no original-config repeatability.')
 claim('Spectral matching','Historical match records',ma['all_match_records'],'Final_Matching_Reproducibility_Audit.json','DOCUMENTED_PRIOR_AUDIT','Prior matching verification; complete POS match table not available in final package, no full matching rerun here.')
 claim('Spectral matching','Spectrally supported features',57,'Publication_1780_Feature_Evidence.csv','PASS_RECONCILED','48 primary, 9 diagnostic only; not confirmed identity.')
 claim('Spectral matching','POS provenance ambiguous reference links',pa['exceptions'],'POS_Reference_Provenance_Audit.json','DOCUMENTED_EXCEPTION','Provenance ambiguity remains; classifications not rederived from source JSONL in this audit.')
 claim('Chemical profiling','Historical rank-1 features',ca['historical_rank1_features'],'Independent_Chemical_Class_Profiling_Audit_v1.zip','PASS_RECONCILED','176 historical rank-1 records; all reproduced in prior computational comparisons.')
 claim('Chemical profiling','P ≥ 0.70 ClassyFire superclass features',sum(expected['Superclass predictions (P ≥ 0.70)'].values()),'Independent_Chemical_Class_Feature_Master.csv','PASS_RECONCILED','117 POS + 50 NEG; not pathway activity.')
 claim('Chemical profiling','Additional NEG rank-1 predictions',len(additional),'Four_Additional_NEG_Rank1_Features.csv','DOCUMENTED_EXCEPTION','Extended profile separate; historical 79 lower-ranked POS candidates outside top-10 scope.')
 claim('Annotation','Priority provisional feature annotations',len(bio),'Publication_16_Priority_Annotations.csv','PASS_RECONCILED','16 provisional records, 12 POS + 4 NEG; not confirmed identities.')
 claim('Annotation','Authentic-standard-confirmed identities',0,'Publication_16_Priority_Annotations.csv','PASS_RECONCILED','No experimental identity confirmation asserted.')
 claim('Figure 8','Independently recalculated comparison scores',len(msresults),'Figure08_Independent_Spectral_Verification.csv','PASS_RECOMPUTED','Eight source .ms/MSP selected matches, not a new entire-library search; taurine diagnostic, LPC18:1 P4, NEG provenance unclassified.')
 claim('Manuscript','Finished manuscript text checked',False,'No final manuscript text supplied','PENDING','Claim register and figure evidence prepared; final text, citations, journal formatting and repository deposit still require review.')
 # Explicit open issues and source scope.
 issues=[
 ('Raw-data custody','Prior workstation audit REVIEW_REQUIRED; raw manifest reused, raw files not rehashed; raw conversion and MZmine rerun not performed here.','Do not claim end-to-end raw-data reproduction; retain workstation raw-data hashes and deposit raw/open data as permitted.'),
 ('Positive spectral input','Conditional upstream dependencies remain in archived matching acceptance.','Describe verified selected input equivalence and limits; do not claim unconditional upstream reproduction.'),
 ('MZmine aligned feature counts','2,945 POS and 1,088 NEG aligned counts exist in Figure 1 data only within this audit.','Verify against original aligned feature tables before use as independently reproduced counts.'),
 ('SIRIUS runtime','Three POS features/30 formula records required 900 s versus original 300 s.','Disclose timeout recovery; original-settings repeatability not established.'),
 ('SIRIUS models/database','Historical versions and individual fingerprint vectors not independently verified.','Report computational candidate/score consistency rather than reproducibility of all hidden model internals.'),
 ('Lipid metadata','20 POS structure rows over POS_A_F1329 and POS_A_F1397 retain metadata differences.','Retain explicit exceptions; do not assert confirmed ceramide molecular species.'),
 ('Rank-1 formula/structure relationship','96 feature flags preserve different rank-1 formula/adduct and structure-associated formula/adduct.','Flag as candidate-level ambiguity, not computational mismatch; do not silently resolve.'),
 ('CANOPUS scope','79 historical POS rank 11–17 rows not independently verified by top-10 recomputation; 34 new NEG rows including 4 rank-1 predictions.','Keep original 176-feature profile separate from extended 180-feature scenario.'),
 ('Reference provenance','POS two ambiguous reference links; NEG provenance unclassified; only selected reference spectra independently reparsed here.','Retain archived provenance classes and avoid treating library references as authentic standards.'),
 ('Grouping','1,772 provisional groups, including 6 reviewed nonsingletons and 3 mixed-polarity groups.','No confirmed unique metabolite count or new consolidation; never combine POS and NEG intensities.'),
 ('Priority names','LPE 18:1 downgraded from putative to tentative; Choline permanent cation reporting preserved; Proline stereochemistry unresolved.','Use later biological inventory as authoritative reporting label, separate from SIRIUS name/score.'),
 ('Quantification','Peak area signals normalized within polarity, not absolute concentration and not biological replication.','No response-factor correction, no cross-polarity pooling, no concentration or fold-change claims.'),
 ('Chemical class interpretation','Predicted classes and NPC pathways do not demonstrate biochemical pathway activity.','Use probability-threshold and background sensitivity with historical denominator.'),
 ('Figure status','Figure source tables and selected spectra checked; original image bytes not regenerated pixel-for-pixel.','Verify final typeset manuscript figure captions and image placements.'),
 ('Final manuscript','No final manuscript text or approved journal target included.','Check manuscript against claim registry, citations, specimen methods, replication, data availability, and journal requirements before submission.')]
 issue_rows=[{'Issue':k,'Finding':v,'Required_reporting_or_next_action':w} for k,v,w in issues]
 for name,path in files.items():req(sha(path.read_bytes())==PIN[name],'Final source mutation '+name)
 out=a.output;req(not out.exists(),'Output exists');out.mkdir(parents=True)
 def write(name,rs):
  p=out/name;p.parent.mkdir(parents=True,exist_ok=True)
  with p.open('w',encoding='utf-8',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
 def copy(name,b):
  p=out/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
 write('tables/Publication_1780_Feature_Evidence.csv',final);write('tables/Publication_16_Priority_Annotations.csv',priority_final);write('tables/Provisional_Group_Polarity_Signal_Summary.csv',gsignal);write('tables/Reviewed_Nonsingleton_Groups.csv',multi);write('tables/Figure08_Independent_Spectral_Verification.csv',msresults)
 write('audits/Source_Integrity.csv',source_stats);write('audits/Manuscript_Claim_Register.csv',claims);write('audits/Reporting_Qualifications_and_Open_Items.csv',issue_rows)
 for name in ['Final_1780_Analytical_Feature_Master.csv','Final_Molecular_Group_Membership.csv','Final_Provisional_Molecular_Inventory.csv','Final_Priority_Biological_Candidates.csv','Within_Polarity_Relationship_Evidence.csv','Cross_Polarity_Relationship_Evidence.csv']:
  copy('historical_inventory/'+name,get(I,name))
 for name in ['Reviewed_Group_Edges.csv','Feature_Review_Flags.csv']:
  copy('tables/'+name,get(E,name))
 # Preserve exact figure bundle and data snapshots; include four audit archives and source biological inventory.
 for name in ['SIRIUS_Combined_Full_Library_Master_Audit_v1.zip','Independent_Evidence_Integration_Final_v2.zip','Independent_Relative_Quantification_Audit_v1.zip','Independent_Chemical_Class_Profiling_Audit_v1.zip']:
  copy('prior_audits/'+name,files[name].read_bytes())
 for name in ['Notobitus_Publication_Figures.zip','MS2_Figure8.zip']:
  copy('figures/'+name,files[name].read_bytes())
 for name in ['Final_Biological_Annotation_Inventory.csv','Biological_Inventory_Audit.json']:
  copy('historical_inventory/'+name,files[name].read_bytes())
 for name in ('Independent_Class_Primary_P070.csv','Independent_Class_Primary_Coverage_P070.csv','Independent_Class_Probability_Coverage.csv','Independent_Background_Coverage.csv','Independent_Background_Class_Profiles.csv','Extended_Recomputed_Coverage_Deltas.csv','Four_Additional_NEG_Rank1_Features.csv'):
  copy('tables/'+name,get(C,name))
 # Stage audit excerpts, preserved exact source bytes.
 for arc,name in [(W,'Workstation_Integrity_Audit.json'),(A,'Final_Input_Acceptance_Audit.json'),(PR,'Final_Matching_Reproducibility_Audit.json'),(PR,'POS_Reference_Provenance_Audit.json'),(PR,'POS_Provenance_Sensitivity_Audit.json'),(X,'XIC_Validation_Audit.json'),(Y,'Cross_XIC_Audit.json')]:
  copy('stage_audit_snapshots/'+name,get(arc,name))
 audit={'status':'PASS_FINAL_PUBLICATION_DATASET_RECONCILIATION_WITH_DOCUMENTED_LIMITATIONS','source_files_verified':len(files),'source_archives_verified':len(arcs),'embedded_checksum_entries_verified':sum(r['Embedded_checksum_entries_verified'] for r in source_stats),'feature_ID_joins_verified':join_checks,'retained_features':len(m),'polarity_counts':dict(polcount),'provisional_groups':len(gi),'singleton_groups':single,'reviewed_nonsingleton_groups':len(multi),'features_in_reviewed_groups':14,'mixed_polarity_groups':sum(int(r['POS_feature_count'])>0 and int(r['NEG_feature_count'])>0 for r in multi),'within_relationship_records':len(wr),'within_distinct_pairs':len(pair),'cross_pairs':len(cr),'reviewed_edges':len(reviewed),'accepted_SIRIUS_inputs':len(inputs),'SIRIUS_totals':sums,'historical_formula_bearing_features':208,'historical_structure_bearing_features':169,'historical_CANOPUS_features':180,'historical_rank1_classification_features':176,'extended_rank1_classification_features':180,'spectral_support_features':57,'primary_spectral_support_features':48,'diagnostic_only_features':9,'priority_features':len(bio),'priority_counts_by_polarity':dict(Counter(k[:3] for k in bio)),'priority_signal_percent_by_polarity':dict((p,str(v)) for p,v in pprio.items()),'publication_name_differences':[r['Feature_ID'] for r in changed],'polarity_specific_group_signal_rows':len(gsignal),'figure8_scores_recomputed':len(msresults),'figure8_matched_fragments':sum(r['Matched_fragments'] for r in msresults),'figure8_max_absolute_score_difference':max(r['Absolute_difference'] for r in msresults),'figure7_reporting_labels_verified':len(bio),'figure1_workflow_stages_reconciled':len(expected),'claim_register_rows':len(claims),'reporting_qualifications':len(issues),'unresolved_internal_reconciliation_failures':0,'metabolite_identities_confirmed':0,'full_raw_workflow_reproduced':False,'manuscript_text_audited':False,'new_SIRIUS_run_this_audit':False,'full_spectral_library_search_rerun_this_audit':False,'historical_feature_merges_modified':False,'cross_polarity_area_summing':False,'source_files_modified':False}
 copy('audits/Final_Publication_Dataset_Audit.json',(json.dumps(audit,indent=2)+'\n').encode())
 copy('reproducibility/audit_publication_dataset.py',Path(__file__).read_bytes())
 copy('README.md',('''# Notobitus affinis — Final publication dataset review
This is the frozen *archive-based analytical dataset review*, not a claim of end-to-end raw-data reproducibility or final manuscript approval.

Start with tables/Publication_1780_Feature_Evidence.csv (one row per stable analytical feature), tables/Publication_16_Priority_Annotations.csv (later reporting vocabulary, including the tentative LPE 18:1 downgrade), historical_inventory/Final_Provisional_Molecular_Inventory.csv (provisional groups), and audits/Manuscript_Claim_Register.csv. Read audits/Reporting_Qualifications_and_Open_Items.csv before drafting Results and Methods. The four prior audit ZIPs and original figure bundles are preserved without modification. The claim register labels reconciled vs previously documented vs historical-only results and unfinished manuscript review.

The original historical tables and the later publication reporting labels are kept distinct. Feature-group signal sums are reported within each polarity only and are descriptive, not molecular concentrations. No features dropped or new groups merged. All chemical assignments are provisional. Historical and extended CANOPUS profiles remain separate. Figure 8 consists of eight selected comparisons whose source MS spectra, reference MSP records, cleaning, matched fragments, cosine weighting and selection were independently recalculated in this review. The original figure image files are preserved, not regenerated or pixel-compared.

Re-run the final audit script with Python 3 (standard library only):
python audit_publication_dataset.py --source-root DIRECTORY_CONTAINING_ALL_PINNED_SOURCE_FILES --output NEW_OUTPUT_DIRECTORY
The script pins 19 source files and prints the final summary. The final archive includes the core derived outputs and prior audit packages but is not a raw-data or reference-library deposit. Some upstream source ZIPs remain external and are identified by SHA256 in Source_Integrity.csv. Obtain them from your project archive before attempting a rerun. Full raw conversion, MZmine extraction, SIRIUS, complete spectral matching, and XIC extraction were NOT rerun in this audit. The final manuscript text has not been supplied or audited. Review journal-specific provenance, sample collection, replication, citations and data availability before submission.
''').encode())
 manifest={str(f.relative_to(out)).replace('\\','/'):{'SHA256':sha(f.read_bytes()),'Bytes':f.stat().st_size} for f in sorted(out.rglob('*')) if f.is_file()}
 copy('Archive_Content_Manifest.json',(json.dumps(manifest,indent=2)+'\n').encode())
 target=out.with_suffix('.zip');req(not target.exists(),'Output ZIP exists')
 with zipfile.ZipFile(target,'x',zipfile.ZIP_DEFLATED) as z:
  for f in sorted(out.rglob('*')):
   if f.is_file():z.write(f,f.relative_to(out))
 saved=zread(target.read_bytes())
 for k,v in manifest.items():req(sha(saved[k])==v['SHA256'] and len(saved[k])==v['Bytes'],'Output manifest')
 print(json.dumps(audit,indent=2));print('FINAL ZIP',target,'bytes',target.stat().st_size,'SHA256',sha(target.read_bytes()),'entries',len(saved))
if __name__=='__main__':main()
