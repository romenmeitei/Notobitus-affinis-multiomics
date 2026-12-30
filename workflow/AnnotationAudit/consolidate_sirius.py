"""Rebuild the archive-based audit from pinned source archives; Python 3 standard library.
Usage: python consolidate_sirius.py [source-directory] [output-directory]
Never writes into source archives. Rebuilds only new outputs; refuses overwrite.
"""
import csv, collections as C, decimal, hashlib, io, json, re, sys, zipfile
from pathlib import Path
from datetime import datetime, timezone
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path('sources')
O=Path(sys.argv[2]) if len(sys.argv)>2 else Path('deliverables')
O.mkdir(parents=True,exist_ok=True)
EXPECTED=json.loads(Path(__file__).with_name('source_hashes.json').read_text())
def sha(b): return hashlib.sha256(b).hexdigest().upper()
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def j(b):return json.loads(b.decode('utf-8-sig'))
def jb(v):return (json.dumps(v,indent=2,ensure_ascii=False)+'\n').encode()
def cb(rows):
    f=io.StringIO(newline='')
    w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ['No_records'])
    w.writeheader();w.writerows(rows)
    return f.getvalue().encode()
def verify_zip(b,name,integrity):
    z=zipfile.ZipFile(io.BytesIO(b))
    names=[n for n in z.namelist() if not n.endswith('/')]
    require(len(names)==len(set(names)),name+' duplicate names')
    require(z.testzip() is None,name+' CRC')
    m=[n for n in names if n.endswith('Archive_Content_Manifest.json')]
    require(len(m)<=1,name+' manifest ambiguity')
    if m:
        manifest=j(z.read(m[0]))
        require(set(manifest)==set(names)-set(m),name+' incomplete manifest')
        for n,v in manifest.items():
            raw=z.read(n)
            require(sha(raw)==v['SHA256'].upper() and len(raw)==v['Bytes'],name+' manifest '+n)
    integrity.append(dict(Archive=name,SHA256=sha(b),Bytes=len(b),Entries=len(names),CRC='PASS',Manifest='PASS' if m else 'NOT_PRESENT',Manifest_entries=len(manifest) if m else 0))
    return z
integrity=[]; blobs={}; zs={}
for n,h in EXPECTED.items():
    b=(D/n).read_bytes()
    require(sha(b)==h.upper(),n+' SHA256 mismatch')
    blobs[n]=b;zs[n]=verify_zip(b,n,integrity)
def find(pattern):
    a=[n for n in zs if re.fullmatch(pattern,n)]
    require(len(a)==1,'ambiguous source '+pattern)
    return zs[a[0]]
def member(z,suffix):
    a=[n for n in z.namelist() if n==suffix or n.endswith('/'+suffix)]
    require(len(a)==1,'ambiguous member '+suffix+str(a))
    return z.read(a[0])
def rows(z,suffix,delimiter=','):
    f=csv.DictReader(io.StringIO(member(z,suffix).decode('utf-8-sig')),delimiter=delimiter)
    require(f.fieldnames and len(set(f.fieldnames))==len(f.fieldnames),'bad schema '+suffix)
    a=list(f)
    require(all(None not in r and None not in r.values() for r in a),'malformed '+suffix)
    return a
def counter(a,fields=None):
    fields=fields or list(a[0])
    require(all(set(r)==set(fields) for r in a),'schema disagreement')
    return C.Counter(tuple(r[k] for k in fields) for r in a)
def equal(a,b):
    c=list(a[0]); return counter(a,c)==counter(b,c)
def subset(a,b):
    c=list(a[0]);return not (counter(a,c)-counter(b,c))
def features(a):return set(r['Feature_ID'] for r in a)
def compare_simple(p,m,h,r,expected):
    fields=list(h[0]); hc,rc=counter(h,fields),counter(r,fields)
    exact=sum((hc&rc).values())
    require((len(h),len(r),exact)==expected,p+' '+m)
    return dict(Polarity=p,Module=m,Historical=len(h),Recomputed=len(r),Strict=exact,Formatting_only=0,Full_normalized=exact,Core=exact,Residual_metadata=0,Additional=len(r)-exact,Historical_features=len(features(h)),Recomputed_features=len(features(r)))
neg=find('SIRIUS_NEG_Full_Library_Master_Audit_v1.zip')
nested={}
for n in neg.namelist():
    if n.endswith('.zip'):
        nested[Path(n).name]=verify_zip(neg.read(n),'NEG_MASTER/'+n,integrity)
neg1=nested['SIRIUS_NEG_Full_Library_Stage01_Comparison_v1.zip']
neg3=nested['SIRIUS_NEG_Full_Library_Stage03_Comparison_v1.zip']
neg4=nested['SIRIUS_NEG_Full_Library_Stage04_Comparison_v1.zip']
nhf=rows(neg1,'PostHighMass_Formula_Historical.csv');nrf=rows(neg1,'PostHighMass_Formula_Recomputed.csv')
require(len(rows(neg1,'Initial_Formula_Historical.csv'))==541 and subset(rows(neg1,'Initial_Formula_Historical.csv'),nhf),'NEG initial subset')
nhq=rows(neg1,'Feature_Quality_Historical.csv');nrq=rows(neg1,'Feature_Quality_Recomputed.csv')
nhc=rows(neg3,'Historical_CANOPUS.csv');nrc=rows(neg3,'Recomputed_CANOPUS.csv')
nhs=rows(neg4,'Historical_Structures.csv');nrs=rows(neg4,'Recomputed_Structures.csv')
pos1=find('SIRIUS_POS_Full_Library_Stage01_Comparison_v1.zip')
rec=find('SIRIUS_POS_Formula_Timeout_Recovery_v2.zip')
pos3=find('SIRIUS_POS_Full_Library_Stage03_Comparison_v1.zip')
A=find('SIRIUS_POS_Branch_A_Stage04_Review_v1.zip')
B=find('SIRIUS_POS_Branch_B_Stage04_Review_v1.zip')
base=find('POS_Historical_Structure_Baseline_v1.zip')
lipid=find('POS_Lipid_Metadata_Provenance_v1.zip')
phf=rows(pos1,'Historical_Formula.csv'); main=rows(pos1,'Recomputed_Formula.csv')
recovery=rows(rec,'Recovered_Formula_Records.csv')
require(len(main)==1209 and len(recovery)==30 and not features(main)&features(recovery),'POS disjoint formula branches')
require(equal(recovery,rows(pos1,'Timeout_Historical_Formula_Records.csv')),'POS timeout recovery target')
require(features(recovery)=={'POS_A_F0375','POS_A_F1270','POS_A_F1382'},'POS timeout IDs')
prf=main+recovery
phq=rows(pos1,'Historical_Quality.csv');prq=rows(pos1,'Recomputed_Quality.csv')
require(subset(rows(rec,'Recovered_Quality_Records.csv'),prq),'POS recovery quality subset')
phc=rows(pos3,'Historical_CANOPUS.csv');prc=rows(pos3,'Recomputed_CANOPUS.csv')
# Stage04 outputs must preserve accepted stage01/03 records.
for m,ref in [('Formula',prf),('CANOPUS',prc)]:
    require(equal(rows(A,'Recomputed_'+m+'.csv')+rows(B,'Recomputed_'+m+'.csv'),ref),'POS stage04 '+m+' preservation')
require(equal(rows(A,'Recomputed_Quality.csv'),prq),'POS stage04 main quality')
require(subset(rows(B,'Recomputed_Quality.csv'),prq),'POS stage04 recovery quality')
require(sha(member(base,'structure_identifications_top-10.tsv'))=='1EACD05BDC6DBFBF939671D808B5F9A6949538DDE8BEDF0834E83A2ED53E9304','historical structure TSV hash')
# Same canonical schema as audited CSV: exclude run-specific internal IDs, use stable mapped feature ID.
ids={'formulaId','alignedFeatureId','compoundId','mappingFeatureId'}
numbers={'structurePerIdRank','formulaRank','ConfidenceScoreExact','ConfidenceScoreApproximate','CSI:FingerIDScore','TanimotoSimilarity','ZodiacScore','SiriusScoreNormalized','SiriusScore','xlogp','dbflags','ionMass','retentionTimeInSeconds','retentionTimeInMinutes'}
def canon(z):
    rr=rows(z,'structure_identifications_top-10.tsv', '\t') if z is base else rows(z,'exports/structure_identifications_top-10.tsv','\t')
    out=[]
    for r in rr:
        f=set(re.findall(r'POS_A_F\d+',r['mappingFeatureId']))
        require(len(f)==1,'stable mapping ID')
        q={'Feature_ID':f.pop()}
        for k,v in r.items():
            if k in ids:continue
            if k in numbers and v:
                d=decimal.Decimal(v)
                if d.is_finite():
                    v=format(d.normalize(),'f') if d!=0 else '0'
            q[k]=v
        out.append(q)
    return out
phs=canon(base); ars=canon(A);brs=canon(B);prs=ars+brs
require(len(ars)==1130 and len(brs)==20 and not features(ars)&features(brs),'POS disjoint structures')
require(equal(ars,rows(A,'Recomputed_Structures.csv')) and equal(brs,rows(B,'Recomputed_Structures.csv')),'POS raw-CSV consistency')
require(equal(prs,rows(B,'Combined_Structure_Records.csv')),'POS combined structures')
labels={'PUBMED','PUBCHEMANNOTATIONBIO','PUBCHEMANNOTATIONDRUG','PUBCHEMANNOTATIONFOOD','PUBCHEMANNOTATIONSAFETYANDTOXIC'}
def normlinks(s):return ';'.join(t[:-7] if t.endswith(':(null)') and t[:-7] in labels else t for t in s.split(';'))
differences=[]; residual=[]; substitutions=[]; ranks=[]; module=[]
def compare_structure(p,h,r,expected):
    def key(x):return (x['Feature_ID'],x['structurePerIdRank'])
    hd={key(x):x for x in h};rd={key(x):x for x in r}
    require(len(hd)==len(h) and len(rd)==len(r),'duplicate rank keys')
    require(hd.keys()<=rd.keys(),'missing historical rank keys')
    require(set(h[0])==set(r[0]),'structure schema')
    strict=full=core=fmt=0; tok=C.Counter(); rank=C.Counter(); residualfeatures=C.Counter()
    for k,a in hd.items():
        b=rd[k];diff={col for col in a if a[col]!=b[col]}
        aN=normlinks(a['links']);bN=normlinks(b['links'])
        fullmatch=not (diff-{'links'}) and aN==bN
        isstrict=not diff
        strict+=isstrict;full+=fullmatch;fmt+=fullmatch and not isstrict
        if isstrict: category='STRICT'
        elif fullmatch:category='FORMATTING_ONLY'
        else:
            require(p=='POS' and k[0] in {'POS_A_F1329','POS_A_F1397'} and diff=={'links','dbflags'},'unexpected residual '+str(k)+str(diff))
            ts=bN.split(';')
            require(ts.count('LIPID:(Cer(d18:1_16:0))')==1,'lipid token')
            ts.remove('LIPID:(Cer(d18:1_16:0))')
            require(';'.join(ts)==aN and int(b['dbflags'])-int(a['dbflags'])==2**32 and int(b['dbflags'])^int(a['dbflags'])==2**32,'lipid delta')
            category='LIPID_METADATA_DIFFERENCE';residualfeatures[k[0]]+=1
            residual.append(dict(Polarity=p,Feature_ID=k[0],Rank=k[1],Historical_links=a['links'],Recomputed_links=b['links'],Historical_dbflags=a['dbflags'],Recomputed_dbflags=b['dbflags'],Added_token='LIPID:(Cer(d18:1_16:0))',DB_flag_delta=2**32,Core_identical=True))
        core+=1
        # count directional bare->explicit null substitutions on aligned tokens after removing one verified lipid token
        at=a['links'].split(';');bt=b['links'].split(';')
        if category=='LIPID_METADATA_DIFFERENCE':bt.remove('LIPID:(Cer(d18:1_16:0))')
        require(len(at)==len(bt),'link token count')
        for i,(x,y) in enumerate(zip(at,bt)):
            if x!=y:
                require(x in labels and y==x+':(null)','unexpected link token '+str((x,y)))
                tok[x]+=1;substitutions.append(dict(Polarity=p,Feature_ID=k[0],Rank=k[1],Token_index=i,Historical=x,Recomputed=y))
        for col in sorted(diff):
            differences.append(dict(Polarity=p,Feature_ID=k[0],Rank=k[1],Category=category,Field=col,Historical=a[col],Recomputed=b[col]))
        if k[1]=='1':
            rank['count']+=1;rank['strict']+=isstrict;rank['full']+=fullmatch;rank['core']+=1
            ranks.append(dict(Polarity=p,Feature_ID=k[0],Historical_InChIkey2D=a['InChIkey2D'],Recomputed_InChIkey2D=b['InChIkey2D'],Strict=isstrict,Full_normalized=fullmatch,Core=True,Category=category))
    require((len(h),len(r),strict,full,core,sum(tok.values()))==expected,p+' structure totals '+str((len(h),len(r),strict,full,core,sum(tok.values()))))
    if p=='POS':require(residualfeatures=={'POS_A_F1329':10,'POS_A_F1397':10},'lipid counts')
    print(p,'structure',strict,full,core,'rank1',dict(rank),'tokens',dict(tok))
    return dict(Polarity=p,Module='Structure',Historical=len(h),Recomputed=len(r),Strict=strict,Formatting_only=fmt,Full_normalized=full,Core=core,Residual_metadata=core-full,Additional=len(r)-core,Historical_features=len(features(h)),Recomputed_features=len(features(r)))
for p,hf,rf,hq,rq,hc,rc,hs,rs,counts in [
 ('NEG',nhf,nrf,nhq,nrq,nhc,nrc,nhs,nrs,[(590,590,590),(84,84,84),(214,248,214),(430,432,393,430,430,76)]),
 ('POS',phf,prf,phq,prq,phc,prc,phs,prs,[(1239,1239,1239),(138,138,138),(610,610,610),(1150,1150,1014,1130,1150,229)])]:
    for name,h,r,e in zip(['Formula','Quality','CANOPUS'],[hf,hq,hc],[rf,rq,rc],counts[:3]):
        module.append(compare_simple(p,name,h,r,e))
    module.append(compare_structure(p,hs,rs,counts[3]))
for f in ['POS_A_F1329','POS_A_F1397']:
    require(lipid.read('spectra/historical/'+f+'.ms')==lipid.read('spectra/reproduced/'+f+'.ms'),'lipid spectral identity '+f)
require(lipid.read('comparison/POS_Historical_Structure_Comparison_Review_v1.zip')==blobs['POS_Historical_Structure_Comparison_Review_v1.zip'],'embedded POS comparison hash')
require(features(phq)==features(phf) and len(features(phq))==138 and len(features(nhq))==84 and len(features(nhf))==70,'formula coverage')
require(features(phs)<=features(phf) and features(nhs)<=features(nhf),'structure features')
# Validate mapped candidates against formula ranks/formula/adduct on accepted expanded exports.
mapping=find('SIRIUS_POS_Branch_A_Stage04_Mapping_Review_v1.zip')
expanded=rows(mapping,'Expanded_Formula_Records.csv')
def fk(r):return (r['Feature_ID'],r['formulaRank'],r['molecularFormula'],r['adduct'],r['precursorFormula'])
require(len(expanded)==1742 and subset(main,expanded),'expanded A formula preservation')
require(all(fk(r) in set(map(fk,expanded)) for r in ars),'A expanded structure-to-formula mapping')
require(all(fk(r) in set(map(fk,recovery)) for r in brs),'B structure-to-formula mapping')
def totals(a):
    keys=['Historical','Recomputed','Strict','Formatting_only','Full_normalized','Core','Residual_metadata','Additional']
    d={k:sum(r[k] for r in a) for k in keys}
    for k in ['Strict','Full_normalized','Core']:d[k+'_percent']=100*d[k]/d['Historical']
    return d
pos=totals([x for x in module if x['Polarity']=='POS'])
combined=totals(module)
require((combined['Historical'],combined['Recomputed'],combined['Strict'],combined['Full_normalized'],combined['Core'],combined['Residual_metadata'])==(4455,4491,4282,4435,4455,20),'combined totals')
# Report every individual feature and retain additional predictions separately.
feature_summary=[];formula_rank1=[];neg_extra_canopus=[];neg_extra_structures=[]
for pol,hf,rf,hq,rq,hc,rc,hs,rs in [('NEG',nhf,nrf,nhq,nrq,nhc,nrc,nhs,nrs),('POS',phf,prf,phq,prq,phc,prc,phs,prs)]:
    for f in sorted(features(hq)):
        d={'Polarity':pol,'Feature_ID':f}
        for mod,h,r in [('Formula',hf,rf),('Quality',hq,rq),('CANOPUS',hc,rc),('Structure',hs,rs)]:
            aa=[x for x in h if x['Feature_ID']==f];bb=[x for x in r if x['Feature_ID']==f]
            d[mod+'_historical']=len(aa);d[mod+'_recomputed']=len(bb)
        d['Lipid_metadata_exception']=f in {'POS_A_F1329','POS_A_F1397'}
        d['Extended_formula_timeout']=f in features(recovery)
        feature_summary.append(d)
    h1={x['Feature_ID']:x for x in hf if x['formulaRank']=='1'}
    r1={x['Feature_ID']:x for x in rf if x['formulaRank']=='1'}
    require(h1.keys()==features(hf) and h1==r1,pol+' rank-1 formula')
    for f,x in sorted(h1.items()):
        formula_rank1.append(dict(Polarity=pol,Feature_ID=f,Historical_formula=x['molecularFormula'],Recomputed_formula=r1[f]['molecularFormula'],Historical_adduct=x['adduct'],Recomputed_adduct=r1[f]['adduct'],Identical=True))
fields=list(nhc[0]); remaining=counter(nhc,fields)
for x in nrc:
    k=tuple(x[c] for c in fields)
    if remaining[k]>0:remaining[k]-=1
    else:neg_extra_canopus.append(x)
keys={(x['Feature_ID'],x['structurePerIdRank']) for x in nhs}
for x in nrs:
    if (x['Feature_ID'],x['structurePerIdRank']) not in keys:neg_extra_structures.append(x)
require(len(neg_extra_canopus)==34 and len(neg_extra_structures)==2 and all(x['Feature_ID']=='NEG_A_F0152' and x['ConfidenceScoreExact']=='-Infinity' for x in neg_extra_structures),'additional NEG candidates')
require(len(formula_rank1)==208 and len(feature_summary)==222,'rank1 or input feature coverage')
timestamp=datetime.now(timezone.utc).isoformat()
limitations=[
 'Historical analytical fields were compared after harmonizing run-specific project identifiers and exact decimal representations; strict is record-level, not file byte equivalence. No numerical tolerance.',
 'Only five named database link labels may change from bare tokens to explicit :(null); token order and all other values retained.',
 '20 POS structure rows have separately reported lipid metadata changes (not normalized into full matches). Candidate identifiers, ranks, scores, formulas, adducts and all other fields match.',
 'POS 30 formula rows for three features require 900 s rather than original 300 s; original-configuration repeatability is not established.',
 'NEG has 34 additional CANOPUS and 2 additional structure records; additional records are not counted as historical recoveries.',
 'Fingerprint computation completion is documented in source reviews, but individual fingerprint vectors and historical model/database versions were not independently verified.',
 'Computational annotation reproducibility is not compound identity validation. No assertion of confirmed ceramide molecular species.',
 'The uploaded ZIP contents and checksums were independently verified; live workstation files and project databases were not accessed or modified.',
 'Counts exclude overlapping NEG initial 541 formulas, POS recovery quality subset, pilot records, expanded top20 rows, and repeated stage exports.']
def audit(p,t,mods):
    return {'status': 'PASS_'+p+'_HISTORICAL_CORE_REPRODUCIBILITY_WITH_DOCUMENTED_METADATA_EXCEPTIONS',
        'timestamp_utc':timestamp,'study':'Notobitus affinis LC-MS/MS metabolomics','polarity':p,
        'totals':t,'modules':mods,'input_features':138 if p=='POS' else 222,
        'formula_bearing_features':138 if p=='POS' else 208,
        'historical_CANOPUS_features':128 if p=='POS' else 180,
        'historical_structure_features':122 if p=='POS' else 169,
        'historical_rank1_structure_core_matches':122 if p=='POS' else 169,
        'historical_rank1_formula_matches':138 if p=='POS' else 208,
        'historical_rank1_structure_complete_matches_after_null_link_normalization':120 if p=='POS' else 167,
        'null_link_token_substitutions':229 if p=='POS' else 305,
        'NEG_additional_structures_computational_inventory_only':None if p=='POS' else 2,
        'residual_lipid_metadata_features':['POS_A_F1329','POS_A_F1397'],
        'metadata_exact_reproducibility_established':False,'original_configuration_repeatability_established':False,
        'sirius_recomputation_performed_in_master':False,'numeric_tolerance_applied':False,
        'fingerprint_vectors_independently_verified':False,'historical_model_database_versions_verified':False,
        'metabolite_identity_validated':False,'live_workstation_integrity_reverified':False,
        'limitations':limitations}
def package(path,files):
    require(not path.exists(),'output exists: '+str(path))
    manifest={n:dict(SHA256=sha(b),Bytes=len(b)) for n,b in files.items()}
    files=dict(files);files['Archive_Content_Manifest.json']=jb(manifest)
    with zipfile.ZipFile(path,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for n,b in sorted(files.items()):z.writestr(n,b)
    verify_zip(path.read_bytes(),path.name,[])
    print(path, path.stat().st_size, sha(path.read_bytes()),len(files))
def readme(p,t):
    return ('# '+p+' full-library SIRIUS reproducibility audit\n\n'
      'Historical records: '+str(t['Historical'])+'; strict: '+str(t['Strict'])+'; normalized full-field: '+str(t['Full_normalized'])+'; core: '+str(t['Core'])+'.\n\n'
      'Rebuild: extract the original NEG master from combined source_archives/ and the original 18 POS source ZIPs from the POS master source_archives/ into a single source directory; place source_hashes.json alongside consolidate_sirius.py; run python consolidate_sirius.py <source-directory> <new-output-directory>. The NEG master ZIP must be in the same source directory. The code refuses to overwrite existing outputs.\n\n'
      +'\n'.join('- '+x for x in limitations)+'\n').encode()
common={'reproducibility/consolidate_sirius.py':Path(__file__).read_bytes(),'reproducibility/source_hashes.json':jb(EXPECTED)}
pos_mod=[x for x in module if x['Polarity']=='POS']
pfiles={**common,'README.md':readme('POS',pos),'audits/Final_POS_Master_Reproducibility_Audit.json':jb(audit('POS',pos,pos_mod)),
 'tables/Module_Reproducibility.csv':cb(pos_mod),'tables/Structure_Field_Differences.csv':cb([x for x in differences if x['Polarity']=='POS']),
 'tables/Lipid_Metadata_Exceptions.csv':cb(residual),'tables/Structure_Rank1_Comparison.csv':cb([x for x in ranks if x['Polarity']=='POS']),
 'tables/Null_Link_Substitutions.csv':cb([x for x in substitutions if x['Polarity']=='POS']),
 'tables/Source_Archive_Integrity.csv':cb([x for x in integrity if not x['Archive'].startswith('NEG_MASTER/') and not x['Archive'].startswith('SIRIUS_NEG')]),
 'tables/Feature_Module_Coverage.csv':cb([x for x in feature_summary if x['Polarity']=='POS']),
 'tables/Formula_Rank1_Comparison.csv':cb([x for x in formula_rank1 if x['Polarity']=='POS']),
 'tables/POS_CANOPUS_Scientific_Review_Flags.csv':member(pos3,'Scientific_Review_Flags.csv'),
 'tables/POS_Branch_A_Rank1_Formula_Structure_Ambiguities.csv':member(A,'Rank1_Formula_Structure_Ambiguities.csv'),
 'tables/POS_Branch_B_Rank1_Formula_Structure_Ambiguities.csv':member(B,'Rank1_Formula_Structure_Ambiguities.csv'),
 'tables/Historical_Formula.csv':cb(phf),'tables/Recomputed_Formula.csv':cb(prf),'tables/Historical_Quality.csv':cb(phq),'tables/Recomputed_Quality.csv':cb(prq),
 'tables/Historical_CANOPUS.csv':cb(phc),'tables/Recomputed_CANOPUS.csv':cb(prc),'tables/Historical_Structures.csv':cb(phs),'tables/Recomputed_Structures.csv':cb(prs)}
for k,v in blobs.items():
    if 'NEG' not in k:pfiles['source_archives/'+k]=v
pospath=O/'SIRIUS_POS_Full_Library_Master_Audit_v1.zip'
package(pospath,pfiles)
cfiles={**common,'README.md':readme('Combined NEG and POS',combined),'audits/Final_Combined_Full_Library_Reproducibility_Audit.json':jb(audit('COMBINED',combined,module)),
 'tables/Module_Reproducibility.csv':cb(module),'tables/Polarity_Reproducibility.csv':cb([{'Polarity':p,**totals([x for x in module if x['Polarity']==p])} for p in ['NEG','POS']]+[{'Polarity':'COMBINED',**combined}]),
 'tables/Source_Archive_Integrity.csv':cb(integrity),'tables/Structure_Field_Differences.csv':cb(differences),'tables/Lipid_Metadata_Exceptions.csv':cb(residual),
 'tables/Structure_Rank1_Comparison.csv':cb(ranks),'tables/Null_Link_Substitutions.csv':cb(substitutions),
 'tables/Feature_Module_Coverage.csv':cb(feature_summary),
 'tables/Formula_Rank1_Comparison.csv':cb(formula_rank1),
 'tables/NEG_Additional_CANOPUS.csv':cb(neg_extra_canopus),
 'tables/NEG_Additional_Structures_Computational_Inventory_Only.csv':cb(neg_extra_structures),
 'source_archives/'+pospath.name:pospath.read_bytes(),'source_archives/SIRIUS_NEG_Full_Library_Master_Audit_v1.zip':blobs['SIRIUS_NEG_Full_Library_Master_Audit_v1.zip']}
package(O/'SIRIUS_Combined_Full_Library_Master_Audit_v1.zip',cfiles)
for k,h in EXPECTED.items():require(sha((D/k).read_bytes())==h.upper(),'source changed '+k)
print('FINAL STATUS: PASS_COMBINED_HISTORICAL_CORE_REPRODUCIBILITY_WITH_DOCUMENTED_METADATA_EXCEPTIONS')
print(json.dumps(combined,indent=2))
