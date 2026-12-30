"""Classify the 26 December Step 42C snapshot. Run from the project root with Python 3.
Optional argument: exported terminal transcript instead of the native run.
Descriptive flags use existing coverage labels and mapping counts. No activity or orthology inference.
"""
import ast,csv,hashlib,json,re,sys,subprocess,tempfile
from pathlib import Path
base=Path('08_choline_pathway')
run='Integrated_Domain_Residue_Topology_20261226_181137'
def check(ok,msg):
    if not ok: raise ValueError(msg)
if len(sys.argv)==2:
    source=Path(sys.argv[1])
    text=source.read_text(encoding='utf-8-sig')
    check(run in text and 'STEP 42C ASSESSMENT COMPLETED' in text,'Wrong or incomplete transcript')
    audit=json.JSONDecoder().raw_decode(text.split('===== FINAL AUDIT =====')[-1].lstrip())[0]
    rows=[ast.literal_eval(s) for s in text.splitlines() if s.startswith("{'Candidate_ID':")]
    origin='Transcript only. Native checksums not independently verified.'
    parent=Path.cwd()
elif len(sys.argv)==1:
    parent=base
    folder=base/run
    source=folder/'SHA256SUMS.txt'
    for line in source.read_text().splitlines():
        h,name=line.split(None,1)
        check(hashlib.sha256((folder/name).read_bytes()).hexdigest()==h,name)
    for name in ['Candidate_Integrated_Evidence_Summary.tsv','Integration_Audit.json']:
        check(any(s.endswith(' '+name) or s.endswith(' ./'+name) for s in source.read_text().splitlines()),name)
    audit=json.loads((folder/'Integration_Audit.json').read_text())
    with (folder/'Candidate_Integrated_Evidence_Summary.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    origin='Native 42C summary and audit verified against output manifest.'
else: raise SystemExit('Usage: python3 Step43.py [terminal_export.txt]')
check(audit['Status']=='PASS_DOMAIN_RESIDUE_TOPOLOGY_INTEGRATION' and audit['Assembly']=='GCA_041002905.1' and audit['Species']=='Leptoglossus phyllopus','Unexpected audit')
check(len(rows)==len(set(r['Locus_ID'] for r in rows))==audit['Genomic_representatives']==7,'Locus count')
check({r['Candidate_ID'] for r in rows}=={'MP%06d_RECONCILED'%i for i in [4,5,6,13,17,24,27]},'Candidate set')
for field,key,total in [('Reference_comparisons','Reference_residue_comparisons',158),('Supported_comparisons','Supported_integrations',134),('Unresolved_comparisons','Unresolved_comparisons',24)]:
    check(sum(int(r[field]) for r in rows)==audit[key]==total,field)
for r in rows:
    n,s,u=map(lambda k:int(r[k]),['Reference_comparisons','Supported_comparisons','Unresolved_comparisons'])
    check(n==s+u and s>0 and all(int(r[k])==s for k in ['Within_expected_alignment','Stable_domain_context','Stable_residue_topology_context']),r['Candidate_ID'])
    fam=r['Expected_Pfam']
    check(int(r['Expected_domain_hits'])>0 and r['Coverage_category'] in ['HIGH','INTERMEDIATE','PARTIAL'],'Domain evidence')
    r['Family_interpretation']={'PF01633':'Choline/ethanolamine kinase-like','PF01467':'Cytidylyltransferase-like','PF01066':'CDP-alcohol phosphatidyltransferase-like'}[fam]
    r['Mapping_evidence']='All comparisons supported' if not u else f'{u} of {n} unresolved'
    r['Review']={'PF01633':'Resolve CHKA versus ETNK','PF01467':'Review sparse reference sites before PCYT1/PCYT2 assignment','PF01066':'Check model completeness and CHPT1/CEPT1/SELENOI placement'}[fam]
    if int(r['Expected_domain_hits'])>1: r['Review']+=' | Assess each domain hit separately'
    r['Species']=audit['Species']
    r['Assembly']=audit['Assembly']
    r['Claim_limit']='Family candidate only. Subfamily, activity and substrate unresolved.'
out=Path(tempfile.mkdtemp(prefix='Step43_',dir=parent))
with (out/'Step43.tsv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    w.writeheader(); w.writerows(rows)
(out/'Audit.json').write_text(json.dumps(dict(run=run,origin=origin,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),summary_sha256=hashlib.sha256((out/'Step43.tsv').read_bytes()).hexdigest(),audit42C=audit),indent=2))
print(out.resolve())
for r in rows: print(r['Candidate_ID'],r['Coverage_category'],r['Mapping_evidence'])
