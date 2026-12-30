"""Read-only audit of Step 42C and Step 43 inputs. Run from the WS2 project root."""
from pathlib import Path
import csv, hashlib, json, tempfile
from itertools import combinations

base=Path('08_choline_pathway')
prev=base/'Step43_loq3ilcd'
src=base/'Integrated_Domain_Residue_Topology_20261226_181137'
def require(ok,msg):
    if not ok: raise ValueError(msg)
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

audit=json.loads((prev/'Audit.json').read_text())
manifest=src/'SHA256SUMS.txt'
summary=prev/'Step43.tsv'
require(audit['run']==src.name and digest(manifest)==audit['source_sha256'] and
        digest(summary)==audit['summary_sha256'],'Step 43 input or summary changed')
checks={Path(n.lstrip('*')).name:h for h,n in (line.split(maxsplit=1) for line in manifest.read_text().splitlines() if line.strip())}
inventory=src/'Representative_Pfam_Domain_Inventory.tsv'
sites=src/'Integrated_Domain_Residue_Topology.tsv'
for p in (inventory,sites):
    require(digest(p)==checks[p.name],p.name)
models=read(summary)
hits=read(inventory)
refs=read(sites)
require(len(models)==7 and len(refs)==158,'Unexpected dataset size')
results=[]
pairs=[]
expected_ids=set()
for m in models:
    cid=m['Candidate_ID']
    acc=m['Expected_Pfam']
    rows=[r for r in refs if r['Candidate_ID']==cid]
    supported=[r for r in rows if r['Integration_status']=='SUPPORTED_PRIMARY_CONTEXT']
    require(len(rows)==int(m['Reference_comparisons']) and len(supported)==int(m['Supported_comparisons']),cid)
    for key,pid in [('Primary',cid),('Alternative',cid.replace('_RECONCILED','_BOUNDARY'))]:
        expected_ids.add(pid)
        group=sorted([h for h in hits if h['Protein_ID']==pid],key=lambda h:int(h['Alignment_start']))
        require(group and len({h['Protein_length_aa'] for h in group})==1,pid)
        L=int(group[0]['Protein_length_aa'])
        main=[h for h in group if h['Pfam_accession']==acc]
        require(main and len(main)==int(m['Expected_domain_hits']),pid+' hit count differs')
        positions=[int(float(r[key+'_Position'])) for r in supported]
        require(all(1<=p<=L for p in positions),pid+' coordinates')
        covered=set()
        for h in group:
            a,b,u,v,H=map(lambda k:int(h[k]),['Alignment_start','Alignment_end','HMM_start','HMM_end','HMM_length'])
            require(1<=a<=b<=L and 1<=u<=v<=H and h['Locus_ID']==m['Locus_ID'],pid)
            require(abs(100*(v-u+1)/H-float(h['HMM_coverage_pct']))<0.00011,pid+' HMM coverage')
            ix={i for i,p in enumerate(positions) if a<=p<=b}
            if h['Pfam_accession']==acc: covered.update(ix)
            results.append(dict(**h,Model_role=key,Before_alignment_aa=a-1,After_alignment_aa=L-b,
                HMM_left_unaligned=u-1,HMM_right_unaligned=H-v,
                Supported_comparisons_in_interval=len(ix),Distinct_supported_positions=len({positions[i] for i in ix})))
        require(len(covered)==len(positions),pid+' supported site outside expected intervals')
        for x,y in combinations(group,2):
            d=int(y['Alignment_start'])-int(x['Alignment_end'])-1
            overlap=max(0,min(int(x['Alignment_end']),int(y['Alignment_end']))-int(y['Alignment_start'])+1)
            pairs.append(dict(Protein_ID=pid,First=x['Pfam_accession'],First_no=x['Domain_number'],
                Second=y['Pfam_accession'],Second_no=y['Domain_number'],Overlap_aa=overlap,Gap_aa=max(0,d)))
require(expected_ids=={h['Protein_ID'] for h in hits} and len(expected_ids)==14,'Protein IDs')
out=Path(tempfile.mkdtemp(prefix='Step44_',dir=base))
write('Domain_hits.tsv',results)
if pairs: write('Domain_pairs.tsv',pairs)
(out/'Audit.json').write_text(json.dumps(dict(inputs={str(p):digest(p) for p in [manifest,summary,inventory,sites,prev/'Audit.json',Path(__file__)]},
    proteins=len(expected_ids),hits=len(results),pairs=len(pairs),
    limits='Interval membership only. Counts may overlap. Whole-protein completeness and activity undetermined.'),indent=2))
(out/'SHA256SUMS.txt').write_text(''.join(digest(p)+'  '+p.name+'\n' for p in sorted(out.iterdir())))
print('Protein | length | Pfam | alignment | HMM span | coverage % | i-Evalue | bits | comparisons | unique sites')
for h in results:
    print(h['Protein_ID'],h['Protein_length_aa'],h['Pfam_accession'],h['Alignment_start']+'-'+h['Alignment_end'],
          h['HMM_start']+'-'+h['HMM_end']+'/'+h['HMM_length'],h['HMM_coverage_pct'],h['Independent_domain_Evalue'],
          h['Domain_bit_score'],h['Supported_comparisons_in_interval'],h['Distinct_supported_positions'])
for p in pairs: print(p['Protein_ID'],p['First'],p['Second'],'overlap',p['Overlap_aa'],'gap',p['Gap_aa'])
print('Step 44 domain audit complete:',out.resolve())
