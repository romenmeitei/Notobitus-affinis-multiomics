"""Check feature-level lineage from public derived tables, Python 3.12."""
import csv,io,sys,hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
B=D.parent/'Step54B'
def require(ok,label):
    if not ok:raise ValueError(label)
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter=',' if path.suffix=='.csv' else '\t'))
def index(path,k='Feature'):
    rows=read(path)
    mapping={r[k]:r for r in rows}
    require(len(mapping)==len(rows),path)
    return mapping
for r in read(D/'matches.tsv'):
    n=r['Table']
    p=D/Path(n).name if n.startswith('tables/') else B/n
    require(r['Archived_SHA256']==r['Rebuilt_SHA256'],n)
    if p.exists():require(hashlib.sha256(p.read_bytes()).hexdigest()==r['Rebuilt_SHA256'],n)
mods=read(D/'Module_Reproducibility.csv')
require([sum(int(r[k]) for r in mods) for k in ('Historical','Strict','Full_normalized','Core','Additional')]==[4455,4282,4435,4455,36],'module totals')
c,f,s=[index(D/(n+'.csv'),'Feature_ID') for n in ('Feature_Module_Coverage','Formula_Rank1_Comparison','Structure_Rank1_Comparison')]
a=index(B/'all_features.tsv')
u=index(B/'null_summary.tsv')
v=index(D.parent/'Step63/inventory.tsv')
require(len(a)==222 and a.keys()==c.keys()==u.keys() and a.keys()<=v.keys(),'query set')
require(len(s)==169 and len(f)==208 and all(r['Identical']=='True' for r in f.values()),'rank counts')
out=io.StringIO()
w=csv.writer(out,delimiter='\t',lineterminator='\n')
w.writerow('Feature Label Shortlist Primary Cosine After_removal Pairs_remaining Shuffles_ge_observed Library_key SIRIUS_key Rank1_status Top_formula Top_adduct Extended_timeout Lipid_exception'.split())
hits=set()
short=set()
for i in sorted(a):
    x,y,z=a[i],c[i],v[i]
    k=x['SIRIUS_top_key']
    r=s.get(i,{})
    require((i in s)==bool(int(y['Structure_historical'])) and (i in f)==bool(int(y['Formula_historical'])),i)
    if i=='NEG_A_F0152':
        require(k=='QMBJTRGQCOPIQN' and i not in s and y['Structure_recomputed']=='2',i)
    else:require(k==r.get('Historical_InChIkey2D','')==r.get('Recomputed_InChIkey2D',''),i)
    hit=bool(x['Cosine'])
    require(hit==(u[i]['Pass']=='1'),i)
    if hit:
        hits.add(i)
        require(y['Lipid_metadata_exception']==y['Extended_formula_timeout']=='False',i)
    if z['shortlist']=='True':
        short.add(i)
        require(hit and k and k==x['Winner_key'] and x['Still_pass']=='True' and r['Core']=='True',i)
    w.writerow([i,z['Suggested_label'],z['shortlist'],hit,x['Cosine'],x['Remaining_cosine'],x['Remaining_pairs'],u[i]['Shuffled_ge_observed'],x['Winner_key'],k,r.get('Category','ADDITIONAL_ONLY' if k else 'NO_KEY'),f.get(i,{}).get('Historical_formula',''),f.get(i,{}).get('Historical_adduct',''),y['Extended_formula_timeout'],y['Lipid_metadata_exception']])
require(len(hits)==48 and short=={'NEG_A_F0014','NEG_A_F0053','POS_A_F0041','POS_A_F0056'},'selection')
p=D/'feature_audit.tsv'
if sys.argv[1:]==['--write']:p.write_bytes(out.getvalue().encode())
require(p.read_bytes()==out.getvalue().encode(),'feature audit')
print('PASS 222 queries, 48 primary, 4 shortlisted, 169 historical structure keys and one additional key')
