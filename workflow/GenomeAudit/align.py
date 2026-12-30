"""Compare all alignments, input panels and residue projections against Step 47B."""
import csv, hashlib, io, sys, zipfile
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent
Z=zipfile.ZipFile(next((D.parents[1]/'inputs').glob('Step47B*')))
def get(n):
    k,=[k for k in Z.namelist() if k.endswith('/'+n) and (not n.startswith(('Kinase_', 'Phosphotransferase_', 'Cytidylyltransferase_')) or k.startswith('Genomic_'))]
    return Z.read(k)
def read(n):return list(csv.DictReader(io.StringIO(get(n+'.tsv').decode('utf-8-sig')),delimiter='\t'))
def check(ok,n):
    if not ok:raise ValueError(n)
def fa(b):
    d={}
    for rec in b.decode().split('>')[1:]:
        h,*seq=rec.splitlines()
        k=h.split()[0]
        check(k not in d,k)
        d[k]=''.join(seq).upper()
    return d
def sha(b):return hashlib.sha256(b).hexdigest()
def save(base,name,header,rows):
    buf=io.StringIO()
    w=csv.writer(buf,delimiter='\t',lineterminator='\n')
    w.writerow(header.split())
    w.writerows(rows)
    p=base/(name+'.tsv')
    b=buf.getvalue().encode()
    if base!=D or '--write' in sys.argv:p.write_bytes(b)
    check(p.read_bytes()==b,p)
def project(aln,panel,r,coords):
    if not panel:return ''
    ref='CTRL_'+r['Reference_accession']
    k=r['Candidate_ID']
    pos=int(r['Reference_position'])-coords[panel,ref]+1
    a=aln[panel][ref]
    b=aln[panel][k]
    check(pos>0 and a.replace('-','')[pos-1]==r['Reference_residue'],r['Feature_IDs'])
    i=[i for i,x in enumerate(a) if x!='-'][pos-1]
    if b[i]=='-':return '-'
    return b[i]+str(coords[panel,k]+len(b[:i].replace('-','')))
def compare(base):
    old,new,coords={},{},{}
    panels=read('Alignment_Summary')
    summary=[]
    for r in panels:
        p=r['Alignment_panel']
        name=p+'.aln.faa'
        a,b=get(name),(base/'aln'/name).read_bytes()
        old[p],new[p]=fa(a),fa(b)
        raw=fa(get(p+'.faa'))
        for m in [old[p],new[p]]:
            check(len(set(map(len,m.values())))==1 and {k:v.replace('-','') for k,v in m.items()}==raw,p)
        summary.append([p,len(raw),len(next(iter(old[p].values()))),len(next(iter(new[p].values()))),a==b,sha(a),sha(b)])
    for r in read('Alignment_Coordinate_Manifest'):
        p,k=r['Alignment_panel'],r['Protein_ID']
        start,end=int(r['Protein_start']),int(r['Protein_end'])
        coords[p,k]=start
        v=old[p][k].replace('-','')
        check(v==old[r['Family']+'_Full'][k].replace('-','')[start-1:end] and sha(v.encode())==r['Sequence_SHA256'],(p,k))
    check(len(coords)==sum(len(m) for m in old.values()),'coordinate inventory')
    save(base,'alignment_comparison','Panel Sequences Original_sites Fresh_sites Identical Original_sha256 Fresh_sha256',summary)
    data=[]
    for r in read('Integrated_Domain_Residue_Topology'):
        panels=[r['Family']+'_Full',r['Domain_panel']]
        x,y=[[project(m,p,r,coords) for p in panels] for m in [old,new]]
        check(x==[r[p+'residue']+r[p+'position'] for p in ['Candidate_','Domain_candidate_']],(r['Candidate_ID'],x))
        data.append([r['Candidate_ID'],r['Reference_accession'],r['Reference_residue']+r['Reference_position'],*x,*y,x==y,r['Priority_CEPT1_aspartate'],r['Integration_status']])
    check(len(data)==158,'comparisons')
    save(base,'residues','Candidate Reference Site Old_full Old_domain Fresh_full Fresh_domain Unchanged Priority Original_status',data)
    matrices=[]
    for path in sorted((D.parent/'Step47C'/'inputs').glob('*.faa')):
        p,pc=path.stem.removesuffix('_reduced').rsplit('_',1)
        ref=fa(path.read_bytes())
        def mask(aln):
            seq={k:aln[p][k].replace('U','X') for k in ref}
            cols=[i for i,col in enumerate(zip(*seq.values())) if 100*sum(c not in '-X' for c in col)>=int(pc)*len(ref)]
            return {k:''.join(v[i] for i in cols) for k,v in seq.items()}
        check(mask(old)==ref,path)
        fresh=mask(new)
        matrices.append([path.stem,len(next(iter(ref.values()))),len(next(iter(fresh.values()))),fresh==ref])
        if base==D and fresh!=ref:check(fresh==fa((D/'sensitivity'/path.name).read_bytes()),path.name)
        if base!=D:
            (base/'matrices').mkdir(exist_ok=True)
            (base/'matrices'/path.name).write_text(''.join('>'+k+'\n'+v+'\n' for k,v in fresh.items()))
    save(base,'matrices','Panel Original_sites Fresh_sites Identical',matrices)
    print('Residue agreements',Counter(r[-3] for r in data),'Matrix agreements',Counter(r[-1] for r in matrices))
if __name__=='__main__':compare(D if len(sys.argv)==1 or sys.argv[1]=='--write' else Path(sys.argv[1]).resolve())
