"""Summarize all mappings, then compare same-family coding bases on the same strand."""
from search import *
def parse(p):
    hits=[]
    for line in p.read_text().splitlines():
        if not line or line.startswith('#'):continue
        chrom,_,kind,a,b,score,strand,_,attrs=line.split('\t')
        if kind not in ('mRNA','CDS'):continue
        attr=dict(s.split('=',1) for s in attrs.rstrip(';').split(';'))
        q,left,right=attr['Target'].split()
        if kind=='mRNA':
            hits.append([chrom,strand,q,int(left),int(right),score,attr['Identity'],[]])
        else:
            if hits[-1][2]!=q:raise ValueError('non-contiguous CDS')
            hits[-1][-1].append((int(a),int(b)))
    return hits
def bases(h):
    return {i for a,b in h[-1] for i in range(a,b+1)}
def table(path,header,rows):
    with path.open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
def summarize(hits,out):
    refs=panel()
    rows=[]
    for i,h in enumerate(hits,1):
        chrom,strand,q,left,right,score,identity,cds=h
        fam,seq=refs[q]
        rows.append([i,fam,q,chrom,strand,left,right,len(seq),score,identity,','.join(f'{a}-{b}' for a,b in cds)])
    table(out/'hits.tsv','row family query chromosome strand first last length score identity CDS',rows)
    with (D.parent/'Step47C/membership.tsv').open() as f:
        fams={r['ID']:r['Family'] for r in csv.DictReader(f,delimiter='\t')}
    result=[]
    for m in parse(D.parent/'GenomeAudit/remap.gff'):
        if not m[2].endswith('_RECONCILED'):continue
        s=bases(m)
        pairs=[]
        for i,h in enumerate(hits,1):
            if h[:2]!=m[:2] or refs[h[2]][0]!=fams[m[2]]:continue
            t=bases(h)
            n=len(s&t)
            if n:pairs.append((n,n/len(t),i,h[2]))
        n,frac,index,q=max(pairs,default=(0,0,'',''))
        result.append([m[2],m[0],m[1],len(s),len({p[3] for p in pairs}),index,q,n,round(n/len(s),5),round(frac,5)])
    if len(result)!=7:raise ValueError('candidate count')
    table(out/'overlap.tsv','candidate chromosome strand model_nt overlapping_queries best_row query common_nt fraction_model fraction_hit',result)
if __name__=='__main__':
    root=Path(sys.argv[1])
    summarize(parse(root/'all.gff'),root)
