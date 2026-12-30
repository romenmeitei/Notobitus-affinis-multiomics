"""Recover mapped coding intervals and translate them independently."""
from align import *
import itertools,re,mmap
genome_sha='4abe304b8cc616f148e64d00657dd3c174272a048a8dc8de04bc2a76352694e4'
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def queries():return get('Representative_Reconciled_Proteins.faa')+get('Representative_Boundary_Hypotheses.faa')
def extract(genome,loc):
    with genome.open('rb') as f:
        check(hashlib.file_digest(f,'sha256').hexdigest()==genome_sha,'assembly SHA256')
        f.seek(0)
        with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as data:
            refs={}
            for m in re.finditer(rb'(?m)^>(\S+)[^\n]*\n',data):
                i=m.end()
                refs[m[1].decode()]=(i,data.find(b'\n',i)-i)
            for (chrom,start,end) in sorted(loc):
                i,width=refs[chrom]
                a,b=start-1,end-1
                dna=data[i+a+a//width:i+b+b//width+1].replace(b'\n',b'').upper().decode()
                check(len(dna)==end-start+1,chrom)
                yield [chrom,start,end,dna]
def audit(base,genome=None):
    q=fa(queries())
    manifest={r['Model_ID']:r for r in read('Representative_Boundary_Hypotheses')}
    spans,cds={},{}
    for line in (base/'remap.gff').read_text().splitlines():
        if line.startswith('#'):continue
        chrom,_,kind,left,right,_,strand,phase,attr=line.split('\t')
        if kind not in ['mRNA','CDS']:continue
        k,u,v=attr.split('Target=')[1].split()
        if kind=='mRNA':
            check(k not in spans,k)
            spans[k]=(chrom,strand,int(u),int(v))
            cds[k]=[]
        else:
            check(spans[k][:2]==(chrom,strand),k)
            cds[k].append((chrom,int(left),int(right),int(phase)))
    check(set(q)==set(spans) and len(q)==14,'queries')
    if genome:
        loc={t[:3] for ex in cds.values() for t in ex}
        save(base,'coding_intervals','Chromosome Start End Forward_DNA',extract(genome,loc))
    seq={(r['Chromosome'],int(r['Start']),int(r['End'])):r['Forward_DNA'] for r in csv.DictReader((base/'coding_intervals.tsv').open(),delimiter='\t')}
    rows=[]
    for k in sorted(q):
        model=k.split('_')[0]
        chrom,strand,u,v=spans[k]
        r=manifest[model]
        check((chrom,strand)==(r['Chromosome'],r['Strand']),k)
        dna=''
        for c,i,j,phase in sorted(cds[k],reverse=strand=='-'):
            check(phase==(-len(dna))%3,k)
            piece=seq[c,i,j]
            dna+=piece if strand=='+' else piece.translate(str.maketrans('ACGT','TGCA'))[::-1]
        check(len(dna)%3==0,k)
        aa=''.join(code[dna[i:i+3]] for i in range(0,len(dna),3)).removesuffix('*')
        ref=q[k][u-1:v]
        check(len(ref)==len(aa),k)
        diffs=','.join(f'{x}{i}{y}' for i,(x,y) in enumerate(zip(ref,aa),u) if x!=y)
        if k.endswith('_BOUNDARY'):
            left=r['Extension_5prime_sequence'].replace('NONE','')
            right=r['Extension_3prime_sequence'].replace('NONE','')
            check(dna.startswith(left) and dna.endswith(right) and dna[-3:] in ['TAG','TAA','TGA'],k)
            check(aa==q[k] and len(dna)==int(r['Candidate_CDS_nt']) and aa[len(left)//3:].startswith(q[model+'_RECONCILED']),k)
        rows.append([k,chrom,strand,len(cds[k]),len(q[k]),u,v,len(ref)-sum(a!=b for a,b in zip(ref,aa)),diffs,aa==q[k],dna[:3],dna[-3:],sha(dna.encode())])
    save(base,'genome_comparison','Query Chromosome Strand CDS_segments Length From To Identical_positions Substitutions End_to_end_exact First_codon Last_codon CDS_SHA256',rows)
    print('End-to-end matches',sum(r[9] for r in rows),'of',len(rows))
if __name__=='__main__':audit(D,Path(sys.argv[2]) if len(sys.argv)>2 else None)

def chromosome(base):
    def footprint(path):
        return [tuple(r[:8]+[r[8].split('Target=')[1]]) for r in (s.split('\t') for s in path.read_text().splitlines() if not s.startswith('#')) if r[0]=='CM082757.1' and r[2] in ['CDS','mRNA'] and 'Target=MP000027_' in r[8]]
    hits=footprint(base/'remap.gff')
    check(len(hits)==19 and hits==footprint(base/'chromosome_check.gff'),'chromosome remap')
