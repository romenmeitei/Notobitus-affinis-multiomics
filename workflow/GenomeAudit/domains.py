"""Recompute targeted Pfam hits or validate their archived coordinates."""
from genome import *
import gzip
def search(base,folder):
    import pyhmmer as ph
    blocks,manifest=[],[]
    for acc in sorted({r['Versioned_accession'] for r in read('Domain_hits')}):
        raw=gzip.decompress((folder/(acc.split('.')[0]+'.gz')).read_bytes())
        check(acc.encode() in raw,acc)
        blocks.append(raw)
        manifest.append([acc,sha(raw)])
    save(base,'profiles','Accession Uncompressed_SHA256',manifest)
    hits=[]
    with ph.plan7.HMMFile(io.BytesIO(b''.join(blocks))) as models, ph.easel.SequenceFile(io.BytesIO(queries()),format='fasta',digital=True,alphabet=ph.easel.Alphabet.amino()) as q:
        for group in ph.hmmer.hmmsearch(models,q.read_block(),cpus=1):
            for h in group:
                for d in h.domains.reported:
                    a=d.alignment
                    hits.append([h.name.decode(),a.hmm_accession.decode(),a.hmm_from,a.hmm_to,a.target_from,a.target_to,format(d.score,'.1f'),format(d.i_evalue,'.5g')])
    save(base,'hmmsearch','Query Profile HMM_from HMM_to Protein_from Protein_to Bits Targeted_iE',sorted(hits))
def verify(base):
    rows=list(csv.reader((base/'hmmsearch.tsv').open(),delimiter='\t'))[1:]
    ref=Counter(tuple(r[k] for k in 'Protein_ID Versioned_accession HMM_start HMM_end Alignment_start Alignment_end Domain_bit_score'.split()) for r in read('Domain_hits'))
    check(len(ref)==22 and ref<=Counter(tuple(r[:7]) for r in rows),'domain inventory')
    print('All 22 archived hits matched. Extra reported segments',len(rows)-22)
if __name__=='__main__':
    if len(sys.argv)>2:search(D,Path(sys.argv[2]))
    verify(D)
