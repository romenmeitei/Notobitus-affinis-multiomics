"""Recheck the overlap analysis from the compact hit inventory."""
from compare import *
import tempfile
with (D/'hits.tsv').open() as f:
    hits=[[r['chromosome'],r['strand'],r['query'],int(r['first']),int(r['last']),r['score'],r['identity'],
           [tuple(map(int,s.split('-'))) for s in r['CDS'].split(',')]] for r in csv.DictReader(f,delimiter='\t')]
with tempfile.TemporaryDirectory() as tmp:
    summarize(hits,Path(tmp))
    for name in ['hits.tsv','overlap.tsv']:
        if (Path(tmp)/name).read_bytes()!=(D/name).read_bytes():raise ValueError(name)
print('Verified comparative coding overlap from',len(hits),'mappings')
