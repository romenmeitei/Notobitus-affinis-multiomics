"""Offline consistency checks using only bundled evidence."""
from align import D,check,compare,fa,get,read,sha
import genome,domains,extension,trees,csv
genome.audit(D)
genome.chromosome(D)
domains.verify(D)
compare(D)
ext=D/'extension'
extension.mask(ext)
x=fa((ext/'extended.faa').read_bytes())
q=fa(get('Phosphotransferase_Full.faa'))
q['MP000027_RECONCILED']=fa(get('Representative_Boundary_Hypotheses.faa'))['MP000027_BOUNDARY']
check(q==x,'extended sequences')
trees.compare_trees(D)
runs=list(csv.DictReader((D/'tree_comparison.tsv').open(),delimiter='\t'))
check(len(runs)==25 and sum(r['Analysis'] in ('selected','fixed') for r in runs)==19,'runs')
print('PASS genomic and phylogenetic audit')
