"""Regression checks for the comparative evidence."""
import unittest
import csv
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'workflow/GenomeAudit'
def rows(name):
    with (D/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
class Comparative(unittest.TestCase):
    def test_mapping_exception(self):
        r=rows('genome_comparison')
        self.assertEqual(len(r),14)
        self.assertEqual([x['Query'] for x in r if x['End_to_end_exact']!='True'],['MP000027_RECONCILED'])
    def test_residue_projections(self):
        r=rows('residues')
        self.assertEqual(len(r),158)
        self.assertEqual(sum(x['Original_status']=='UNRESOLVED_REFERENCE_MAPPING' for x in r),24)
        self.assertTrue(all(x['Unchanged']=='True' for x in r))
        ds=[x for x in r if x['Priority']=='YES']
        self.assertEqual(len(ds),8)
        self.assertTrue(all(x['Fresh_full']==x['Fresh_domain'] and x['Fresh_full'].startswith('D') for x in ds))
    def test_sensitive_pair(self):
        r=[x for x in rows('placements') if x['Analysis']=='sensitivity' and x['Group']=='MP24 + R56']
        self.assertEqual(len(r),3)
        self.assertEqual(sum(x['Archived_pass']=='True' for x in r),2)
        self.assertTrue(all(x['Fresh_pass']=='False' and x['Fresh']!='absent' for x in r))
