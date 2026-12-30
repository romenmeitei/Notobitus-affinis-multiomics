import unittest, csv, sys, tempfile, zipfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from reproduce import REF, DATA,compare
from check_raw import compare_zip

def table(name):
    with (REF/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
class Tests(unittest.TestCase):
    def test_inventory(self):
        d=table('Step63/inventory.tsv')
        self.assertEqual(len(d),1780)
        self.assertEqual(len(set(r['Feature'] for r in d)),1780)
        for mode,n in [('POS',1240),('NEG',540)]:
            x=[r for r in d if r['Polarity']==mode]
            self.assertEqual(len(x),n)
            self.assertAlmostEqual(sum(float(r['area_pct']) for r in x),100,places=4)
        self.assertEqual(sum(r['shortlist']=='True' for r in d),4)
        self.assertFalse(any(r['Confirmed_identity']=='True' for r in d))
    def test_trees(self):
        self.assertEqual(len(table('Step49/runs.tsv')),15)
        self.assertEqual(sum(r['Tree'].startswith('Fixed') for r in table('Step49C/audit.tsv')),4)
    def test_sensitivity(self):
        grid=table('Step65/grid.tsv')
        self.assertEqual(len(grid),72)
        self.assertTrue(all(float(r['lipid'])>float(r['acid']) for r in grid))
        g=[r for r in table('Step66/crosswalk.tsv') if r['ratio_powder']]
        self.assertEqual(len(g),28)
        self.assertEqual(sum(r['keep5']==r['keep5_powder']=='True' for r in g),9)
    def test_guard(self):
        with tempfile.TemporaryDirectory() as folder:
            a,b=Path(folder)/'a',Path(folder)/'b'
            a.write_text('a\t1\n')
            b.write_text('a\t2\n')
            with self.assertRaises(ValueError):compare(a,b)
            for f in (a,b):
                with zipfile.ZipFile(f,'w') as z:z.writestr('value.tsv',f.name)
            with self.assertRaises(ValueError):compare_zip(a,b)
