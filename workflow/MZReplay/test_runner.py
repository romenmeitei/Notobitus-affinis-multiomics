import unittest,tempfile,zipfile
from pathlib import Path
from run import parse,compare,read,D
class TestReplay(unittest.TestCase):
    def test_schema(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'test.mzmine'
            with zipfile.ZipFile(p,'w') as z:z.writestr('featurelists/featurelist_NEG_Pilot_A_aligned_correlated_gap-filled_data.xml','<featurelist><row id="7"><feature rawdatafile="neg-Rojen_powder_MS2.mzML"><datatype type="feature_state">DETECTED</datatype><datatype type="area">15.5</datatype></feature></row></featurelist>')
            obs=parse(p,'NEG')
            self.assertFalse(compare({'7':{'Sample_area':'15.50000001','Blank_state':'MISSING'}},obs))
            self.assertEqual(len(compare({'7':{'Sample_area':'16'},'9':{}},obs)),2)
    def test_apex(self):
        d=read(D/'apex_5ppm.csv')
        self.assertEqual(len(d),1788)
        self.assertEqual(len(set((r['id'],r['role']) for r in d)),1788)
        self.assertEqual(sum(r['pass']=='True' for r in d),1788)
if __name__=='__main__':unittest.main()
