import csv,hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
with (D/'Table_index.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
assert len(rows)==40
for i,r in enumerate(rows,1):
 p=D/'tables'/r['Table']
 assert p.name.startswith(f'S{i:02d}_') and hashlib.sha256(p.read_bytes()).hexdigest()==r['SHA256'],p
assert len(list((D/'trees').rglob('*.treefile')))==25
for n in ['1','2','3','4','S1','S2','S3']:
 for ext in ('png','svg'):assert (D/'figures'/('Fig'+n+'.'+ext)).stat().st_size>0
print('PASS 40 tables, 25 trees and 7 figure pairs')
