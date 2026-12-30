"""Post hoc singly charged mass-window comparison against the retained inventory."""
import csv, re
from pathlib import Path
D=Path(__file__).resolve().parent/'tables'
with (D/'S01_inventory.tsv').open(encoding='utf-8-sig') as f:rows=list(csv.DictReader(f,delimiter='\t'))
atoms={'C':12.,'H':1.00782503223,'N':14.00307400443,'O':15.99491461957,'P':30.97376199842}
proton=1.007276466621
targets=[('Choline','C5H14NO','cation'),('Phosphocholine','C5H14NO4P','+'),('CDP-choline','C14H26N4O11P2','+-'),('Ethanolamine','C2H7NO','+'),('Phosphoethanolamine','C2H8NO4P','+-'),('CDP-ethanolamine','C11H20N4O11P2','+-'),('Glycerophosphocholine','C8H20NO6P','+')]
with (D/'S40_pathway.tsv').open('w',newline='') as out:
 w=csv.writer(out,delimiter='\t',lineterminator='\n')
 w.writerow('Target Formula Ion Mode Theoretical_mz Inventory_min Inventory_max Window_ppm Status Feature Observed_mz Ppm_error RT_min'.split())
 for label,formula,modes in targets:
  mass=sum(atoms[k]*int(n or 1) for k,n in re.findall(r'([A-Z])(\d*)',formula))
  for sign in (['cation'] if modes=='cation' else modes):
   mode='NEG' if sign=='-' else 'POS'
   ion={'cation':'[M]+','+':'[M+H]+','-':'[M-H]-'}[sign]
   mz=mass+{'+':proton,'-':-proton,'cation':-0.000548579909}[sign]
   vals=[r for r in rows if r['Polarity']==mode]
   a=[float(r['Aligned_mz']) for r in vals]
   for ppm in (5,10,20):
    hits=[(r,(x/mz-1)*1e6) for r,x in zip(vals,a) if abs(x/mz-1)*1e6<=ppm]
    status='mass_only' if hits else ('no_retained_match' if min(a)<=mz<=max(a) else 'outside_inventory_range')
    for r,e in hits or [({},None)]:
     w.writerow([label,formula,ion,mode,f'{mz:.8f}',min(a),max(a),ppm,status,r.get('Feature',''),r.get('Aligned_mz',''),'' if e is None else f'{e:.4f}',r.get('Aligned_RT_min','')])
