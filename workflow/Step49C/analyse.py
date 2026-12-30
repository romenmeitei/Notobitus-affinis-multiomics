"""Run with python3 analyse.py Step48_m258ntvC.tar.gz Step49B_ML_oOTROeCT.tar.gz"""
import csv,re,tarfile,sys,hashlib
from pathlib import Path
def parse(s):
 toks=iter(re.findall(r'[^(),:;\s]+|[(),:;]',s))
 branches=[]
 def node():
  t=next(toks)
  if t=='(':
   a=set()
   while True:
    b=node();assert a.isdisjoint(b);a.update(b);sep=next(toks)
    if sep==')':break
    assert sep==','
   t=next(toks)
   if t==';':return a
   x,y=map(float,t.split('/'));support=t
  else:a={t};support=None
  assert next(toks)==':';length=float(next(toks))
  if support:branches.append((a,support,length))
  return a
 u=node();assert len(branches)==len(u)-3
 return u,branches
def save(name,head,rows):
 with open(name+'.tsv','w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head.split());w.writerows(rows)
results=[];audit=[];splits=[];source=[];alltrees={}
M='MP000024_RECONCILED';N='MP000027_RECONCILED';R='CHOL_REF_0056';S='CHOL_REF_0123';H='CTRL_Q9C0D9';C='CTRL_Q9Y6K0';T='CTRL_Q8WUD6'
for run,path in zip(['Selected','Fixed'],sys.argv[1:]):
 source.append([Path(path).name,hashlib.sha256(Path(path).read_bytes()).hexdigest()])
 with tarfile.open(path) as z:
  d={Path(m.name).name:z.extractfile(m).read().decode() for m in z if m.isfile() and m.name.endswith(('.treefile','.iqtree','.log','commands.txt'))}
 names=sorted(s[:-9] for s in d if s.endswith('.treefile') and (run=='Fixed' or s.startswith('Phosphotransferase_')))
 assert len(names)==(4 if run=='Fixed' else 6)
 for n in names:
  tree=d[n+'.treefile'];iq=d[n+'.iqtree'];log=d[n+'.log']
  cmd,=[s for s in d['commands.txt'].splitlines() if '/'+n+'.faa ' in s]
  assert '-B 1000 -alrt 1000 -bnni' in cmd and 'TREE SEARCH COMPLETED' in log and '0 sequences failed composition' in log
  assert 'SH-aLRT support (%) / ultrafast bootstrap' in iq
  model=re.search('Model of substitution: (\\S+)',iq)[1]
  nt,sites=map(int,re.search(r'Input data: (\d+) sequences with (\d+)',iq).groups())
  u,br=parse(tree);assert len(u)==nt
  if run=='Fixed': assert model=='LG+G4' and nt==11
  edges={};label=run+'_'+n.replace('Phosphotransferase_','')
  for a,s,l in br:
   edges[frozenset(a)]=edges[frozenset(u-a)]=s
   splits.append([label,','.join(sorted(a)),','.join(sorted(u-a)),*s.split('/'),l])
  alltrees[label]=(u,set(edges))
  def test(*ids):
   if not set(ids)<=u:return 'not sampled'
   return edges.get(frozenset(ids),'absent')
  results.append([label,model,nt,sites,test(M,R),test(M,C),test(M,T),test(N,H,S),test(N,H),test(N,S),test(C,T)])
  audit.append([label,log.count('WARNING: NNI'),iq.count('near-zero internal'),log.count('is identical to'),0,cmd])
  Path(label+'.nwk').write_text(tree)
save('support','Tree Model Tips Sites MP24_R56 MP24_CEPT1 MP24_CHPT1 MP27_SELENOI_R123 MP27_SELENOI_pair MP27_R123 CHPT1_CEPT1',results)
save('splits','Tree Side_A Side_B SH_aLRT UFBoot Length',splits)
save('audit','Tree NNI_warnings Near_zero_warnings Identical_notes Composition_failures Command',audit)
save('sources','Input SHA256',source)
for reg in ['Full','Core']:
 u,a=alltrees['Selected_'+reg+'_70'];v,b=alltrees['Fixed_'+reg];assert u==v
 print(reg,'unweighted RF',len(a^b)//2,'of',len(a))
