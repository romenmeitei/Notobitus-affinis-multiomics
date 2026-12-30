"""Run in Step49B with python3 check.py Step47B_Phylogenetic_Curation.zip Step47C.zip"""
from pathlib import Path
import sys,zipfile,csv,io,hashlib,numpy as np
from collections import Counter
z,b=map(zipfile.ZipFile,sys.argv[1:3])
def get(z,n):
 p,=[p for p in z.namelist() if p.endswith('/'+n)]
 return z.read(p).decode('utf-8-sig')
for l in z.read('PACKAGE_SHA256SUMS.txt').decode().splitlines():
 h,n=l.split('  ',1);assert hashlib.sha256(z.read(n)).hexdigest()==h
def fa(s):return {r.split()[0]:''.join(r.splitlines()[1:]).upper() for r in s.split('>')[1:]}
def tab(z,n):return list(csv.DictReader(io.StringIO(get(z,n+'.tsv')),delimiter='\t'))
def save(n,head,rows):
 with open(n+'.tsv','w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head.split());w.writerows(rows)
M='MP000024_RECONCILED';N='MP000027_RECONCILED';H='CTRL_Q9C0D9';C='CTRL_Q9Y6K0';T='CTRL_Q8WUD6'
R='CHOL_REF_0056';S='CHOL_REF_0123'
full=fa(get(z,'Phosphotransferase_Full.aln.faa'))
alt=fa(get(z,'Representative_Boundary_Hypotheses.faa'))
bd=[];ident=[]
def ungap(s):return s.replace('-','')
for k,(a,e) in [(M,(50,194)),(N,(37,150))]:
 x=full[k];idx=[i for i,c in enumerate(x) if c!='-'];seq=ungap(x);v=alt[k.replace('RECONCILED','BOUNDARY')]
 assert v.endswith(seq)
 br,=[r for r in tab(z,'Representative_Boundary_Hypotheses') if r['Model_ID']==k[:8]]
 for row in tab(z,'Representative_Pfam_Domain_Inventory'):
  if row['Model_ID']!=k[:8]:continue
  d=0 if row['Dataset']=='Primary' else len(v)-len(seq)
  assert (int(row['Alignment_start']),int(row['Alignment_end']))==(a+d,e+d)
  bd.append([k[:8],row['Dataset'],row['Protein_length_aa'],(v if d else seq)[0],v[:d] or '-',a+d,e+d,row['Envelope_end'],row['HMM_end'],row['HMM_coverage_pct'],br['Status'],br['Transcript_boundaries_validated']])
 for j,y in full.items():
  if j==k:continue
  for region,ii in [('full',idx),('before',idx[:a-1]),('match',idx[a-1:e]),('after',idx[e:]),('last50',idx[-50:])]:
   ok=[i for i in ii if y[i] not in '-XU'];same=sum(x[i]==y[i] for i in ok)
   ident.append([k,j,region,len(ii),len(ok),same,round(same*100/len(ok),2) if ok else 'NA'])
assert full[N][full[H].index('U')]=='-'
save('boundaries','ID Dataset Length First Added_peptide Match_start Match_end Envelope_end HMM_end_of_154 HMM_pct Alternative_status Transcript_validated',bd)
save('identities','Candidate Comparator Region Candidate_aa Comparable_positions Matches Identity_pct',ident)
# Unrooted neighbor joining on p distances, randomized ties by shuffling tips.
def nj(X,rng):
 p=rng.permutation(X.shape[0]);X=X[p];L=[frozenset([ids[i]]) for i in p];U=frozenset(ids)
 D=(X[:,None,:]!=X[None,:,:]).mean(axis=2)
 out=set()
 while len(L)>3:
  r=D.sum(1);Q=(len(L)-2)*D-r[:,None]-r[None,:];Q[np.tril_indices(len(L))]=np.inf
  i,j=np.unravel_index(Q.argmin(),Q.shape)
  A=L[i]|L[j];out.update([A,U-A]);L[i]=A;L.pop(j)
  v=(D[i]+D[j]-D[i,j])/2;D[i,:]=v;D[:,i]=v;D[i,i]=0
  D=np.delete(np.delete(D,j,0),j,1)
 return out
Path('inputs').mkdir(exist_ok=True)
rng=np.random.default_rng(49027);stats=[];diagnostics=[];colmap=[]
for mode in ['Full','Core']:
 name='Phosphotransferase_'+mode+'_70'
 f=fa(get(b,name+'.faa'));ids=sorted(f);assert len(ids)==11
 cols=[int(r['Source_1based'])-1 for r in tab(b,'columns') if r['Matrix']==name]
 raw=fa(get(z,'Phosphotransferase_'+mode+'.aln.faa'))
 assert all(''.join(raw[k][i] for i in cols).replace('U','X')==f[k] for k in ids)
 reg={mode:list(range(len(cols)))}
 if mode=='Full':
  pos=np.cumsum([c!='-' for c in full[M]])
  reg['Matched']=[i for i,c in enumerate(cols) if 50<=pos[c]<=194]
  reg['Outside']=[i for i,c in enumerate(cols) if pos[c]<50 or pos[c]>194]
 for label,I in reg.items():
  X=np.array([list(f[k]) for k in ids],dtype='S1')[:,I]
  keep=(X!=b'-').all(axis=0)
  for t,i in enumerate(I):colmap.append([label,t+1,name,i+1,cols[i]+1,int(keep[t])])
  Path('inputs/'+label+'.faa').write_text(''.join('>'+k+'\n'+''.join(f[k][i] for i in I)+'\n' for k in ids))
  X=X[:,keep];assert X.shape[1]>0
  tests=[[M,R],[M,C],[M,T],[C,T],[N,H,S],[N,S]]
  votes=Counter()
  for _ in range(1000):
   splits=nj(X[:,rng.integers(X.shape[1],size=X.shape[1])],rng)
   for t in tests:votes[tuple(t)]+=int(frozenset(t) in splits)
  stats.append([label,len(I),X.shape[1]]+[votes[tuple(t)] for t in tests])
  for k in [M,N]:
   for j in (R,S,H,C,T):
    diagnostics.append([label,k,j,X.shape[1],int((X[ids.index(k)]==X[ids.index(j)]).sum())])
save('distance_check','Region ML_sites Gap_free_sites MP24_R56 MP24_CEPT1 MP24_CHPT1 CEPT1_CHPT1 MP27_SELENOI_R123 MP27_R123',stats)
save('common_sites','Region Candidate Comparator Sites Matches',diagnostics)
save('columns','Region Index Matrix Matrix_position Original_alignment_column NJ_used',colmap)
