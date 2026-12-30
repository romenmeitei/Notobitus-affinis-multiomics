"""python analyse.py ../Step48_m258ntvC.tar.gz   (from this folder)"""
import sys,re,tarfile,csv,hashlib,itertools
from pathlib import Path
from collections import Counter
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans'})
with tarfile.open(sys.argv[1]) as t:
 files={Path(m.name).name:t.extractfile(m).read().decode() for m in t if m.isfile() and m.name.endswith(('.treefile','.log','.iqtree','commands.txt'))}
meta={r['ID']:r for r in csv.DictReader(open('membership.tsv'),delimiter='\t')}
def save(name,fields,rows):
 with open(name+'.tsv','w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
def parse(s):
 toks=iter(re.findall(r'[^(),:;\s]+|[(),:;]',s))
 def node():
  x=next(toks);ch=[]
  if x=='(':
   while True:
    ch.append(node());sep=next(toks)
    if sep==')':break
    assert sep==','
   x=next(toks)
   if x==';':return ('',ch,0,set.union(*(c[3] for c in ch)))
  assert next(toks)==':'
  return (x,ch,float(next(toks)),set.union(*(c[3] for c in ch)) if ch else {x})
 return node()
def strong(x):
 a,b=map(float,x.split('/'));return a>=80 and b>=95
def ref(i):return 'CHOL_REF_%04d'%i
def mp(i):return 'MP%06d_RECONCILED'%i
def key(x,y):return min((tuple(sorted(x)),tuple(sorted(y))),key=lambda a:(len(a),a))
def join(x):return ','.join(sorted(x))
summ=[];splits=[];focus=[];trees={};branches={};models={}
for name in sorted(k[:-9] for k in files if k.endswith('.treefile')):
 tree=trees[name]=parse(files[name+'.treefile']);U=tree[3];fam=name.split('_')[0]
 expected={k for k,r in meta.items() if r['Family']==fam and r['Status'] in ('PRIMARY_REPRESENTATIVE','CANDIDATE','CONTROL')}
 if 'reduced' in name:expected-={ref(66)} if fam.startswith('C') else {ref(45),ref(123)}
 assert U==expected
 log=files[name+'.log'];iq=files[name+'.iqtree']
 assert 'TREE SEARCH COMPLETED' in log and '0 sequences failed composition' in log and 'SH-aLRT support (%) / ultrafast bootstrap' in iq
 cmd,=[l for l in files['commands.txt'].splitlines() if '/'+name+'.faa ' in l]
 assert '-B 1000 -alrt 1000 -bnni' in cmd
 def field(k):return re.search(k,iq)[1]
 model=models[name]=field('Best-fit model according to BIC: (\\S+)')
 summ.append([name,len(U),field(r'with (\d+) amino-acid sites'),field(r'parsimony informative sites: (\d+)'),model,field(r'Log-likelihood of the tree: ([-.0-9]+)'),0,log.count('WARNING: NNI'),iq.count('near-zero internal'),log.count('is identical to')])
 D=branches[name]={}
 def visit(n):
  x,ch,length,A=n
  if ch and x:
   D[key(A,U-A)]=x
   splits.append([name,join(A),join(U-A),*x.split('/'),length,strong(x)])
  for c in ch:visit(c)
 visit(tree);assert len(D)==len(U)-3
 tests={'Kinase':[('ETNK | CHK',{mp(6),ref(12),ref(120),'CTRL_Q9HBU6','CTRL_Q9NVF9'}),('MP4 + R80',{mp(4),ref(80)}),('MP6 + R120',{mp(6),ref(120)}),('MP4 + MP5 + R80 + R11',{mp(4),mp(5),ref(80),ref(11)})],
 'Cytidylyltransferase':[('PCYT2 | PCYT1',{mp(17),ref(44),ref(75),'CTRL_Q99447'}),('MP17 + R75',{mp(17),ref(75)}),('MP13 + R60',{mp(13),ref(60)})],
 'Phosphotransferase':[('SELENOI side',{mp(27),ref(123),'CTRL_Q9C0D9'}),('MP24 + R56',{mp(24),ref(56)}),('MP24 + CEPT1',{mp(24),'CTRL_Q9Y6K0'}),('CHPT1 + CEPT1',{'CTRL_Q8WUD6','CTRL_Q9Y6K0'})]}
 for test,A in tests[fam]:
  A=A&U;x=D.get(key(A,U-A));focus.append([name,test,join(A),x or 'absent',strong(x) if x else False])
assert len(trees)==15
save('runs','Matrix Tips Sites Informative BIC_model Log_likelihood Composition_failures NNI_warnings Near_zero_warnings Identical_notes',summ)
save('bipartitions','Matrix Side_A Side_B SH_aLRT UFBoot Branch_length Both_thresholds',splits)
save('placements','Matrix Test Side_A SH_aLRT/UFBoot Both_thresholds',focus)
rf=[]
for a,b in itertools.combinations(trees,2):
 if a.split('_')[0]!=b.split('_')[0]:continue
 U=trees[a][3]&trees[b][3]
 def restrict(n):return {key(set(s)&U,U-set(s)) for s in branches[n] if min(len(U&set(s)),len(U-set(s)))>1}
 x,y=restrict(a),restrict(b);rf.append([a,b,len(U),len(x^y),len(x)+len(y)])
save('topology_RF','Matrix_A Matrix_B Shared_tips Unweighted_RF Max_RF',rf)
for f in ['Kinase','Cytidylyltransferase','Phosphotransferase']:print(f,Counter(r[3] for r in rf if r[0].startswith(f)))
print(*[r for r in focus if ' | ' in r[1] or 'SELENOI' in r[1]],sep='\n')
ink='#183248';teal='#007565';blue='#3253A0';gray='#556777'
fig,axs=plt.subplots(3,1,figsize=(8.2,11.3))
fig.subplots_adjust(left=.048,right=.989,top=.966,bottom=.064,hspace=.20)
for ix,(ax,n,heading) in enumerate(zip(axs,['Kinase_Full_70','Cytidylyltransferase_Primary_70','Phosphotransferase_Full_70'],['Kinases','Cytidylyltransferases','Phosphotransferases'])):
 ax.axis('off');ax.set_xlim(-.1,12.6);ax.set_ylim(10.6,-1.6)
 ax.text(0,-1.06,'ABC'[ix]+'    '+heading,color=ink,fontsize=12,weight='bold')
 ax.text(12.38,-1.06,('Primary domain' if ix==1 else 'Full alignment')+'   /   '+str([335,126,380][ix])+' sites   /   '+models[n],ha='right',fontsize=9,color=gray)
 ax.plot([0,12.38],[-.77,-.77],color='#B9CED0',lw=.7)
 def height(t):return 0 if not t[1] else 1+max(map(height,t[1]))
 scale=7.12/height(trees[n]);tips=iter(range(11))
 def draw(t):
  lab,ch,_,s=t;x=7.12-scale*height(t)
  if not ch:
   y=next(tips);r=meta[lab];sp=r['Species'].split();sp=sp[0][0]+'. '+sp[1]
   cand=lab.startswith('MP');ctrl=lab.startswith('CTRL');color=teal if cand else blue if ctrl else ink
   tag=lab.split('_')[0] if cand else r['Reported_gene'] if ctrl else 'R'+lab[-4:]
   ax.scatter([x],[y],s=14 if cand else 9,c=color,marker='D' if cand else 'o',zorder=3)
   ax.text(x+.15,y,tag,va='center',color=color,fontsize=8.4,weight='bold' if cand or ctrl else 'normal')
   ax.text(x+2.01,y,sp,va='center',color=color,fontsize=8.3,style='italic')
  else:
   ys=[]
   for child in ch:
    xx,yy=draw(child);ys.append(yy)
    ax.plot([x,xx],[yy,yy],color=gray,lw=.85)
    if child[1]:
     l=child[0];ok=strong(l)
     ax.text((x+xx)/2,yy,l,ha='center',va='center',fontsize=7.05,color=ink if ok else gray,weight='bold' if ok else 'normal',bbox=dict(fc='white',ec='none',pad=.55))
   y=(min(ys)+max(ys))/2;ax.plot([x,x],[min(ys),max(ys)],color=gray,lw=.85)
  return x,y
 draw(trees[n])
fig.text(.055,.035,'Candidate',color=teal,weight='bold',fontsize=9);fig.text(.17,.035,'Human control',color=blue,weight='bold',fontsize=9)
fig.text(.345,.035,'R = insect reference      •      SH-aLRT / UFBoot (%)      •      Bold ≥80 / ≥95',color=ink,fontsize=8.4)
fig.text(.055,.015,'Unrooted topologies shown with arbitrary orientation. Branch lengths are schematic. All panels use 70% occupancy.',fontsize=8,color=gray)
fig.savefig('Primary_trees.svg');fig.savefig('Primary_trees.png',dpi=450);fig.savefig('../preview.png',dpi=108)
