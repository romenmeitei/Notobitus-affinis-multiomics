"""Compare supported unrooted Newick splits on identical tips."""
from align import *
import re,tarfile
def parse(t):
    tok=iter(re.findall(r'[(),:;]|[^(),:;\s]+',t))
    edges=[]
    def node():
        label=next(tok)
        if label=='(':
            leaves=set()
            while True:
                child=node()
                check(not child&leaves,'duplicate tip')
                leaves.update(child)
                sep=next(tok)
                if sep==')':break
                check(sep==',',sep)
            lab=next(tok)
            if lab==';':return leaves
            a,b=map(float,lab.split('/'))
            edges.append((frozenset(leaves),(a,b)))
        else:leaves={label}
        check(next(tok)==':','branch length')
        float(next(tok))
        return leaves
    tips=frozenset(node())
    splits={frozenset((x,tips-x)):sup for x,sup in edges}
    check(len(splits)==len(tips)-3 and next(tok,None)==None,'binary tree')
    return tips,splits
def info(s):
    return [re.search(re.escape(k)+r'\s+(\S+)',s).group(1) for k in ('Model of substitution:','Log-likelihood of the tree:')]
def support(pair):
    return '/'.join('%g'%v for v in pair) if pair else 'absent'
def compare_trees(base):
    runs,groups=[],[]
    tests=list(csv.DictReader((D.parent/'Step49/placements.tsv').open(),delimiter='\t'))
    for stage,pattern in [('selected','Step48*'),('fixed','Step49B*'),('sensitivity','Step48*'),('extension','Step48*')]:
        with tarfile.open(next((D.parents[1]/'inputs').glob(pattern))) as z:
            archives={k.name:z.extractfile(k).read().decode() for k in z if k.name.endswith(('.treefile','.iqtree'))}
            names=sorted(Path(n).stem for n in z.getnames() if n.endswith('.treefile'))
            if stage=='extension':names=['Phosphotransferase_Full_70']
            if stage=='sensitivity':
                names=[r['Panel'] for r in csv.DictReader((base/'matrices.tsv').open(),delimiter='\t') if r['Identical']=='False' and r['Panel'] in names]
            for n in names:
                def old(ext):return archives['./'+n+ext]
                path=base/stage/n
                data=path.with_suffix('.treefile').read_bytes()
                a,x=parse(old('.treefile'))
                b,y=parse(data.decode())
                panel=(D.parent/('Step49B' if stage=='fixed' else 'Step47C')/'inputs'/f'{n}.faa')
                if stage=='extension':panel=base/'extension'/f'{n}.faa'
                if stage=='sensitivity':panel=base/('sensitivity' if base==D else 'matrices')/f'{n}.faa'
                seq=fa(panel.read_bytes())
                sites=len(next(iter(seq.values())))
                check(a==b==set(seq),n)
                report=path.with_suffix('.iqtree').read_text()
                check(f'{len(seq)} sequences with {sites} amino-acid sites' in report,n)
                m1,l1=info(old('.iqtree'))
                m2,l2=info(path.with_suffix('.iqtree').read_text())
                common=x.keys()&y.keys()
                delta=[round(abs(x[k][i]-y[k][i]),3) for k in common for i in range(2)]
                runs.append([stage,n,len(a),m1,m2,l1,l2,len(x.keys()^y.keys()),len(common),max(delta[::2],default=''),max(delta[1::2],default=''),old('.treefile').encode()==data,sha(data),sites,sha(panel.read_bytes())])
                for r in tests:
                    if r['Matrix']!=('Phosphotransferase_Full_70' if stage=='fixed' else n):continue
                    tips=frozenset(r['Side_A'].split(','))
                    check(tips<=a,tips)
                    key=frozenset((tips,a-tips))
                    def meets(v):return bool(v and v[0]>=80 and v[1]>=95)
                    groups.append([stage,n,r['Test'],support(x.get(key)),support(y.get(key)),meets(x.get(key)),meets(y.get(key))])
    save(base,'tree_comparison','Analysis Matrix Tips Old_model Fresh_model Old_logL Fresh_logL RF Shared_splits Max_SH_change Max_UFBoot_change Identical_treefile Fresh_SHA256 Sites Matrix_SHA256',runs)
    save(base,'placements','Analysis Matrix Group Archived Fresh Archived_pass Fresh_pass',groups)
    print('Trees',Counter(r[0] for r in runs),'RF',Counter((r[0],r[7]) for r in runs))
if __name__=='__main__':compare_trees(D if len(sys.argv)==1 or sys.argv[1]=='--write' else Path(sys.argv[1]).resolve())
