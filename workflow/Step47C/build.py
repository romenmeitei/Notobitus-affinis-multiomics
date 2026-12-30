"""Run python3 build.py /path/to/Step47B_Phylogenetic_Curation.zip in a fresh copy."""
import csv, hashlib, io, sys, zipfile, math
from pathlib import Path
from collections import Counter
z=zipfile.ZipFile(sys.argv[1])
def sha(b):return hashlib.sha256(b).hexdigest()
def check(ok,msg):
    if not ok: raise ValueError(msg)
for line in z.read('PACKAGE_SHA256SUMS.txt').decode().splitlines():
    h,n=line.split('  ',1)
    check(sha(z.read(n))==h,n)
def read(n):
    p,=[k for k in z.namelist() if k.endswith('/'+n)]
    return z.read(p).decode('utf-8-sig')
def rows(n):return list(csv.DictReader(io.StringIO(read(n+'.tsv')),delimiter='\t'))
def idx(n,k):return {r[k]:r for r in rows(n)}
def save(n,header,data):
    with open(n+'.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header.split());w.writerows(data)
def fasta(n):
    d={}
    for rec in read(n+'.faa').split('>')[1:]:
        head,*s=rec.splitlines();k=head.split()[0];check(k not in d,k);d[k]=''.join(s).upper().replace('.','-')
    return d
sel=idx('Representative_Selection','Stable_ID')
gene=idx('Sequence_Gene_Identity','Stable_ID')
grp=idx('Combined_Sequence_Groups','Stable_ID')
ctrl=idx('Functional_Control_Inventory','Returned_accession')
cand=fasta('Representative_Reconciled_Proteins')
panels=['Kinase','Cytidylyltransferase','Phosphotransferase']
keep=set(cand);audit=[];counts=Counter();qc=[];maps=[];pairs=[];seen=set()
Path('inputs').mkdir(exist_ok=True)
for fam in panels:
    full=fasta(fam+'_Full.aln')
    for k,v in full.items():
        seq=v.replace('-','');h=sha(seq.encode());check(k not in seen,k);seen.add(k)
        if k in sel:
            r=sel[k];g=gene[k];a=grp[k];check(h==a['Sequence_SHA256'] and r['Panel']==fam,k)
            sp=g['Species'];status=r['Selection_status'];label=g['Gene_names'];acc=g['Accessions'];flag=r['QC_flags'];group=r['Group_ID']
            if status=='PRIMARY_REPRESENTATIVE':keep.add(k)
            if k=='CHOL_REF_0012':check(ctrl['P54352']['Sequence_SHA256']==h,k)
        elif k.startswith('CTRL_'):
            acc=k[5:];c=ctrl[acc];check(h==c['Sequence_SHA256'],k)
            sp=c['Species'];status='CONTROL';label=c['Expected_gene'];flag=c['QC_flags'];group='';keep.add(k)
        else:
            check(cand[k]==seq,k);sp='Leptoglossus phyllopus';status='CANDIDATE';label=group=flag=acc=''
        audit.append([fam,k,sp,label,group,status,acc,len(seq),flag,h])
        if k in keep: counts[sp,fam]+=1
    core=fam+('_Primary' if fam=='Cytidylyltransferase' else '_Core')
    for panel in [fam+'_Full',core]+(['Cytidylyltransferase_Secondary'] if fam=='Cytidylyltransferase' else []):
        raw=fasta(panel+'.aln'); d={k:s for k,s in raw.items() if k in keep}
        for k,s in d.items():check(s.replace('-','') in full[k].replace('-',''),k)
        if panel.endswith('Secondary'):
            Path('secondary_native.faa').write_text(''.join('>'+k+'\n'+v+'\n' for k,v in d.items()))
            print('secondary only',list(d));continue
        check(set(d)==set(full)&keep,panel)
        if panel==core:
            for k in d:
                if k not in cand:continue
                for j in d:
                    if j in cand:continue
                    ab=[(x,y) for x,y in zip(d[k],d[j]) if '-' not in (x,y)]
                    pairs.append([fam,k,j,len(ab),sum(x==y for x,y in ab),round(100*sum(x==y for x,y in ab)/len(ab),2)])
        for pct,omit in [(70,set()),(80,set())]+([(70,{'CHOL_REF_0066'})] if fam==panels[1] else [(70,{'CHOL_REF_0045','CHOL_REF_0123'})] if fam==panels[2] else []):
            name=panel+'_'+str(pct)+('_reduced' if omit else '')
            data={k:s.replace('U','X') for k,s in d.items() if k not in omit}
            cols=[];pi=0
            for i,col in enumerate(zip(*data.values())):
                a=Counter(c for c in col if c not in '-X')
                if sum(a.values())*100<pct*len(data):continue
                cols.append(i);maps.append([name,len(cols),i+1,sum(a.values()),len(data)])
                pi+=sum(v>=2 for v in a.values())>=2
            out={k:''.join(s[i] for i in cols) for k,s in data.items()}
            check(all(s.strip('-X') for s in out.values()),name)
            Path('inputs/'+name+'.faa').write_text(''.join('>'+k+'\n'+v+'\n' for k,v in out.items()))
            qc.append([name,len(out),len(cols),pi,len(set(out.values())),sum(s.count('X') for s in out.values()),';'.join(sorted(omit))])
check(len(seen)==77 and len(keep)==33 and keep<=seen,'membership')
save('membership','Family ID Species Reported_gene Group Status Accessions Length QC Native_SHA256',audit)
save('species','Species'+' '+' '.join(panels),[[sp]+[counts[sp,f] for f in panels] for sp in sorted(set(s for s,f in counts))])
save('alignment_qc','Matrix N Columns Informative Unique_rows X_count Omitted',qc)
save('columns','Matrix Output_1based Source_1based Standard_residues N',maps)
save('core_identity','Family Candidate Reference Shared_residues Identical Percent',pairs)
