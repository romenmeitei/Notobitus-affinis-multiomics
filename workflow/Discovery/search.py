"""Independent cross-species search. No candidate sequence or coordinate is used for mapping."""
from pathlib import Path
import sys,zipfile,hashlib,subprocess,csv
D=Path(__file__).resolve().parent
panels={'Kinase':['CHK','CHK_ETNK_UNRESOLVED','ETNK_COMPARATOR'],
        'Cytidylyltransferase':['PCYT1','PCYT2_COMPARATOR'],'Phosphotransferase':['CHPT_CEPT']}
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def panel():
    with zipfile.ZipFile(D.parents[1]/'inputs/Step47B_Phylogenetic_Curation.zip') as z:
        def read(name):
            path,=[n for n in z.namelist() if n.endswith('/'+name)]
            return z.read(path).decode('utf-8-sig')
        meta=list(csv.DictReader(read('Combined_Accession_Provenance.tsv').splitlines(),delimiter='\t'))
        refs={}
        for fam,names in panels.items():
            for name in names:
                for rec in read('Family_Panels/'+name+'.faa').split('>')[1:]:
                    header,*lines=rec.splitlines()
                    q=header.split()[0]
                    seq=''.join(lines)
                    rows=[r for r in meta if r['Stable_ID']==q]
                    if not rows or any('leptoglossus' in r['Species'].lower() or r['Sequence_SHA256']!=hashlib.sha256(seq.encode()).hexdigest() for r in rows):raise ValueError(q)
                    if q in refs and refs[q]!=(fam,seq):raise ValueError('duplicate '+q)
                    refs[q]=(fam,seq)
        return refs
if __name__=='__main__':
    genome,out=map(Path,sys.argv[1:])
    if sha(genome)!='4abe304b8cc616f148e64d00657dd3c174272a048a8dc8de04bc2a76352694e4':raise ValueError('assembly checksum')
    if subprocess.check_output(['miniprot','--version']).strip()!=b'0.18-r281':raise ValueError('miniprot version')
    refs=panel()
    out.mkdir()
    q=out/'queries.faa'
    q.write_text(''.join(f'>{k}\n{s}\n' for k,(f,s) in refs.items()))
    print(len(refs),sha(q),flush=True)
    # Keep contigs intact. Miniprot ranks are local to each batch.
    import tempfile
    with tempfile.TemporaryDirectory(dir=out) as tmp,(out/'all.gff').open('w') as g:
        part=Path(tmp)/'batch.fa'
        def process():
            subprocess.run(['miniprot','-t','3','--gff',part,q],stdout=g,check=True)
        size=count=0
        with genome.open('rb') as src:
            dst=part.open('wb')
            for line in src:
                if line.startswith(b'>'):
                    if size>=140000000:
                        dst.close()
                        process()
                        dst=part.open('wb')
                        size=0
                    count+=1
                else:size+=len(line.strip())
                dst.write(line)
            dst.close()
            process()
        print(count,'contigs')
