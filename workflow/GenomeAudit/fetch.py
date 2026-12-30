"""Explicit opt-in download to a new directory. No network use during verification."""
from pathlib import Path
import csv,gzip,hashlib,shutil,sys,urllib.request
from genome import genome_sha,D,check
asm='GCA_041002905.1_ihLepPhyl2'
url='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/041/002/905/'+asm+'/'+asm+'_genomic.fna.gz'
def fetch(url,p):
    print('Downloading',url,flush=True)
    with urllib.request.urlopen(url,timeout=180) as resp,p.open('xb') as f:shutil.copyfileobj(resp,f,1024*1024)
if __name__=='__main__':
    if len(sys.argv)!=2:sys.exit('python fetch.py NEW_DIRECTORY')
    out=Path(sys.argv[1])
    out.mkdir()
    fetch(url,out/'genome.gz')
    with gzip.open(out/'genome.gz','rb') as f,(out/'genome.fa').open('xb') as dst:shutil.copyfileobj(f,dst,1024*1024)
    with (out/'genome.fa').open('rb') as f:check(hashlib.file_digest(f,'sha256').hexdigest()==genome_sha,'genome mismatch')
    for r in csv.DictReader((D/'profiles.tsv').open(),delimiter='\t'):
        pf=r['Accession'].split('.')[0]
        p=out/(pf+'.gz')
        fetch('https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/'+pf+'/?annotation=hmm',p)
        check(hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()==r['Uncompressed_SHA256'],'profile changed, retrieve archived '+r['Accession'])
    print('Assembly and four profile hashes verified')
