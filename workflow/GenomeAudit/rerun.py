"""Optional fresh external-tool runs. All outputs go to a new directory."""
import argparse,subprocess,shutil
from pathlib import Path
import align,domains,genome,extension,trees
from align import D,read,get,check,csv
def call(args,out):
    with out.open('xb') as stdout,Path(str(out)+'.stderr').open('xb') as stderr:
        subprocess.run(args,stdout=stdout,stderr=stderr,check=True)
def genomic(base,genome_file):
    query=base/'queries.faa'
    query.write_bytes(genome.queries())
    call(['miniprot','-M','3','-t','3','--gff','--trans',genome_file,query],base/'remap.gff')
    genome.audit(base,genome_file)
    chrfile=base/'chr.fa'
    with genome_file.open('rb') as f,genome.mmap.mmap(f.fileno(),0,access=genome.mmap.ACCESS_READ) as m:
        start=m.find(b'>CM082757.1 ')
        end=m.find(b'\n>',start)
        check(0<start<end,'chromosome')
        chrfile.write_bytes(m[start:end+1])
    call(['miniprot','-t','2','--gff','--trans',chrfile,query],base/'chromosome_check.gff')
    genome.chromosome(base)
def realign(base):
    (base/'aln').mkdir()
    opt=['mafft','--amino','--localpair','--maxiterate','1000','--thread','8']
    for r in read('Alignment_Summary'):
        p=r['Alignment_panel']
        seq=base/(p+'.faa')
        seq.write_bytes(get(seq.name))
        call(opt+(['--anysymbol'] if p=='Phosphotransferase_Full' else [])+[seq],base/'aln'/(p+'.aln.faa'))
    align.compare(base)
    ext=base/'extension'
    ext.mkdir()
    extension.prepare(ext)
    call(opt+['--anysymbol',ext/'extended.faa'],ext/'extended.aln.faa')
    extension.mask(ext)
def infer(base):
    models={r['Matrix']:r['BIC_model'] for r in csv.DictReader((D.parent/'Step49/runs.tsv').open(),delimiter='\t')}
    for stage,folder in [('fixed',D.parent/'Step49B/inputs'),('selected',D.parent/'Step47C/inputs'),('sensitivity',base/'matrices'),('extension',base/'extension')]:
        out=base/stage
        out.mkdir(exist_ok=True)
        for f in sorted(folder.glob('*.faa')):
            n=f.stem
            if stage!='fixed' and n not in models:continue
            if stage=='sensitivity' and align.fa(f.read_bytes())==align.fa((D.parent/'Step47C/inputs'/f.name).read_bytes()):continue
            model='LG+G4' if stage=='fixed' else 'MFP' if stage=='selected' else models[n]
            threads='2' if stage in ('fixed','selected') else '1'
            seed='49027' if stage=='fixed' else '47048'
            print(stage,n,flush=True)
            call(['iqtree3','-s',f,'-st','AA','-m',model,'-B','1000','-alrt','1000','-bnni','-T',threads,'-seed',seed,'-pre',out/n],out/(n+'.console'))
    trees.compare_trees(base)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('--assembly',type=Path)
    parser.add_argument('--profiles',type=Path)
    parser.add_argument('--phylogeny',action='store_true')
    parser.add_argument('--frozen-alignments',action='store_true')
    args=parser.parse_args()
    if not any((args.assembly,args.profiles,args.phylogeny)):parser.error('choose at least one analysis')
    base=args.out.resolve()
    base.mkdir()
    if args.assembly:genomic(base,args.assembly)
    if args.profiles:
        domains.search(base,args.profiles)
        domains.verify(base)
    if args.phylogeny:
        if args.frozen_alignments:
            shutil.copytree(D/'aln',base/'aln')
            align.compare(base)
            (base/'extension').mkdir()
            for seq in (D/'extension').glob('*.faa'):shutil.copy(seq,base/'extension')
        else:realign(base)
        infer(base)
