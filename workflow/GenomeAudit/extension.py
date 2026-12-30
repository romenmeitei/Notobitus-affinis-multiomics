from align import *
def prepare(base):
    q=fa(get('Representative_Boundary_Hypotheses.faa'))['MP000027_BOUNDARY']
    data=fa(get('Phosphotransferase_Full.faa'))
    k='MP000027_RECONCILED'
    check(q[16:]==data[k],'boundary relationship')
    data[k]=q
    (base/'extended.faa').write_text(''.join('>'+i+'\n'+s+'\n' for i,s in data.items()))
def mask(base):
    aligned=fa((base/'extended.aln.faa').read_bytes())
    check({k:v.replace('-','') for k,v in aligned.items()}==fa((base/'extended.faa').read_bytes()),'extended input')
    panel=fa((D.parent/'Step47C/inputs/Phosphotransferase_Full_70.faa').read_bytes())
    seq={k:aligned[k].replace('U','X') for k in panel}
    keep=[i for i,col in enumerate(zip(*seq.values())) if sum(x not in '-X' for x in col)>=8]
    out=''.join('>'+k+'\n'+''.join(s[i] for i in keep)+'\n' for k,s in seq.items())
    p=base/'Phosphotransferase_Full_70.faa'
    if base!=D/'extension':p.write_text(out)
    check(p.read_text()==out,p)
if __name__=='__main__':(prepare if sys.argv[1]=='prepare' else mask)(Path(sys.argv[2]))
