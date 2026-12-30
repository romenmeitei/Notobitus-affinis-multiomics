"""Compare reported local digests to the source manifest recovered from four mzML headers."""
from pathlib import Path
import csv,io,re,sys,zipfile
D=Path(__file__).resolve().parent

def index(text,field):
    out={}
    for row in csv.DictReader(io.StringIO(text),delimiter='\t'):
        key=(row['role'],row['folder'],row[field])
        if key in out:raise ValueError(f'Duplicate {key}')
        out[key]=row
    return out

def check(text):
    ref=index((D/'vendor.tsv').read_text(),'relative_path')
    obs=index(text,'file')
    if len(ref)!=96 or obs.keys()!=ref.keys():raise ValueError('Source file list differs')
    for k,a in obs.items():
        h=ref[k]['SHA1']
        if not (a['status']=='MATCH' and re.fullmatch('[a-f0-9]{40}',h) and a['expected_SHA1']==a['actual_SHA1']==h and re.fullmatch('[a-f0-9]{64}',a['SHA256']) and int(a['bytes'])>=0):
            raise ValueError(f'Failed {k}')
    for mode in ['POS','NEG']:
        groups=[{k[2]:v for k,v in obs.items() if k[0]==mode+'_'+kind} for kind in ['sample','blank']]
        s,b=groups
        if len(s)!=24 or b.keys()!=s.keys():raise ValueError(mode)
        for f in ['AcqMethod.xml','MSScan.bin','MSProfile.bin','MSPeak.bin']:
            n='AcqData/'+f
            same=s[n]['SHA256']==b[n]['SHA256']
            if same!=(f=='AcqMethod.xml'):raise ValueError(f'Review {mode} {f}')
        print(mode,'24 sample + 24 blank records verified. Matching method XML and distinct acquisition binaries.')
    print('PASS',len(obs),'records,',sum(int(r['bytes']) for r in obs.values()),'reported bytes')
    return obs
if __name__=='__main__':
    if len(sys.argv)==1:check((D/'source_check.tsv').read_text())
    else:
        with zipfile.ZipFile(sys.argv[1]) as z:current=check(z.read('source_check.tsv').decode())
        baseline=index((D/'source_check.tsv').read_text(),'file')
        for k,v in current.items():
            if any(v[f]!=baseline[k][f] for f in ('bytes','SHA256')):raise ValueError(f'Changed {k}')
        print('New report agrees with archived sizes and SHA-256 values.')
