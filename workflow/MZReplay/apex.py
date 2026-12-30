"""Independent centroid lookup, not feature detection. Run with the project root as argument."""
import base64,hashlib,sys,csv,json,struct,bisect,zlib,math
from xml.etree import ElementTree as ET
from pathlib import Path,PureWindowsPath
D=Path(__file__).resolve().parent
def read(p):
    for _,e in ET.iterparse(p):
        if not e.tag.endswith('}spectrum'):continue
        if e.find('{*}cvParam[@accession="MS:1000511"]').get('value')=='1':
            t=e.find('.//{*}cvParam[@accession="MS:1000016"]')
            time=float(t.get('value'))*{'minute':1,'second':1/60}[t.get('unitName')]
            a={}
            for b in e.findall('.//{*}binaryDataArray'):
                codes={v.get('accession') for v in b.findall('{*}cvParam')}
                raw=base64.b64decode(b.findtext('{*}binary') or '')
                if 'MS:1000574' in codes and raw:raw=zlib.decompress(raw)
                fmt='f' if 'MS:1000521' in codes else 'd'
                a['x' if 'MS:1000514' in codes else 'y']=struct.unpack('<'+e.get('defaultArrayLength')+fmt,raw)
            yield time,a['x'],a['y']
        e.clear()
def run(root,out,fixed=False):
    with (D/'retained.csv').open() as f:rows=list(csv.DictReader(f))
    with out.open('x',newline='') as f:
        w=csv.writer(f);w.writerow('id role rt_min scan_min target_mz observed_mz ppm target_height observed_height pass'.split())
        for role,r in json.loads((D/'expected.json').read_text()).items():
            p=root.joinpath(*PureWindowsPath(r['file']).parts)
            with p.open('rb') as g:
                if hashlib.file_digest(g,'sha256').hexdigest()!=r['sha256']:raise ValueError(role)
            scans=list(read(p));assert len(scans)==r['MS1_scans']
            label=role.split('_')[1].title();hits=[]
            for v in rows:
                if not v['Stable_Feature_ID'].startswith(role[:3]) or v[label+'_state']!='DETECTED':continue
                t,m,h=[float(v[label+'_'+k]) for k in ['rt','mz','height']]
                ts,x,y=min(scans,key=lambda a:abs(a[0]-t))
                tol=.005 if fixed else max(.002,m*5e-6)
                lo,hi=bisect.bisect_left(x,m-tol),bisect.bisect_right(x,m+tol)
                j=min(range(lo,hi),key=lambda k:abs(y[k]-h),default=None)
                ok=j is not None and abs(ts-t)<=1e-5 and math.isclose(y[j],h,rel_tol=1e-5)
                hits.append(ok);w.writerow([v['Stable_Feature_ID'],role,t,ts,m,x[j] if j!=None else '',1e6*(x[j]/m-1) if j!=None else '',h,y[j] if j!=None else '',ok])
            print(role,sum(hits),len(hits),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),"--fixed" in sys.argv)
