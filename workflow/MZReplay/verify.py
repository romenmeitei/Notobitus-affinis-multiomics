"""Verify the submitted export and reconstruct the retained rows from both aligned tables."""
from pathlib import Path
import io, csv, json, hashlib, math, zipfile, sys
D=Path(__file__).resolve().parent
def table(b,sep=','):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter=sep))
def index(rows,key):
    d={r[key]:r for r in rows}
    if len(d)!=len(rows): raise ValueError('Repeated '+key)
    return d
def require(ok,why):
    if not ok:raise ValueError(why)
def verify(path):
    inventory=index(table((D.parent/'Step63/inventory.tsv').read_bytes(),chr(9)),'Feature')
    archived=index(table((D/'retained.csv').read_bytes()),'Stable_Feature_ID')
    require(archived.keys()==inventory.keys(),'reference IDs')
    hist=index(table((D/'historical.csv').read_bytes()),'path')
    output=[]
    with zipfile.ZipFile(path) as z:
        require(not z.testzip() and len(set(z.namelist()))==len(z.namelist()),'ZIP')
        meta=json.loads(z.read('summary.json'))
        records=index(table(z.read('history.csv')),'path')
        require(records.keys()==hist.keys() and all(v['sha256']==hist[n]['sha256'] and v['match']=='True' for n,v in records.items()),'historical fingerprints')
        for m in ['POS','NEG']:
            run=meta[m]
            require(run['exit']==0 and '4.11.15' in run['version_mentions'],m+' execution')
            require(sorted(run['historical_lists'])==sorted(run['fresh_lists']),m+' list membership')
            project=next(r for n,r in hist.items() if n.endswith(m+'_Pilot_A_aligned_gapfilled.mzmine'))
            require(project['sha256']==run['historical']['project_sha256'],m+' project')
            data=z.read(m+'_fresh.csv')
            require(data==z.read(m+'_historical.csv'),m+' exported bytes')
            rows=index(table(data),'id')
            require(len(rows)==run['historical']['rows']==run['fresh']['rows'],m+' rows')
            ref={v['Feature_ID']:v for n,v in archived.items() if n.startswith(m+'_A_')}
            def keep(r,t):
                if r['Sample_state']!='DETECTED':return False
                if r['Blank_state']=='MISSING':return True
                require(r['Blank_state']=='DETECTED' and float(r['Blank_area'])>0,'blank')
                return float(r['Sample_area'])>=t*float(r['Blank_area'])
            selected={t:{i for i,v in rows.items() if keep(v,t)} for t in [3,5,10]}
            require(selected[5]==set(ref),m+' fivefold IDs')
            total=math.fsum(float(rows[i]['Sample_area']) for i in selected[5])
            errors=[]
            for i,v in ref.items():
                for k,x in rows[i].items():
                    if k=='id' or x==v[k]:continue
                    require(math.isclose(float(x),float(v[k]),rel_tol=1e-6,abs_tol=1e-7),m+i+' '+k)
                pct=100*float(rows[i]['Sample_area'])/total
                errors.append(abs(pct-float(inventory[v['Stable_Feature_ID']]['area_pct'])))
            require(max(errors)<1e-6,m+' area percentages')
            output.append(dict(mode=m,rows=len(rows),sample_detected=sum(v['Sample_state']=='DETECTED' for v in rows.values()),retained3=len(selected[3]),retained5=len(selected[5]),retained10=len(selected[10]),max_area_error_pp=max(errors),csv_sha256=hashlib.sha256(data).hexdigest()))
    return output
if __name__=='__main__':
    results=verify(Path(sys.argv[1]) if len(sys.argv)>1 else D/'MZReplay_review.zip')
    print(json.dumps(results,indent=2))
