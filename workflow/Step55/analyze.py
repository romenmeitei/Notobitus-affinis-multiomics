from pathlib import Path
import hashlib,zipfile,sys,io,csv
import numpy as np
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='ae34d8303f7f4b373c528b5316a167a5e5f77b56ba86d4a233994cb7ed006618'
z=zipfile.ZipFile(p)
assert z.testzip() is None
def save(name,rows):
 with (out/(name+'.tsv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def read(n):
 a=list(csv.DictReader(io.TextIOWrapper(z.open(n+'_MS1.tsv')),delimiter='\t'))
 assert len(a)==len(set((i['Index'],i['ppm'],i['Target']) for i in a))
 return a
S,B=map(read,['Rojen_powder_MS2','Solvent_MS2'])
def extract(a,tol,kind):
 d={}
 for t in ['choline','GPC','GPC_Na','headgroup184','LPC16_1','LPC18_1']:
  rows=[i for i in a if i['ppm']==str(tol) and i['Target']==t]
  x=np.array([float(i['RT_min'])*60 for i in rows])
  assert len(x)==(404 if a is S else 412) and np.all(np.diff(x)>0)
  if d:assert np.array_equal(d['sec'],x)
  d['sec']=x;d['index']=np.array([int(i['Index']) for i in rows])
  d[t]=np.array([float(i[kind+'_intensity']) for i in rows])
 return d
def area(t,y):
 return np.sum(np.diff(t)*(y[:-1]+y[1:])/2)
def cut(d,key,l,r):
 t=d['sec'];u=np.r_[l,t[(t>l)&(t<r)],r]
 return u,np.interp(u,t,d[key])
def metrics(t,a,b):
 aa=a/area(t,a);bb=b/area(t,b)
 # Exact overlap of piecewise linear unit-area curves, inserting their crossings.
 h=aa-bb;i=np.where(h[1:]*h[:-1]<0)[0]
 v=np.sort(np.r_[t,t[i]-h[i]*np.diff(t)[i]/np.diff(h)[i]])
 overlap=area(v,np.minimum(np.interp(v,t,aa),np.interp(v,t,bb)))
 def center(y):
  return np.sum(np.diff(t)*((2*t[:-1]+t[1:])*y[:-1]+(t[:-1]+2*t[1:])*y[1:]))/6
 return center(bb)-center(aa),overlap
grid=[];scans=[];loo=[]
for tol in (5,10,20):
 for kind in ['Sum','Max']:
  s,b=[extract(d,tol,kind) for d in [S,B]]
  for label,d in [('sample',s),('solvent',b)]:
   for j in np.where((d['sec']>=18)&(d['sec']<=44))[0]:
    scans.append(dict(file=label,ppm=tol,method=kind,**{k:v[j] for k,v in d.items()}))
  for half in [6,9,12]:
   l,r=31-half,31+half
   t,a=cut(s,'choline',l,r)
   tb,blank=cut(b,'choline',l,r)
   for ref in ['GPC','GPC_Na','headgroup184']:
    _,y=cut(s,ref,l,r)
    lag,ov=metrics(t,a,y)
    i,j=a.argmax(),y.argmax()
    grid.append(dict(ppm=tol,method=kind,half_window_s=half,compare=ref,apex_gap_s=t[j]-t[i],centroid_gap_s=lag,shape_overlap=ov,ratio_at_104_apex=a[i]/y[i],ratio_at_other_apex=a[j]/y[j],ratio_change=(a[i]/y[i])/(a[j]/y[j]),sample104_area_s=area(t,a),blank104_area_s=area(tb,blank),blank_ratio=area(t,a)/area(tb,blank) if blank.any() else 'NA'))
    if (tol,kind,half,ref)==(10,'Sum',9,'GPC'):
     for k in range(1,len(t)-1):
      u,c,g=[np.delete(v,k) for v in (t,a,y)]
      delay,ol=metrics(u,c,g)
      loo.append(dict(omitted_index=s['index'][np.argmin(abs(s['sec']-t[k]))],omitted_s=t[k],apex_gap_s=u[g.argmax()]-u[c.argmax()],centroid_gap_s=delay,shape_overlap=ol))
save('grid',grid);save('scans',scans);save('omit_one',loo)
for ref in ['GPC','GPC_Na','headgroup184']:
 h=[v for v in grid if v['compare']==ref]
 print(h[7])
 for k in ('centroid_gap_s','shape_overlap','ratio_change','blank_ratio'):
  y=[v[k] for v in h if v[k]!='NA'];print(k,min(y),max(y))
s=extract(S,10,'Sum')
navy='#17334a';red='#b54512';green='#00796e'
plt.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':navy,'axes.labelcolor':navy})
fig,(a,c)=plt.subplots(1,2,figsize=(11,4.7),gridspec_kw={'width_ratios':[1.35,1]})
fig.subplots_adjust(left=.08,right=.98,wspace=.29,top=.77,bottom=.24)
fig.text(.04,.9,'Timing of the choline-like signal relative to GPC',weight='bold',size=16)
a.set_title('A    Observed MS1 profiles',loc='left',weight='bold',pad=12)
q=(s['sec']>22)&(s['sec']<40)
for k,col,n,m in [('choline',red,'104.1071','o'),('GPC',green,'258.1104','s'),('GPC_Na',navy,'280.0925','^')]:
 y=s[k][q];a.plot(s['sec'][q],y/y.max()*100,color=col,label=n,marker=m,ms=5,lw=1.7)
a.set(xlabel='Retention time (s)',ylabel='Signal (% of each local maximum)',ylim=(-4,116))
a.legend(title='m/z',frameon=False,loc='upper right',fontsize=9)
c.set_title('B    Effect of omitting one scan',loc='left',weight='bold',pad=12)
c.axhline(1.51818559,ls='--',color=navy,lw=1.2,label='All scans (1.52 s)')
for j,row in enumerate(loo):
 c.plot(j,row['centroid_gap_s'],'o',ms=7,color={122:red,132:green}.get(row['omitted_index'],navy))
c.set(xticks=range(8),xticklabels=[r['omitted_index'] for r in loo],ylim=(0,2.25),xlabel='Omitted spectrum index',ylabel='GPC centroid minus m/z 104 centroid (s)')
c.legend(frameon=False,loc='upper left')
fig.text(.04,.07,'Positive mode, ±10 ppm, 22–40 s. Orange and teal points in B mark omission of the m/z 104 and GPC maxima, respectively.',size=9)
for ext in ['png','svg']:fig.savefig(out/('Step55.'+ext),dpi=320)
