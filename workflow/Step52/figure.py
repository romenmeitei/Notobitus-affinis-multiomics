import matplotlib.pyplot as p,csv
p.rcParams['svg.fonttype']='none'
def read(k):return list(csv.DictReader(open(k+'.tsv'),delimiter='\t'))
s=sorted(read('stress'),key=lambda x:-float(x['Loss_pct_remove_apex']));o=read('coelution')
names=dict(zip([6,19,947,41,69,59,56,55,86,796,651,629],['Choline','Proline','MAG 16:0','GPC','Leu/Ile-like','Nucleoside isomer','Uric acid','Adenine','Phe-like','LPC 18:1','LPC 16:1','LPE 16:1']))
fig,(a,b)=p.subplots(1,2,figsize=(11,5),gridspec_kw={'width_ratios':[1,1.12]})
fig.subplots_adjust(left=.08,right=.97,bottom=.23,top=.8,wspace=.57)
teal='#007565';navy='#163450';rust='#b45225'
for k,c,m in [('Choline',teal,'o'),('GPC',rust,'s')]:
 a.plot([60*float(r['RT_min']) for r in o],[100*float(r[k+'_relative']) for r in o],color=c,label=k,marker=m)
a.legend(frameon=False);a.set_ylabel('Within-feature maximum (%)');a.set_xlabel('Retention time (s)');a.set_ylim(-3,110)
for i,r in enumerate(s):
 x=float(r['Loss_pct_remove_apex']);y=float(r['Loss_pct_trim_endpoints'])
 b.plot([y,x],[i,i],lw=1.8,color='#bbc8ce');b.scatter([x,y],[i,i],s=35,c=[navy,rust],zorder=3)
b.set_yticks(range(12),[names[int(r['Feature'][-4:])] for r in s],fontsize=9);b.invert_yaxis();b.set_xlim(-2,76);b.set_xlabel('Area lost (%)')
for x,h in [(a,'A    Shared sampling times'),(b,'B    Sensitivity to point removal')]:
 x.spines[['top','right']].set_visible(False);x.set_title(h,loc='left',pad=23,weight='bold',color=navy)
for i,(c,t) in enumerate([(navy,'Apex'),(rust,'Both endpoints')]):b.text(.04+.25*i,1.025,'● '+t,transform=b.transAxes,color=c,fontsize=9)
fig.text(.08,.074,'A   Nine shared points from positive-mode feature segments. GPC = glycerophosphocholine.',fontsize=9,color=navy)
fig.text(.08,.032,'B   Each removal is a separate stress test. The areas are recalculated by trapezoidal integration. Labels denote candidate annotations.',fontsize=9,color=navy)
fig.savefig('Sensitivity.svg');fig.savefig('Sensitivity.png',dpi=360);fig.savefig('../s52.png',dpi=87)
