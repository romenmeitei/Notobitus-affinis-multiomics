from pathlib import Path
import pandas as pd,numpy as np
D=Path(__file__).resolve().parent
def load(n):return pd.read_csv(D/'inputs'/(n+'.tsv'),sep='\t')
def save(t,n):t.to_csv(D/(n+'.tsv'),index=False,sep='\t',float_format='%.9g')
A=load('areas').set_index('Feature');P=load('signals').set_index('Feature')
ids=['POS_A_F'+i for i in ['0006','0041','0796','0651']];c,g,l,m=ids
assert A.index.is_unique and len(A)==1240 and A.flag.sum()==14 and not A.loc[ids].flag.any()
assert P.loc[ids].Group.nunique()==4 and np.allclose(A.loc[ids].Area,P.loc[ids].Area)
T=A.Area.sum();assert abs(T-3686840.981843)<1e-6
V=load('all_features').set_index('Feature');H=load('stress').set_index('Feature')
E=P.loc[ids,['Name','Group','Area','Background','Rank_retained']].join(V[['Passing_keys','Cosine','Winner_key','Remaining_cosine','Still_pass','SIRIUS_top_key']]).join(H[['Loss_pct_remove_apex']])
E.loc[c,'Name']='Choline-like';E['pct']=E.Area/T*100
save(E.reset_index(),'evidence')
R=[];num=A.loc[ids].Area.sum()
for label,sel in [('Historical four',ids),('Exclude 104',ids[1:]),('GPC and LPC 18:1',[g,l]),('GPC only',[g]),('Both LPCs',[l,m]),('LPC 18:1 only',[l])]:
 s=A.loc[sel].Area.sum()
 for basis,den in [('fixed',T),('remove flagged',A.loc[A.flag==0].Area.sum()),('drop 104 from inventory',T-A.loc[c].Area)]:
  if basis.startswith('drop') and c in sel:continue
  R.append([label,basis,','.join(sel),s,den,100*s/den,100*s/num,int(c in sel)])
R=pd.DataFrame(R,columns='scenario basis included area denominator percent percent_of_four priority_nodes_of_8'.split())
save(R,'scenarios');print(R.iloc[:,[0,1,5,6]].to_string(index=False))
print('GPC fraction',A.loc[g].Area/A.loc[ids[1:]].Area.sum())
G=load('Step43');assert set(G.Species)=={'Leptoglossus phyllopus'} and G.Locus_ID.nunique()==7
print(G[['Reference_comparisons','Supported_comparisons','Unresolved_comparisons']].sum())
path=load('pathway');nodes=set(path.Substrate)|set(path.Product);assert len(nodes)==8
assert set(path.Leptoglossus_candidate.str.split(', ').explode())==set(G.Candidate_ID.str.split('_').str[0])
save(pd.DataFrame([[i,'POS_A_F0006 (conditional)' if i=='Choline' else 'none','none'] for i in sorted(nodes)],columns=['Step50_node','historical_priority','after_exclusion']),'node_audit')
J=load('placements');K=load('support')
for col in ['ETNK | CHK','PCYT2 | PCYT1']:print(col,J[J.Test==col]['SH_aLRT/UFBoot'].value_counts())
print(K.MP27_SELENOI_R123.value_counts())
W=load('same_scan');print(W.groupby('Feature').Pass2.agg(['size','sum']))
B=load('passing');assert len(B[B.local])==6 and np.allclose(B[B.local].precursor,258.110443)
import matplotlib.pyplot as plt
navy='#16344a';teal='#007869';orange='#b65016';blue='#4a78b4';grey='#657689'
plt.rcParams.update({'svg.fonttype':'none','text.color':navy,'axes.labelcolor':navy,'font.size':10})
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.3),gridspec_kw={'width_ratios':[1.12,1]})
fig.subplots_adjust(left=.17,right=.97,top=.71,bottom=.24,wspace=.21)
fig.text(.035,.915,'Sensitivity to exclusion of the choline-like feature',size=17,weight='bold')
fig.text(.035,.81,'A    Positive-ion signal in $Notobitus$ $affinis$',weight='bold',size=12)
fig.text(.64,.81,'B    Candidates in $Leptoglossus$ $phyllopus$',weight='bold',size=12)
r=R[R.basis=='fixed'];yy=np.arange(len(r));left=np.zeros(len(r))
for i,col,lab in [(g,teal,'GPC'),(l,blue,'LPC 18:1'),(m,navy,'LPC 16:1'),(c,orange,'m/z 104')]:
 widths=r.included.str.contains(i).to_numpy()*E.loc[i,'pct']
 a.barh(yy,widths,left=left,height=.6,color=col,label=lab);left+=widths
for j,v in enumerate(left):a.text(v+.05,j,f'{v:.3f}%',va='center',weight='bold' if j==1 else 'normal')
a.set_yticks(yy,['Original four','Without m/z 104','GPC + LPC 18:1','GPC alone','Both LPCs','LPC 18:1 alone'])
a.get_yticklabels()[1].set_weight('bold')
a.set_xlim(0,2.98);a.invert_yaxis();a.spines[['left','right','top']].set_visible(False);a.tick_params(axis='y',length=0)
a.set_xlabel('Share of retained positive-ion area (%)')
a.legend(loc='lower right',frameon=False,fontsize=9)
b.axis('off')
for x,lab in zip([0,.39,.72],['Family','Choline arm','Ethanolamine arm']):b.text(x,1,lab,transform=b.transAxes,size=9,weight='bold')
for j,lab in enumerate(['Kinase','Cytidylyltransferase','Phosphotransferase']):
 y=.86-j*.21;b.axhline(y+.065,color='#cbd6db',lw=.8)
 b.text(0,y-.04,lab,transform=b.transAxes,size=9)
 for x,branch in zip([.39,.72],['Choline','Ethanolamine']):
  val=path[(path.Branch==branch)&(path.Step==j+1)].Leptoglossus_candidate.iloc[0]
  b.text(x,y-.04,val.replace(', ', '\n'),transform=b.transAxes,size=9,va='center',weight='bold',color=navy if j<2 else grey)
b.axhline(.30,color='#cbd6db',lw=.8)
b.text(0,.14,'Terminal assignments remain provisional.\nCandidate placement does not establish activity.',transform=b.transAxes,fontsize=9,linespacing=1.5)
fig.text(.035,.07,'A   All scenarios use the same 1,240-feature denominator. GPC = glycerophosphocholine. LPC = lysophosphatidylcholine.',size=9)
fig.text(.035,.025,'B   Comparative assembly GCA_041002905.1. The seven protein candidates belong to a different species from the analyzed extract.',size=9)
for ext in ['svg','png']:fig.savefig(D/('Step57.'+ext),dpi=320)
