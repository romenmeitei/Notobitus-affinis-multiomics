from pathlib import Path
import pandas as pd,numpy as np
D=Path(__file__).resolve().parent;I=D/'input'
def read(n):return pd.read_csv(I/(n+'.tsv'),sep='\t')
def tab(n):return read(n).set_index('Feature',verify_integrity=True)
x=tab('inventory');s=tab('spectral');d=tab('decisions');p=tab('signals')
assert len(x)==1780 and len(s)==222 and len(p)==16 and set(s.index)==set(x.index[x.spectral_review!='No query']) and set(d.index)==set(x.index)
assert np.allclose(x.groupby('Polarity').area_pct.sum(),100) and not x.Confirmed_identity.any()
x=x.join(s[['Passing_keys','Winner_key','SIRIUS_top_key','Remaining_cosine','Remaining_pairs','Flags']]).join(d[['Reviewed','Expanded','All_Reviewed','Union_Expanded']])
c=read('competition');c=c[(c.Min_pairs==6)&(c.Rank==1)&(c.Best_cosine>=.7)].set_index('Feature')
assert len(c)==48 and np.allclose(x.loc[c.index].Cosine,c.Best_cosine)
x=x.join(c[['Matches','CE','Weight']])
x['reviewed_size']=x.groupby('Reviewed').Reviewed.transform('size')
x['source_note']=''
def note(ids,txt):
 for k in ids.split():
  idx=('NEG_A_F'+k[1:] if k.startswith('n') else 'POS_A_F'+k)
  assert idx in x.index
  x.loc[idx,'source_note']=txt
note('0006','Possible GPC contribution')
note('n0317 n0362','Shared fragment in solvent and sample')
note('1255 1256 1257 1270 1243 1271','Unresolved 684–689 ion series in both runs')
note('1348 1357','Erucamide-like pair, source unresolved')
note('0933','Oleamide-like signal, source unresolved')
note('1329 1397','Overlapping 538.52 channel with solvent contribution')
note('0941 0947','Possible parent and water-loss pair')
note('0058','Possible adenine-related fragment')
x['background_review']=x.Persistent_blank_signal.eq('YES')|x.flag14|x.Raw_background_category.isin(['Blank_dominant','Low_sample_enrichment'])
x['single_key_concordant']=x.Passing_keys.eq(1)&x.Winner_key.eq(x.SIRIUS_top_key)&x.Winner_key.notna()
x['spectral_screen']=x.single_key_concordant&x.Still_pass.eq(True)
x['shortlist']=x.spectral_screen&~x.background_review&x.source_note.eq('')&x.Flags.isna()&x.All_Reviewed.eq('retained')
x['evidence']=np.select([x.shortlist,x.spectral_screen,x.Cosine.notna(),x.ClassyFire_superclass.notna(),x.index.isin(s.index)],['Concordant candidate','Concordant with caveat','Other primary match','Superclass without primary match','Query without either'],'No query or superclass')
print(x.groupby(['Polarity','evidence']).area_pct.agg(['size','sum']))
assert set(x.index[x.shortlist])==set('POS_A_F0041 POS_A_F0056 NEG_A_F0014 NEG_A_F0053'.split())
seg=pd.concat([pd.read_csv(I/(n+'.csv')) for n in ['positive','negative']])
for k,v in seg.groupby('feature_id'):
 v=v.sort_values('retention_time_min')
 def area(t):
  a=t.exported_intensity.values
  return np.dot(np.diff(t.retention_time_min),(a[:-1]+a[1:])/2)
 assert abs(area(v)/x.loc[k,'Sample_area']-1)<1e-5
 x.loc[k,'apex_loss_pct']=100*(1-area(v.drop(v.exported_intensity.idxmax()))/area(v))
 x.loc[k,'half_max_scans']=(v.exported_intensity>=v.exported_intensity.max()/2).sum()
assert np.allclose(x.loc[tab('stress').index,'apex_loss_pct'],tab('stress').Loss_pct_remove_apex)
print(x.loc[x.shortlist,['Cosine','Remaining_cosine','apex_loss_pct','half_max_scans']].to_string())
x=x.join(p[['XIC_ratio','QC']])
x=x.rename(columns={'report_as':'Previous_label','Priority_publication_confidence':'Previous_confidence'})
names={
'0041':('Putative glycerophosphocholine','One passing key and multiple residual fragments. Count G0001 once.'),
'0056':('Uric acid-like ion (+)','Narrow peak. Keep separate from the negative feature.'),
'n0014':('Uric acid-like ion (−)','Narrow peak. Cross-polarity equivalence unresolved.'),
'n0053':('Putative protocatechuic aldehyde','Concordant candidate. Positional isomers remain possible.'),
'0006':('Choline-like ion','GPC contribution unresolved. Exclude from independent free-choline claims.'),
'0019':('Proline-like feature','Different top predicted connectivity and formula/adduct flag.'),
'0055':('Adenine-like feature','Sensitive to leading ion removal. Distinguish earlier m/z 136 signal.'),
'0059':('Adenine-containing nucleoside candidate','Two keys and loss of match after ion removal. Count G0002 once.'),
'0069':('Leucine/isoleucine-like feature','Three passing keys. Isomer unresolved.'),
'0086':('Phenylalanine-like feature','Fifteen passing keys and formula/adduct flag.'),
'0629':('Tentative LPE 16:1','Unkeyed match. Classifiers disagree.'),
'0651':('Tentative LPC 16:1','Unkeyed match. Avoid double counting G0004.'),
'0796':('Tentative LPC 18:1','Top structure differs. No double-bond or positional assignment.'),
'0947':('Tentative MAG 16:0','Two keys. F0941 is a possible water-loss ion.'),
'n0003':('Taurine hypothesis','No primary library match.'),
'n0198':('Tentative LPE 18:1','No primary library match. Formula/adduct flag and classifier disagreement.')}
for k,v in names.items():x.loc['NEG_A_F'+k[1:] if k.startswith('n') else 'POS_A_F'+k,['Suggested_label','Interpretation']]=v
assert set(x.index[x.Suggested_label.notna()])==set(p.index)
def save(t,name):t.to_csv(D/(name+'.tsv'),sep='\t',index=False,float_format='%.10g')
pr=x.loc[p.index].sort_values(['shortlist','Polarity','Sample_area'],ascending=[False,False,False])
cols='Suggested_label Interpretation evidence Aligned_mz Aligned_RT_min area_pct Cosine Matches Passing_keys Remaining_cosine Still_pass half_max_scans apex_loss_pct Raw_background_category XIC_ratio Provisional_group_ID Previous_label Previous_confidence review'.split()
pr=pr[cols].reset_index()
summ=x.groupby(['Polarity','evidence']).agg(features=('Sample_area','size'),area_pct=('area_pct','sum')).reset_index()
full=x[['Suggested_label','Interpretation','evidence']+[i for i in x if i not in ['Suggested_label','Interpretation','evidence']]].reset_index()
for n,t in [('inventory',full),('priority',pr),('summary',summ)]:save(t,n)
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter as col
wb=Workbook();wb.remove(wb.active)
guide=pd.DataFrame([
('Scope','One Notobitus affinis powder extract with solvent comparisons. Positive and negative areas have separate denominators.'),
('Main finding','Four features carry three candidate names. Two uric-acid-like signals have different retention times. No identity was confirmed with an authentic standard.'),
('Priority','Suggested labels and limits for all 16 prior priorities. Previous confidence is retained for traceability. Blank suggested labels elsewhere mean no specific name was assigned in this review.'),
('Concordant candidate','One passing connectivity key matching the leading predicted structure, a retained match after removal of the leading ion, and no specified exclusion. This is an exploratory review rule.'),
('Concordant with caveat','Same spectral screen, with a background or source concern. Includes the choline-like signal and two amide candidates.'),
('Other primary match','A library score of at least 0.70 and six matched ions, without full key agreement or robustness.'),
('Remaining groups','No primary match. Group first by availability of a ClassyFire superclass at probability ≥0.70 and then by query availability.'),
('Area metrics','area_pct uses a 0–100 scale per polarity. apex_loss_pct measures sensitivity to removal of one peak maximum. It is not an uncertainty interval.'),
('Blank fields','Unavailable or inapplicable values are empty. Missing blank ratios are not evidence of chemical absence. XIC ratios come from the archived analysis.'),
('Identity limits','Connectivity ignores stereochemistry. Prediction and library scores can share spectral information. Do not treat agreement as independent confirmation.'),
('Grouping','Reviewed and Expanded contain group identifiers. Only the reviewed largest-area rule affects the shortlist. Expanded grouping is exploratory.'),
('Amide review','The five-feature exclusion changes the leading superclass. See Sensitivity. The test does not establish contamination.'),
('Reproduction','Step63.zip includes the analysis, full TSV files, input evidence and rule definitions. All tabs have filters.')],columns=['Topic','Reading guide'])
def sheet(name,title,t):
 ws=wb.create_sheet(name);ws.sheet_view.showGridLines=False;ws.sheet_properties.pageSetUpPr.fitToPage=True
 ws.sheet_properties.tabColor='008576' if name in ['Read me','Priority'] else '23536A'
 ws.merge_cells(start_row=1,end_row=1,start_column=1,end_column=min(5,len(t.columns)))
 ws['A1']=title;ws['A1'].font=Font(name='Calibri',size=15,bold=True,color='FFFFFF');ws['A1'].fill=PatternFill('solid',fgColor='19364B');ws['A1'].alignment=Alignment(vertical='center')
 ws.row_dimensions[1].height=34;ws.row_dimensions[2].height=35
 ws.freeze_panes='B3';ws.auto_filter.ref='A2:'+col(len(t.columns))+str(len(t)+2)
 for i,k in enumerate(t.columns,1):
  w=max(16,min(43,max(len(k),t[k].astype(str).str.len().max()+2)))
  if k=='Reading guide':w=104
  if k in ['Interpretation','review','source_note']:w=52
  if k in ['Suggested_label','evidence','leader','Topic']:w=36
  ws.column_dimensions[col(i)].width=float(w)
  h=ws.cell(2,i,k.replace('_',' '));h.fill=PatternFill('solid',fgColor='00796D');h.font=Font(color='FFFFFF',bold=True);h.alignment=Alignment(wrap_text=True,vertical='center')
 for j,row in enumerate(t.itertuples(index=False,name=None),3):
  ws.row_dimensions[j].height=50 if name in ('Read me','Priority') else 32 if name!='Inventory' else 30
  for i,v in enumerate(row,1):
   if pd.isna(v):continue
   c=ws.cell(j,i,v);c.alignment=Alignment(vertical='center',wrap_text=isinstance(v,str))
   if j%2==1:c.fill=PatternFill('solid',fgColor='EDF5F6')
   if i==1:c.font=Font(color='153953',bold=True)
   if isinstance(v,float):c.number_format='0.000000' if 'mz' in t.columns[i-1] else '0.0000'
   if v=='Concordant candidate':c.fill=PatternFill('solid',fgColor='BCE6DB')
   if v=='Concordant with caveat':c.fill=PatternFill('solid',fgColor='FBE2C6')
sheet('Read me','Notobitus affinis   /   Step 63   •   Evidence review',guide)
sheet('Priority','Reporting decisions   /   16 priority features',pr)
sheet('Summary','Evidence by ion mode',summ)
sheet('Sensitivity','Effect of five exclusions on positive-ion area',read('sensitivity'))
sheet('Amides','Solvent and extract   /   28 predicted fatty amides',read('audit'))
sheet('Inventory','Full inventory   /   1,780 ion features',full)
out=D/'Step63.xlsx';wb.save(out)
reader=load_workbook(out,read_only=True)
assert reader['Inventory'].max_row==1782 and reader['Priority'].max_row==18
reader.close()
