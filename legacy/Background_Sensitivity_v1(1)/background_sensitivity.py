from pathlib import Path
import zipfile, hashlib, pandas as pd, numpy as np, json
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
z=zipfile.ZipFile(root/'Chemical_Characterization_Review_v1.zip')
assert z.testzip() is None
m=pd.read_csv(z.open('Review_SHA256_Manifest.csv'))
assert len(m)==44
for r in m.itertuples():
 b=z.read(r.Relative_Path); assert len(b)==r.Bytes and hashlib.sha256(b).hexdigest().upper()==r.SHA256
read=lambda n:pd.read_csv(z.open(n.replace('/','\\')))
p=read('chemical_class/Chemical_Class_Feature_Master.csv'); h=read('harmonized_master/Final_1780_Harmonized_Feature_Master.csv'); b=read('positive_annotation/POS_13_Background_Review_Features.csv'); q=read('molecular_inventory/Final_Priority_Biological_Candidates.csv')
assert p.Stable_Feature_ID.is_unique and h.Stable_Feature_ID.is_unique and len(p)==1780
assert np.allclose(p.set_index('Stable_Feature_ID').Sample_area,h.set_index('Stable_Feature_ID').loc[p.Stable_Feature_ID].Sample_area)
ids=set(b.Stable_Feature_ID); extra={'POS_A_F1256'}; assert len(ids)==13 and not ids&extra
p['Review_flag']=np.select([p.Stable_Feature_ID.isin(ids),p.Stable_Feature_ID.isin(extra)],['Previously_flagged','Silicon_formula_review'],'Not_targeted')
assert not set(q.Stable_Feature_ID)&(ids|extra)
out=root/'Background_Sensitivity_v1'; out.mkdir(exist_ok=True)
levels=[c[:-12] for c in p if c.endswith('_probability')]
rows=[]; classes=[]
for pol,g in p.groupby('Profile_polarity'):
 for name,s in [('All_retained',g),('Tier_A',g[g.Curation_tier=='A']),('Tier_A_exclude13',g[(g.Curation_tier=='A')&~g.Stable_Feature_ID.isin(ids)]),('Tier_A_exclude14',g[(g.Curation_tier=='A')&~g.Stable_Feature_ID.isin(ids|extra)])]:
  for level in levels:
   for t in [.5,.7,.9]:
    a=s[s.Classification_status.eq('Rank1_classification_selected')&s[level].notna()&~s[level].astype(str).str.strip().str.lower().isin(['','unknown','nan','n/a','none'])&s[level+'_probability'].ge(t)]
    r=dict(Polarity=pol,Subset=name,Level=level,Threshold=t,Features=len(s),Area=s.Sample_area.sum(),Classified=len(a),Classified_area=a.Sample_area.sum(),Coverage_pct=100*len(a)/len(s),Signal_pct=100*a.Sample_area.sum()/s.Sample_area.sum(),Signal_pct_original=100*a.Sample_area.sum()/g.Sample_area.sum()); rows.append(r)
    for c,k in a.groupby(level): classes.append(dict(Polarity=pol,Subset=name,Level=level,Threshold=t,Class=c,Count=len(k),Count_pct=100*len(k)/len(a),Area=k.Sample_area.sum(),Signal_pct_subset=100*k.Sample_area.sum()/s.Sample_area.sum(),Signal_pct_original=100*k.Sample_area.sum()/g.Sample_area.sum()))
r=pd.DataFrame(rows); c=pd.DataFrame(classes); r.to_csv(out/'Coverage.csv',index=False); c.to_csv(out/'Class_profiles.csv',index=False); p.to_csv(out/'Feature_review_flags.csv',index=False)
f=p[p.Review_flag!='Not_targeted'].merge(h[['Stable_Feature_ID','Aligned_mz','Aligned_RT_min','Raw_XIC_area_ratio','Raw_Blank_Detection_frequency','Recommended_annotation']],on='Stable_Feature_ID',validate='one_to_one'); f['Signal_pct_original']=100*f.Sample_area/p[p.Profile_polarity=='POS'].Sample_area.sum(); f.to_csv(out/'Targeted_review.csv',index=False)
a=r.query("Level=='ClassyFire_superclass' and Threshold==0.7"); print(a.to_string(index=False)); print(f.groupby('Review_flag').Signal_pct_original.sum()); print(c.query("Polarity=='POS' and Level=='ClassyFire_superclass' and Threshold==0.7 and Subset in ['Tier_A','Tier_A_exclude14']").to_string(index=False))
# Reconcile baseline against supplied coverage
old=read('chemical_class/Chemical_Class_Probability_Coverage.csv'); j=r.merge(old,left_on=['Polarity','Subset','Level','Threshold'],right_on=['Polarity','Subset','Classification_level','Probability_threshold']); assert (j.Classified==j.Classified_features).all() and np.allclose(j.Signal_pct,j.Classified_signal_percent_of_subset)
plot=c.query("Polarity=='POS' and Level=='ClassyFire_superclass' and Threshold==0.7 and Subset in ['Tier_A','Tier_A_exclude14']").pivot(index='Class',columns='Subset',values='Signal_pct_original').fillna(0).sort_values('Tier_A'); fig,ax=plt.subplots(figsize=(8,4.8)); plot[['Tier_A','Tier_A_exclude14']].plot.barh(ax=ax); ax.set_xlabel('Peak area (% of original retained positive-ion signal)'); ax.set_ylabel(''); ax.legend(['Original Tier A','Tier A, targeted exclusions']); ax.spines[['top','right']].set_visible(False); fig.tight_layout(); fig.savefig(out/'Superclass_sensitivity.png',dpi=300); fig.savefig(out/'Superclass_sensitivity.tiff',dpi=600); plt.close(fig)
(out/'Audit.json').write_text(json.dumps({'verified_source_files':44,'baseline_rows_reconciled':len(j),'excluded_ids':sorted(ids|extra),'source_modified':False,'thresholds':[.5,.7,.9],'note':'Targeted sensitivity only; not confirmed contaminants. Negative unchanged by positive-only exclusion list.'},indent=2))
