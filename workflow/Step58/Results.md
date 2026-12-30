# Step 58 | Chemical class coverage in the Notobitus affinis extract

## Suggested Results text

At the archived CANOPUS probability cutoff of 0.70, 167 of 1,780 retained ion features (9.38%) had ClassyFire superclass assignments. The 117 positive-mode assignments represented 9.44% of features and 61.01% of integrated positive-ion area. The 50 negative-mode assignments represented 9.26% of features and 19.65% of integrated negative-ion area. Lipids and lipid-like molecules accounted for the largest assigned positive-mode area (41 features, 27.99% of all positive area). Organic acids and derivatives led the assigned negative-mode area (19 features, 6.44% of all negative area). Unclassified signal accounted for 38.99% and 80.35% of the respective totals.

Of 222 spectral queries, 48 passed the primary library screen. Of these, 47 also had a superclass assignment. Among the 48, 15 had one passing connectivity key, 15 had multiple keys and 18 had only unkeyed matches. Thirty winning pairs passed after removal of the leading ion window. These are overlapping evidence categories. Neither the classifier nor the library screen confirmed a molecular identity.

## Interpretation and sensitivity

The assigned signal is concentrated in a small subset of features. A feature can represent an adduct, an isotope or another signal derived from the same molecule. The two ion modes have different response profiles and denominators. Percentages describe detector area in one extract, without response correction, biological replication or a nutritional interpretation.

- Increasing the cutoff to 0.90 retained 99 positive and 44 negative superclass assignments (55.95% and 16.72% of area). The separately recovered four negative predictions raised baseline negative coverage to 54 features and 20.11% area at 0.70. The primary analysis keeps the historical run for comparability.
- Removing 14 previously flagged positive features reduced classified area coverage to 46.35% and the lipid-like share to 21.77% of the remaining positive signal. Lipids still led assigned positive area. POS_A_F1348 alone contributed 31.49% of the baseline lipid-like area. The flags do not establish contamination.
- Excluding every persistent-blank flag left 779 positive and 322 negative features. Classified area coverage became 55.59% and 45.35%, respectively. This is a severe denominator change. A persistent blank signal can coexist with sample enrichment.
- Removing the ambiguous m/z 104 feature from the positive inventory left 60.37% classified area. The broad profile is less sensitive to this feature than the Step 57 choline-associated subtotal. Keep its source unresolved.

## Annotation review priorities

1. NEG_A_F0317 and NEG_A_F0362 at aligned m/z 134.894645 and 134.894642 occur at 8.500 and 9.133 min and jointly contribute 15.26% of negative area. Both are sample-enriched, persistent in the blank and lack a passing primary match. The pair was selected after inspecting the largest unclassified signals. Check native sample and solvent chromatograms, mass stability and associated fragments before assigning, excluding or merging them.
2. POS_A_F1257 contributes 3.32% of positive area and has no accepted spectral query. Review acquisition coverage before attempting an assignment.
3. POS_A_F0629 and NEG_A_F0198 have tentative LPE labels. NPC predicts glycerophosphoethanolamines, whereas ClassyFire places both under organic acids and derivatives. Retain the discrepancy. The classifiers use related inputs and are not independent confirmations. GPC falls under organic nitrogen compounds in this ClassyFire output. Avoid manually moving it into the lipid subtotal.
4. The 16 priority rows carry historical confidence categories. Apply the review column alongside these labels. Keep choline-like, GPC and LPC statements at the levels described in Step 57. The two species' comparative genomic and chemical data remain separate.

## Methods and package guide

Run **py -3.12 analyze.py** in the extracted directory with NumPy, pandas and Matplotlib. This reproduces the tables and graphics using archived predictions and scores. No model fitting or new spectral search is required.

Inputs are source.csv (Publication_1780_Feature_Evidence), reference.csv (Independent_Class_Primary_Coverage_P070), background.json (previous background sensitivity audit), and spectral.tsv (Step 54B all_features). All 14 baseline combinations of mode and classification level reproduced the archived feature counts and area shares. SHA256SUMS lists the files in this package.

- inventory.tsv reports all features. Each label requires a nonmissing historical rank-one prediction at the indicated level and probability ≥0.70. The adjacent probability can be below threshold even when the displayed label is empty. Unclassified includes unavailable predictions. No probability is assigned to missing predictions.
- coverage.tsv and profiles.tsv report three probability thresholds at four ClassyFire and three NPC levels. Each level is separate. Each area share divides by the total retained area of the corresponding mode and scenario. The scenarios cover all records, exclusion of 14 flagged features, exclusion of persistent blank signals, archived Tier A, omission of POS_A_F0006, and extended superclass recovery. The last applies only to superclass. The 14 exclusions and m/z 104 removal affect positive mode only. NPC pathway labels are chemical taxonomy predictions, not evidence of pathway activity.
- evidence.tsv summarizes overlapping support categories. The primary spectral screen required cosine ≥0.70 and six matched products. Keys use the first 14 InChIKey characters. A single passing key can coexist with unkeyed matches.
- priority.tsv, unclassified_leaders.tsv and mass134.tsv provide targeted review tables. The latter selects negative features within 10 ppm of 134.894645. Step58.svg is editable.

**Figure legend.** A, fractions of feature counts and integrated areas with predicted superclass assignments. B, the six superclasses with the largest maximum area share across polarities. Bars use complete mode-specific totals, including unclassified area. An absent bar indicates no passing assignment for that mode and superclass.
