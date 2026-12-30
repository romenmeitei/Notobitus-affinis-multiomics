# Step 54B | Spectral competition in Notobitus affinis

## Results for manuscript development

All 222 query files matched their archived SHA-256 values. The 138 positive and 84 negative features contributed 738 and 497 collision-energy blocks, respectively. Of the 222 features, 172 had a precursor-compatible reference in the archived targeted libraries. The primary screen retained 48 features (21.6% of all queries). Fifteen had a single passing connectivity key, 15 had several and 18 had only unkeyed passing records. The broader diagnostic screen retained 57, including the 48 primary matches. These counts describe features in the supplied query set. They cannot establish the number of distinct metabolites or their concentrations.

| Screen | Positive | Negative |
|---|---:|---:|
| Precursor-compatible |127|45|
| Diagnostic |50|7|
| Primary |46|2|
| Exactly one passing key |13|2|
| Multiple passing keys |15|0|
| Only unkeyed matches |18|0|
| Winning pair still passes after leading ion removal |28|2|

The final row is a separate sensitivity analysis across all 48 winners. It can overlap any key category. A single key can coexist with unkeyed records and does not resolve stereochemistry or exclude alternatives absent from the library.

## Priority interpretations

The following counts track initially passing library records on one fixed query block per feature using raw intensities. Each pair lost its largest matched dot-product contribution, then its largest remaining contribution. Each removal excluded a window of ±0.010 Da around the selected query ion in both spectra. Scores were normalized again and the six-pair and cosine criteria reapplied. Library records can be related and do not represent biological replicates.

| Feature | Working annotation | Block / CE | Original | One removal | Two removals |
|---|---|---|---:|---:|---:|
| POS_A_F0006 | Choline-like | 1 / 20 |2|1|1|
| POS_A_F0041 | Glycerophosphocholine (GPC) | 1 / 20 |37|25|19|
| POS_A_F0796 | LPC 18:1 | 2 / 30 |6|4|0|

- GPC has the broadest residual support among these three in this library. MoNA036714 scored 0.995, 0.976 and 0.962. Reference availability differs among compounds.
- For the choline-like signal, removing m/z 60.08075 and then 58.06495 gave scores of 0.960, 0.991 and 0.953 for GNPS CCMSLIB00008851521. Only 12.04% of cleaned query intensity and 5.07% of reference intensity remained. A rise in cosine reflects renormalization. The earlier mirror reference CCMSLIB00003139061 scored 0.874, 0.285 and 0.104. Report both. The earlier chromatographic audit placed the apices about one scan apart (2.23 s). A GPC-derived contribution to m/z 104 remains possible. Avoid claims of independently resolved free choline, enrichment in the species or pathway flux.
- Keep LPC 18:1 at lipid species level. The matching connectivity ranked third in the prior structure analysis. No reference met both criteria after two removals. This test also penalizes spectra with too few residual pairs.
- Next, compare the m/z 104 and GPC extracted-ion traces scan by scan against solvent and other plausible parent ions. Report any independently resolved component. Coelution alone cannot settle the source of m/z 104.

## Methods and limitations

The archived GNPS and MoNA subsets comprised 24,825 positive and 2,354 negative records. This search was limited to those subsets. The precursor gate yielded 121,125 positive and 11,447 negative block–record comparisons before peak-count filtering. We summed identical m/z values, excluded nonpositive peaks and removed the precursor window. Primary precursor and fragment tolerances used the greater of 0.002 Da and 10 ppm of mean pair mass. Greedy one-to-one matching prioritized largest intensity products. We maximized cosine over blocks, records and two weights (intensity or m/z squared times square root of intensity). Primary matches required at least six pairs and cosine ≥0.70. Diagnostic matches required at least three pairs and the same score with either 0.002 or 0.005 Da fragment floor. The precursor gate was unchanged.

The independent C++ scoring implementation reproduced the Python primary maxima within 1e-7. Across 199 reruns with query intensities permuted within blocks at fixed masses (NumPy seed 54027), the median number passing was 8 of 222 (range 2–13). Choline-like and GPC passed in 5 and 16 reruns respectively. Neither shuffled maximum reached its observed score in any rerun. The permutations retain genuine fragment masses. They assess intensity dependence and cannot calibrate false discovery rates or q-values. No identification confidence upgrades were assigned. For methodological context see https://pmc.ncbi.nlm.nih.gov/articles/PMC10939419/

## Files and reproducibility

Use all_features.tsv as the index. Tier, flags, names and background fields carry forward prior annotations. In competition.tsv filter Min_pairs = 6 AND Best_cosine ≥ 0.70 for primary results. Records are grouped by the first 14 InChIKey characters. UNKEYED pools missing or invalid prefixes. coverage.tsv records precursor eligibility. same_scan.tsv contains the fixed-block tests. fragment_dependence.tsv and ion_removals.tsv refer to eight previously selected figure pairs. priority_review.tsv retains prior review context. null_summary.tsv and shuffles.tsv report the permutation analysis. The SVG is editable.

Extract this package into a clean directory alongside the three original ZIP files listed in Step54/inputs.sha256. Run from that directory on Linux with Python 3, NumPy, Matplotlib and g++. The commands regenerate the tables and plots, replacing the bundled copies. The source archives are external.

```bash
sha256sum -c Step54/inputs.sha256
python Step54/audit.py Step54_queries_qkxzovhd.zip
python Step54/summary.py Step54_queries_qkxzovhd.zip
python Step54/references.py Step54_queries_qkxzovhd.zip
g++ -O3 -shared -fPIC -std=c++17 Step54/perm.cpp -o perm.so
python Step54/nulltest.py Step54_queries_qkxzovhd.zip
python Step54/plot.py
```
