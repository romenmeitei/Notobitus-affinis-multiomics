# Step 62B | Fatty-amide background review in Notobitus affinis powder

**Decision.** Retain the 28 predicted fatty-amide records in the feature inventory. Flag five influential signals for source or redundancy review. The evidence supports sample enrichment in specific retention windows. Solvent controls alone cannot attribute the signals to the insect, extraction materials or carryover. No compound is confirmed or newly classified as a contaminant.

## Results for manuscript development

In positive mode, 23 of 28 predicted fatty-amide feature windows contained a nonzero solvent centroid within ±10 ppm and ±12 s of the sample feature time. All 28 target masses yielded at least one solvent observation somewhere in the run. The earlier archive counted 24 solvent-positive windows using different boundaries. Target counts include overlapping channels. Eleven local sample and solvent maxima were within 2.24 s, approximately one sampling interval.

| Feature | Sample apex (s) | Local solvent apex (s) | Local area ratio | Common-run area ratio |
|---|---:|---:|---:|---:|
| F1348, erucamide-like |590.145|589.041|180.47|13.01|
| F0933, oleamide-like |507.485|506.265|42.76|4.86|
| F1357, possible dimer of F1348 |590.145|undetected|undefined|256.84|
| F1329, m/z 538.52 |594.614|582.341|0.62|0.60|
| F1397, m/z 538.52 |599.086|589.041|2.09|0.60|

Local maxima are restricted to each predefined feature window. F1329's window includes the rise of the later peak. A restricted maximum cannot establish a new apex. Common-run ratios include distant peaks and background. These are different summaries of the same data. Neither measures concentration.

### Erucamide-like and oleamide-like signals

Across nine mass and time settings, sample-to-solvent ratios ranged from 134.74 to 243.65 for F1348 and 33.79 to 54.41 for F0933. F1348 also had an earlier signal in both runs. The largest solvent maximum was at 533.143 s, 57.002 s before the main sample maximum. In an exploratory window of 522–546 s, the ratio was 0.76. Six matched-energy comparisons near this earlier signal had a median cosine of 0.772. Four met the descriptive screen of six pairs and cosine ≥0.70. The main sample window contained no corresponding solvent MS/MS event. The three solvent MS/MS events were all near 536 s. Comparing those spectra with the main sample peak would compare different retention times.

F0933 had no directly matching solvent precursor selection anywhere in the run. Its MS1 blank signal was present in all ten local solvent scans. The previous spectral audit found 12 passing connectivity keys for F0933. Keep the fatty-amide class designation and avoid specifying oleamide as a unique structure. Local median centroid offsets relative to archived sample masses were −1.46/−1.61 ppm for F1348 and −1.23/−1.57 ppm for F0933 (sample/solvent). These offsets are not independent mass calibration tests.

### Shared m/z 538.52 channel

F1329 and F1397 generate numerically identical full-run 10 ppm traces within each file. Their feature times differ by 15.66 s. The sample shows two local maxima separated by a dip, whereas the earlier region overlaps a prominent solvent signal. Exploratory ratios were 0.53 at 570–588 s and 2.13 at 588–608 s. Nine sample–solvent spectral comparisons within 2.24 s and at equal energy had median cosine 0.993. All nine met the six-pair, 0.70 screen. Count this matched set once, as both feature IDs select the same events. Shared fragments cannot establish that the later sample component has the same identity or source. Do not count this pair as independent chemical identifications or force a merge.

## Consequence for chemical-class claims

Excluding F1348, its possible dimer F1357 and F0933 left lipid-like signals ahead of organic acids and derivatives (18.74% versus 17.40%). Also excluding F1329 and F1397 reversed the ranking (15.30% versus 18.13%). The five records accounted for 14.97% of the original positive area. These post hoc exclusions illustrate leverage. They do not justify discarding every signal found in solvent. Report the original profile and the sensitivity analysis together. Avoid claims of fatty-amide abundance in the species or nutritional superiority.

## Reproducibility

Run **py -3.12 analyze.py Step62_raw_9tb4hgqh.zip** in the extracted directory with the original upload, pandas, NumPy and Matplotlib. The script verifies the export digest, ZIP integrity, target list, MS1 counts, per-scan counts and recorded source hashes against the previous audit. Original mzML files were read on the workstation. The export includes 404 sample and 412 solvent MS1 scans, 279 and 180 selected MS2 scans, and 186,650 and 179,832 local MS1 points. Only one run per material is available.

MS1 intensities were summed at ±5, 10 and 20 ppm of archived sample m/z. Missing centroids were zero. Area used linear endpoint interpolation and trapezoidal integration in seconds, with ±6, 12 and 18 s around sample feature times and no smoothing, baseline subtraction or time alignment. Common-run windows span the shared recorded time range. Ratios with zero blank area are undefined. Median mass offsets use the strongest in-window centroid per scan. Off-window summaries exclude ±18 s.

MS/MS comparisons pair selected precursors within ±10 ppm of the target at the same recorded energy. Peaks below the nominal precursor minus 1 Da were greedily matched one-to-one in descending intensity-product order using the larger of 10 ppm and 0.002 Da, followed by raw-intensity cosine normalization. The gap limit of 2.24 s was used for descriptive near-time comparisons. Pairs may reuse spectra. No false discovery rates or independent replicate statistics are inferred.

audit.tsv contains all 28 records. windows.tsv uses zero half-width to denote common-run integration. sample_traces.tsv and blank_traces.tsv contain 10 ppm traces. events.tsv and matched_energy.tsv include repeated IDs where mass windows overlap. Use role and spectrum index to deduplicate. sensitivity.tsv recalculates areas from the full inventory and original historical ClassyFire labels at probability ≥0.70. run.log holds additional checks. The figure is available in PNG and editable SVG.

The most informative additional controls would be a complete process blank carried through the same extraction and materials, an injection-order record, and solvent runs before and after the sample. Without these controls the original source remains unresolved.
