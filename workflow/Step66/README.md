# Step 66 | How much can independent insect datasets establish?

Exploratory secondary analysis • 28 December 2026

## Suggested manuscript text

In a single archived powder extract attributed to *Notobitus affinis*, positive-ion signals at m/z 104.1071 and 258.1104 reached their local maxima 2.231 s apart, corresponding to one MS1 scan interval. At ±10 ppm, the 104 channel also reached its maximum before the 258 channel in six independent honey bee hemolymph control pools (median difference 3.07 s, range 2.04–4.13 s, two to four scan intervals). All six retained this ordering at ±20 ppm, whereas only three retained it at ±5 ppm. Thus, the ordering depends on the extraction window. The powder signal at m/z 104 remains choline-like, with an unresolved contribution from glycerophosphocholine (GPC). 

Use this as a supplementary method comparison. The two organisms, tissues, chromatography and scan intervals differ. Avoid cross-study intensity comparisons. These external samples supply no additional biological replicates of the powder.

## Why the peak order needs qualification

- Step 56B powder traces span the local 16–46 s interval. At the 104 apex the 258 channel still had 38.7% of its local maximum. At the 258 apex the 104 channel retained 30.0%. Adjacent scans do not establish separation.
- In the bee controls the strongest 104 centroid at the ±10 ppm maximum lay 3.83–8.05 ppm below the powder target. For CK_2, CK_3 and CK_6 the narrower ±5 ppm window excludes this centroid. Their full-run maxima move to 107.54–144.58 s. This is a change in which signal the algorithm selects. See apices.tsv and mass_check.tsv.
- The bee 258 traces also show an earlier local maximum near 40.4–40.9 s, before the 104 maximum. This exploratory check used the strongest local maximum between 37 and 42 s after inspecting the figure. Its height was 61–91% of the full-run maximum. A single apex difference hides this structure.
- The bee control mzML files contain no MS2 spectra. Retain the powder's own tandem spectra as the source of fragment evidence. Neither the fraction produced in the ion source nor the free-choline content can be estimated here.

## Study selection and methods

[MTBLS14413](https://www.ebi.ac.uk/metabolights/MTBLS14413), Zhang et al., [Ecotoxicology and Environmental Safety](https://doi.org/10.1016/j.ecoenv.2026.120840), CC0 1.0. Selected all six solvent-control pools (five queens per pool), pooled QC and solvent blanks for positive mode. Excluded the experimental amitraz arm. The assay table varies between TripleTOF 6600+ and 6600 and contains inconsistent assignment-file references. We followed the positive derived file paths and checked mzML polarity, acquisition windows and instrument metadata directly. No bee assignment table was used.

The 28 fatty-amide targets are powder feature IDs with predicted classes. Two pairs have overlapping mass windows at ±10 ppm. Matches count ID windows, not unique compounds. Choline-like F0006 and putative GPC F0041 were assessed separately. We summed positive-mode centroid MS1 intensities at ±5, 10 or 20 ppm, integrated with linear endpoints and trapezoids over common run support, and required three consecutive nonzero scans in at least four of six controls. Ratios divide the control median by the solvent blank median. Positive signals with measured zero median blank pass the screen separately and have no numeric ratio. QC CV is the sample standard deviation divided by the mean area, expressed as a percentage. QC describes variation and did not determine inclusion. The grid follows Step 65. The apex comparison and mosquito analysis are exploratory additions to plan.txt.

## Blank comparison and QC

All 13 positive-mode mzML files report TripleTOF 6600 and m/z 50–1000. The four blanks were acquired earlier in the day and include MS2 scans, whereas all control and pooled QC files contain only MS1 scans. These are study-associated solvent blanks with acquisition differences. Interpret ratios as exploratory, even though the common interval and median MS1 spacing were similar.

| Mass tolerance | Eligible powder target IDs in bees | ≥3× | ≥5× | ≥10× |
|---|---:|---:|---:|---:|
| ±5 ppm | 16/28 | 13 | 11 | 5 |
| ±10 ppm | 22/28 | 18 | 13 | 8 |
| ±20 ppm | 27/28 | 21 | 15 | 8 |

At ±10 ppm, nine IDs met the fivefold rule in both the powder and bee screens. All nine had bee pooled QC CVs above 70%, undermining quantitative interpretation. For the F1348 window the bee ratio was 5.58 and the pooled QC CV was 119.85%. Omitting each blank in turn gave ratios of 3.57–12.74, crossing the decision threshold. Across all 28 IDs, 11–13 passed fivefold when each blank was omitted. A coincident mass cannot establish endogenous erucamide.

For m/z 104 and 258 respectively, full-run bee control-to-blank ratios were 798.55 and 391.76 and pooled QC CVs were 6.61% and 0.33%. Both passed fivefold in every leave-one-blank-out comparison. The ratios changed substantially with blank selection. They summarize the entire extracted channel, including multiple peaks. Do not compare their magnitude as concentrations or calculate a choline-to-GPC abundance ratio.

## Complementary annotation evidence

[MTBLS9881](https://www.ebi.ac.uk/metabolights/MTBLS9881), *Maternal lipid mobilization is essential for embryonic development in the malaria vector Anopheles gambiae*. EMBL-EBI terms of use. We searched the processed HILIC table by selected exact names and summarized three GFP controls at each of 4–6, 22–24 and 36–38 hours. The authors report choline, glycerylphosphorylcholine and phosphocholine at Level 1, each with positive reported values in all nine control entries. Erucamide and uric acid carry Level 2 labels. The putative CDP-choline entry carries Level 3. No exact Oleamide or Protocatechuic aldehyde label was found. Synonyms were not exhaustively searched. The three blank columns contain no values for the selected entries. Missing values cannot support subtraction or absence claims. Reported values can include processing effects. Annotation levels apply only to the originating dataset. These labels supply context, with no transfer of compound identity or pathway activity to *Notobitus*.

We also inspected aphid MTBLS410. Its blank columns were empty and its raw files were vendor WIFF files. We excluded it from the quantitative comparison.

## Reproduction

Use a fresh unpacked copy. The two offline commands regenerate the honey bee tables and figure with Python 3.12, NumPy 2, pandas and Matplotlib.

    py -3.12 analyze.py
    py -3.12 peaks.py

For an optional fresh upstream download run extract.py then audit.py before those commands. Run mosquito.py separately to retrieve and summarize the pinned HILIC table. urls maps the bee file aliases to the public repository. raw.sha256 pins the downloaded files. Per-run NPZ arrays contain seconds and scan × tolerance (5, 10, 20) × channel intensities in channels.tsv order. JSON records run metadata and TXT files list spectra selected within ±0.015 Da of m/z 258.1104 where available. No blank MS2 event was used to annotate a sample. The powder inputs are Step 56B powder_local.tsv, Step 62 targets.tsv and Step 65 comparison.tsv. The package starts from these derived powder inputs. SHA256SUMS checks the delivered files before regeneration.
