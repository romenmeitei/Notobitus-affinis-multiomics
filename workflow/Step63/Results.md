# Step 63 | Evidence review for Notobitus affinis

**Recommended manuscript focus.** A dual-polarity profile of a single powder extract, with explicit tests of background interference, annotation specificity and peak sampling. Treat the shortlist as a guide to validation. No authenticated molecular identifications, nutrient concentrations, species-level enrichment, biological variability or pathway activity were established.

## Suggested Results text

Among 1,780 retained ion features (1,240 positive and 540 negative), 222 had archived spectral queries. Forty-eight passed the primary library criterion. Fifteen had one passing connectivity key, 15 had multiple keys and 18 had only unkeyed passing matches. Seven features had a single key matching the first structure prediction and retained a passing spectral match after removal of the leading product-ion window. Three carried additional source or solvent concerns. The four remaining features corresponded to putative glycerophosphocholine, putative protocatechuic aldehyde and two uric-acid-like ions detected in opposite polarities.

| Feature | Working annotation | m/z | RT (min) | Matched products | Cosine before / after leading-ion removal | Area lost after apex omission |
|---|---|---:|---:|---:|---:|---:|
| NEG_A_F0053 | Protocatechuic aldehyde candidate | 137.02455 | 2.4327 | 8 | 0.903 / 0.849 | 8.8% |
| POS_A_F0041 | Glycerophosphocholine candidate | 258.11044 | 0.5326 | 8 | 0.995 / 0.976 | 42.7% |
| NEG_A_F0014 | Uric-acid-like | 167.02117 | 0.5359 | 7 | 0.977 / 0.959 | 66.8% |
| POS_A_F0056 | Uric-acid-like | 169.03594 | 0.6813 | 14 | 0.945 / 0.913 | 70.5% |

The two uric-acid-like maxima differed by 8.72 s. Neither cross-polarity equivalence nor separate chemical identities can be inferred. Only NEG_A_F0053 had more than one point at or above half maximum among the four. The omission test measures dependence on a single observation. It does not estimate the true error in an area.

## Decisions for the manuscript

- Retain all 16 original priorities in the supplement with the revised labels in priority.tsv. Highlight the four shortlisted ion features individually. Prioritize standards for protocatechuic aldehyde and GPC, followed by the two narrow uric-acid-like peaks. Positional isomers and coelution remain possible.
- Keep POS_A_F0006 as a choline-like ion. GPC fragmentation to m/z 104 leaves an independent free-choline contribution unresolved. Do not present a combined choline concentration.
- POS_A_F1096 and POS_A_F1348 passed the spectral screen but have persistent blank and background flags. Spectral agreement cannot establish origin. The interventions in Step 62 were post hoc. Removing five influential amide-like records reduced the lipid-like share from 27.99% to 15.30% of remaining positive area. Organic acids and derivatives then led at 18.13%. Retain the original profile plus the sensitivity comparison.
- Report classifier coverage separately from identity. At probability ≥0.70 there were 167 ClassyFire superclass assignments, 47 overlapping primary matches. The remaining 120 superclass assignments lack a primary match. Features can represent related ions. Do not describe the feature count as a metabolite count.
- Comparative protein candidates belong to Leptoglossus phyllopus. No species-matched sequence evidence or measurements of flux follow from these data. Keep the comparative hypothesis separate from the chemical results.

## Rules and reproduction

The review uses explicit filters instead of an arbitrary numerical confidence score. These post hoc filters are specific to this project. They are not formal identification levels, a calibrated error rate or a replacement for authentic standards.

1. Step 54B primary matches required at least six paired products and cosine ≥0.70 in the archived targeted reference sets. Connectivity uses the first 14 InChIKey characters. One passing key does not preclude unkeyed alternatives. Agreement requires the winning record itself to have that key and to match the leading SIRIUS structure connectivity. Both methods use the same experimental spectra.
2. The original winning pair had to pass after removal of its largest dot-product ion contribution (±0.010 Da in both spectra). The workbook shows original and residual scores. A score can increase after renormalization.
3. Exclude from the shortlist any persistent-blank flag, archived 14-feature background flag, low-enrichment or blank-dominant label, recorded Step 54B review flag or targeted source concern. Require the retained representative of the Step 60 reviewed within-mode grouping. The hand-curated source notes in build.py reference Steps 53–56 and 59–62. Expanded grouping is informational. These exclusions change interpretation only. No peak is removed from the inventory.
4. Review the 16 prior priorities independently of shortlist membership. For each archived feature segment calculate trapezoidal area, omit the highest point and bridge its neighbors. The script checks the original areas and reproduces the earlier 12 positive omission tests. The four negative tests are added here. XIC ratios in priority.tsv retain their archived windows. See the Amides worksheet for Step 62 full-run and local comparisons.
5. Summary categories are mutually exclusive in the order shown in the reading guide. Percentages sum separately within each polarity. No measured blank area or no available value can produce an empty ratio. An empty identity suggestion outside the priority list indicates no name adjudication.

Run **py -3.12 build.py** from the extracted Step63 folder with pandas, NumPy and openpyxl. It regenerates the workbook and the three TSV outputs. Input files are the Step 50 signals, polarity-specific chromatographic segments, Step 52 stress test, Step 54B spectral summary and competition, Step 58 inventory, consolidated Step 60 grouping decisions, and Step 62B amide and sensitivity tables. Existing data products are reanalyzed here. Raw conversion, structure prediction and library searches were not rerun.
