# Step 59 | Dominant unclassified ions in the powder extract

## Archived evidence

The two negative features differ by approximately 0.03 ppm in reported sample m/z and by 37.94 s in apex time. Together they contributed 15.26% of retained negative-mode signal. The archived sample-to-solvent extracted-ion area ratios were 53.95 and 17.45, respectively. Both solvent windows contained signal at every sampled scan even though the feature table had no aligned blank peak. Enrichment and persistent background can coexist.

| Feature | Sample m/z | Apex (min) | MS/MS blocks | Median base-peak m/z |
|---|---:|---:|---:|---:|
| NEG_A_F0317 | 134.894645 | 8.50033 | 18 | 99.925726 |
| NEG_A_F0362 | 134.894641 | 9.13263 | 9 | 99.925757 |
| POS_A_F1257 | 686.202679 | 9.50052 | 0 | unavailable |

All 27 negative query blocks at recorded energies 20, 30 and 40 had a base peak within 5 ppm of m/z 99.92574, selected after inspecting these spectra. The median precursor–product m/z differences were 34.96892 and 34.96888. The shared pattern warrants joint review. It cannot establish a chemical formula or justify merging the peaks. The blocks are repeated scans from one sample. The archived raw-window area for F0362 (103,921) is substantially larger than its feature area (62,353). Check peak boundaries before interpreting the signal.

POS_A_F1257 contributed 3.32% of positive-mode area and had a sample-to-solvent area ratio of 402.13. No selected precursor within ±10 ppm was found among 3,615 positive sample MS/MS events. Features at m/z 684.20383, 685.20460 and 686.20268 shared the same reported apex. The archived baseline-corrected Pearson correlation for the latter pair was 0.985 across a nine-scan window. Their observed spacing of 0.998083 differs by 0.005271 Da from the archived singly charged carbon-isotope hypothesis. A second 684/686 pair occurs at 9.91023 min. Inspect the complete series before counting independent compounds. Spectra from neighboring precursors cannot establish the identity of F1257.

Keep all three features in the analytical inventory as unresolved, with no biological or contaminant assignment. Do not combine area percentages across modes.

## Workstation extraction

Extract Step59.zip to Step59 in the project root. From that root run py -3.12 .\Step59\raw59.py. Python standard library only. The script checks all four mzML SHA-256 values and MS1 counts against the prior XIC audit. It reads the original files without modifying them. The script was tested with synthetic binary arrays. The original files still require local execution.

The output Step59_raw_*.zip contains scan metadata across both full runs and their solvent controls, plus positive-intensity MS1 centroids or profile points in m/z 95–105 and 128–143 for negative mode and 677–695 for positive mode. It includes complete positive-intensity MS2 peak lists for precursors in those ranges, plus events with no precursor recorded at 450–660 s. Spectrum indices are file-specific. Use the metadata to distinguish an unexported spectrum from a missing ion. Compare full-run persistence, off-peak baselines, nearby isotope patterns, window dependence, sample and solvent fragments, and the valley between the two negative maxima.

## Reproducibility

features.tsv records the two negative features and selected positive neighbors. relationships.tsv contains archived within-polarity hypotheses for F1257. spectra.tsv records query base peaks. positive_events.tsv lists positive precursor selections at m/z 680–693 and 480–630 s. To regenerate archived tables from the original packages, run

    py -3.12 .\Step59\archive.py Notobitus_Final_Publication_Dataset_Audit_v1.zip Step54_queries_qkxzovhd.zip Step56_raw_ti78nuqg.zip
