# Step 62 | Solvent review of 28 predicted fatty amide features

## Results from archived measurements

Twenty-four features had at least one nonzero solvent MS1 observation in their archived target windows. Eight carried the persistent blank flag. Those eight contributed 14.93% of original positive-ion area, about 65% of the 22.96% assigned to fatty amides. Nine of the 28 features had sample and solvent window maxima within 2.24 s, approximately one scan interval. These checks use raw-window maxima. No feature is assigned a source on this basis.

| Working label | Feature | Sample / solvent area | Solvent scans with signal | Solvent minus sample apex |
|---|---|---:|---:|---:|
| Erucamide-like | POS_A_F1348 | 143.88 | 16/16 | −1.104 s |
| Oleamide-like | POS_A_F0933 | 37.06 | 15/16 | −1.220 s |
| Possible erucamide dimer | POS_A_F1357 | undefined | 0/16 | unavailable |

The apparent dimer and its candidate parent should remain a provisional group. The oleamide-like assignment had 12 passing connectivity keys in the preceding audit. Strong sample enrichment and persistent solvent signal can coexist. Solvent alone cannot separate endogenous signal from extraction materials, carryover or other sources. Labware-derived oleamide is documented in https://doi.org/10.1038/s41598-020-59093-1.

A search of Step 56 precursor metadata used ±10 ppm relative to sample m/z over both full positive runs. Three solvent events near 338.34269 occurred 54.14–54.55 seconds before the sample apex. None fell within ±18 s. No solvent event matched 282.27949. These observations describe precursor selection, not the absence of MS1 signals.

F1397 and F1329 differ by only 0.000081 m/z near 538.52. The feature times are 9.985 and 9.724 min, yet their archived raw windows share the 9.985 min sample and 9.706 min solvent maxima. Ratios of 1.74 and 0.78 may reflect window choice. Their event matches overlap. Avoid treating the two lists of matches as independent evidence.

## Full-run check on Windows

From the project root run py -3.12 .\Step62\raw62.py after extracting Step62.zip to Step62. Keep expected.json and targets.tsv next to the script. No third-party dependencies are needed. Both original positive mzML files are opened read-only. The script checks their hashes and MS1 counts, combines overlapping ±2.2 Da windows for all 28 sample masses, and exports positive-intensity MS1 points in those regions throughout the run. Complete positive-intensity product lists are included for selected MS2 precursors in those windows or with missing precursor metadata. Use the scan tables to retain zero-signal scans. The resulting Step62_raw_*.zip has a CRC and file-count check. The extraction has passed synthetic tests. The original files still require local execution.

Full-run analysis should compare aligned and off-peak signal, neighboring ions, mass stability, blank and sample fragment similarity where available, and dependence on extraction width. The absence of a time-matched solvent spectrum limits direct spectral comparison.

## Reproduction

targets.tsv joins Step 61 classifier labels to archived sample and solvent measurements. precursor_hits.tsv lists individual matches with spectrum indices. For optional regeneration of these tables from earlier ZIPs run

    py -3.12 .\Step62\archive.py Notobitus_Final_Publication_Dataset_Audit_v1.zip Step56_raw_ti78nuqg.zip

The supplied test.py uses synthetic compressed and uncompressed spectra with time in minutes and seconds. It runs in a temporary folder.
