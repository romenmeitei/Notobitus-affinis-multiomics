# Step 55 | Can the m/z 104 feature be separated from GPC?

**Reporting decision.** Retain POS_A_F0006 as a sample-enriched choline-like ion. The timing differs from putative glycerophosphocholine (GPC, POS_A_F0041), but the data do not establish a chromatographically resolved free-choline pool. Keep both signals separate in the feature table. Avoid summing them as choline equivalents.

## Suggested Results paragraph

In the positive-mode Notobitus affinis powder extract, m/z 104.1071 peaked at 29.722 s, one MS1 interval before m/z 258.1104 and the candidate GPC sodium adduct at m/z 280.0925 (31.953 s). The same-scan 104/258 intensity ratio fell from 7.66 to 0.89 between these observations. Across 18 extraction settings the m/z 104 intensity centroid preceded that of m/z 258 by 1.49–1.52 s. Omitting either apex scan eliminated the difference in observed apex times. A contribution from in-source fragmentation remains unresolved.

## What the data support

- At ±10 ppm over 22–40 s the sample and solvent m/z 104 areas were 3,572,513 and 3,417 intensity-seconds. The ratio ranged from 601 to 1,182 across settings. Low blank intensities make this ratio window-dependent. The windows differ from Step 53. These are sample-to-solvent comparisons for one injection each, with no independent variance estimate or calibration.
- A fixed multiplier on the measured GPC trace cannot reproduce both m/z 104 apex-region observations. A changing ion response, a mixed signal and another precursor remain possible. Neither the ratio nor the normalized overlap estimates the fraction originating from GPC. Detection of m/z 104 in collision-induced GPC spectra in Step 53 cannot establish fragmentation before MS1.
- Normalized profile overlap was 59.2% in the main window. Omitting spectrum 122 or 132 increased it to 90.8% or 76.2%, respectively. The corresponding centroid leads shrank to 0.53 or 1.18 s. All eight omission tests retained the direction of the centroid lead. Sub-scan estimates depend on interpolation.
- The candidate sodium adduct and exploratory m/z 184.0733 channel both peaked at 31.953 s. No centroids for the two monitored LPC channels occurred within 22–40 s at ±10 ppm in the sample. The export covers selected targets only.
- The next computational check is to review all positive-mode precursor channels near 29.7–32.0 s in the original mzML for other potential contributors. Direct confirmation would require comparison with separate choline and GPC standards under matched chromatography and varied source conditions.

## Methods and files

The bundled Step 52 export contains 404 sample and 412 solvent MS1 scans. The script verifies ZIP integrity and its SHA-256 against the analyzed copy. Original mzML files were not reprocessed here. The analysis is exploratory. Windows were chosen after inspecting the peak region.

The main analysis sums centroids within ±10 ppm of the archived targets, without smoothing, background subtraction or retention-time alignment. The sensitivity grid uses ±5, 10 and 20 ppm, sum or maximum centroid intensity, and 31 s ±6, 9 or 12 s. These settings reuse the same scans. Linear interpolation supplies window endpoints. Area and first temporal moment use exact integration of linear segments. Overlap is the integral of the pointwise minimum after dividing each trace by its own area. The figure scales each trace to its maximum for display. Single-scan omissions keep the original interpolated endpoints fixed and connect retained observations linearly.

- scans.tsv contains local signal intensities at native scan times (seconds) in both files. Index identifies a spectrum within its file.
- grid.tsv compares m/z 104 against each of three channels. Positive time differences mean m/z 104 appeared earlier. Ratios use simultaneous intensities at the two respective maxima.
- omit_one.tsv contains the eight sensitivity tests. Figure B shows the centroid differences.
- Step55.svg is editable. Step55.png is a 320 dpi export.

To reproduce from the extracted Step55 directory in Windows PowerShell with NumPy and Matplotlib installed, run the following command. It overwrites the generated tables and figures.

    py -3.12 .\analyze.py .\Step52_raw_kozrdvcs.zip
