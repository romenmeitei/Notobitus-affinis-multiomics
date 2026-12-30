# Step 65 | Does the blank rule change the leading class?

28 December 2026 • Exploratory analysis of archived powder data and an independent yeast pilot

## Manuscript results

Among 1,240 positive-mode features from one archived powder extract, lipid-like features contributed 27.99% of integrated area and organic acids and derivatives contributed 15.42%. Screening the 28 predicted fatty-amide features against one solvent blank at a fivefold threshold (±10 ppm, full run) removed 10 features. The corresponding shares were 23.27% and 16.43%. Restricting integration to ±12 seconds removed three features and yielded 25.26% and 16.00%. Lipid-like features ranked first across 36 settings in each of two inventories. The narrowest margin was 4.44 percentage points after grouping (±20 ppm, full run, tenfold threshold). The settings reuse the same data and provide no biological replication.

The earlier deliberate removal of F1348, F1357, F0933, F1329 and F1397 yielded 15.30% versus 18.13% (Step 64). This stress test included F1348, whose sample-to-blank area ratio was 13.01 over the full run and 180.47 locally at ±10 ppm. A fivefold rule retains that feature. The two analyses answer different questions. Report both. Enrichment alone cannot determine whether F1348 was endogenous or introduced during handling.

## How the powder analysis works

The exploratory grid extends the external pilot plan. Step 62B windows.tsv supplies integrated areas at ±5, 10 and 20 ppm, each over common full-run support and ±6, 12 and 18 seconds around the archived target RT. Remove targeted entries with sample area below 3, 5 or 10 times blank area. Retain positive areas with measured zero blank separately, with undefined ratios. The archived Step 64 inventory supplies the original peak areas, predicted superclass labels and reviewed retention flags. Divide summed class areas by all remaining areas including unassigned features. Other classes are unchanged by design. grid.tsv lists every exclusion. Figure values are differences in percentage points. The full-run ±10 ppm ratios were recomputed from the two bundled traces and checked against prior.tsv. Other grid values use the archived integrations.

A full-run trace combines chromatographic peaks. F1397/F1329 and F0848/F0961 have overlapping ±10 ppm windows. Counts refer to target IDs. Local windows are preferable for interpreting a particular peak. The original and reviewed inventories share data. Neither yields concentrations or a dietary composition.

## Independent workflow pilot

[MetaboLights MTBLS14098](https://www.ebi.ac.uk/metabolights/MTBLS14098), yeast metabolic protein degradation lipidomics, CC0 1.0. Three Control_01_A01 injections and three Blank_01_VR solvent blanks from series 01 were chosen by file name before extraction. See samp_selected.tsv and assay_selected.tsv. Matching is by study and method, with no claim of adjacent injection order, independent cultures or procedural blanks. The deposited abundance fields were empty, so the full study comparison was replaced by this six-file pilot. plan.txt records the original approach and fallback. The analysis was exploratory and was not preregistered.

The positive-mode C18 ZenoTOF runs contained 4,565 MS1 scans across six files. Only centroid MS1 data were used. At each scan sum signal within ±10 ppm, integrate by trapezoids with interpolated endpoints, and require at least three consecutive positive scans in at least two controls. Take median control area divided by median blank area across all three files per role, including measured zeros and weak signals. Zero median blank with positive eligible control is retained separately. No imputation of missing scans. The powder comparison has one run per role.

- Across the full common run, nine of 28 powder target masses met the control criterion, and 12 met the analogous blank criterion. Only the F0935 window passed fivefold in yeast (11.30), versus 3.77 in powder. The F1348 window gave 1.22 in yeast. These are mass coincidences without matched retention times or fragmentation. See comparison.tsv.
- The separate yeast class screen collapsed 1,795 annotations to 647 exact mass/RT pairs. We interpreted retention times as seconds given the run length and used the lipid codes in the deposited species column. Excluding 197 conflicting codes and requiring complete ±5 second windows left 444 coordinates. Of 314 eligible coordinates, 135 had zero median blank area. At 3×, 5× and 10×, 295, 291 and 284 remained. At 5×, 99.46% of summed eligible area remained. TG led by area (58.17% before and 58.46% after) and count (148 and 141). Removing the largest coordinate Y0140 (12.66% after filtering) left TG first by area.
- TG remained first when excluding intersecting mass and time windows, and separately when requiring positive blank medians. See yeast.tsv and ranks.tsv. Labels may include adducts, isomers and repeated signals. No RT alignment, response correction or authentic standard confirmation was performed. These are study-specific annotation windows, not independent verified lipids. The yeast classes and powder superclasses differ. This pilot tests execution across matrices and cannot validate insect identity, origin or abundance.

## Reproduction

In a fresh extracted copy run these PowerShell commands. Python 3.12 with NumPy 2 or later is suitable.

    py -3.12 -m pip install "numpy>=2" pandas matplotlib
    py -3.12 analyze.py
    py -3.12 figure.py

For an optional upstream rebuild, run py -3.12 extract.py before analyze.py. This downloads the nine pinned external files to cache and checks SHA-256. The offline analysis uses traces.npz (one array per injection, seconds followed by columns in coordinates.tsv order). scans.tsv records acquisition counts. sources.tsv lists URLs and hashes. The powder input starts from archived Step 62/62B and 64 products. Original vendor conversion and feature picking are outside this test. SHA256SUMS covers the supplied package before rerunning.
