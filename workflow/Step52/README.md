# Step 52 | How robust is the m/z 104 signal?

## Decision

Retain a putative choline-like feature in the powder-extract profile. Lead with reproducible evidence grading across priority features, not a quantitative free-choline claim. This computational route can establish robustness to data processing. It cannot create independent biological samples, recover undocumented specimen provenance, demonstrate nutritional value or guarantee publication. Keep the Leptoglossus phylogeny as explicitly comparative material.

## Completed analysis

All ten exported points for POS_A_F0006 agreed with a separate 404-point m/z 104 sample export. The main segment accounts for 91.02% of the trapezoidal area under this particular full trace without baseline subtraction. This percentage describes one mass trace, not the total ion signal. The archived raw sample and blank window areas were 59,827.63 and 135.80 (ratio 440.56). The largest blank signal within its archived window occurred at 0.73537 min, well after the sample maximum of 0.49537 min. These summary values do not reconstruct a blank chromatogram. The GPC window had no recorded nonzero blank points. No infinite ratio was assigned.

Across 12 positive priority segments, omitting the maximum-intensity point and linearly bridging the neighboring observations reduced the choline area by 60.23%, second only to uric acid (70.52%). The change for GPC was 42.74%. Trimming only the first and last points reduced choline area by 1.51% and GPC by 0.27%. These deliberate perturbations diagnose leverage, not experimental uncertainty, bias or corrected values. The term “narrow” here is descriptive. No new exclusion threshold was applied.

At the two adjacent maxima the m/z 104 to m/z 258 intensity ratio changed from 7.66 to 0.89. The traces therefore do not follow a simple constant proportionality over these scans. A mixed contribution, varying response or interference remains possible. The observed areas should not be apportioned between molecules computationally from these few measurements.

A limited product-ion screen compared the five available positive experimental MS/MS peak lists with 1,240 retained positive-mode ions. Exploratory criteria were product intensity at least 1% of the spectrum maximum, precursor exceeding candidate product by more than 1 Da, absolute mass difference at most 10 ppm and absolute apex offset at most 2.24 s. The time tolerance was chosen after observing the choline pair, approximately one MS1 interval. Both matches also pass 5 ppm. Both are separated by one recorded interval and neither would pass a 1 s filter. GPC to choline (−0.856 ppm) and adenine to F0058 (+3.966 ppm) are screening flags, not proven source fragments. No false discovery rate or population prevalence can be inferred. See the background on [in-source fragment information in LC–MS](https://pubmed.ncbi.nlm.nih.gov/?term=Incorporating+In-Source+Fragment+Information+Improves+Metabolite+Identification+Accuracy).

## Suggested manuscript text

In a sensitivity analysis of 12 prioritized positive-ion features, the putative choline feature showed little change after endpoint trimming (1.51% decrease) but substantial dependence on the apex scan (60.23% decrease upon omission). Its maximum preceded that of putative glycerophosphocholine by one recorded interval (2.23 s). A product ion of glycerophosphocholine matched the choline-like precursor within 0.86 ppm. The distinct intensity profiles and shared ion mass leave the origin of the m/z 104 signal unresolved. We therefore restrict interpretation to relative ion response.

## Next computational test on Windows

Place Step52.zip in .. From that directory extract to a new folder, then run py -3.12 .\Step52\raw52.py from the project root. No downloads or third-party Python packages are required. The script verifies both positive mzML hashes against the archived XIC audit, reads 404 sample and 412 blank MS1 scans, and exports eight target traces at ±5, ±10 and ±20 ppm plus nearby MS2 metadata and nonzero peaks. Mass windows use the same targets in both files. The 184.07332 channel is exploratory. Max intensity and summed intensity are alternative summaries. For profile data examine representation and mass sampling before interpreting them. MS2 events are selected by recorded precursor within 0.05 Da and are candidates only. No scan is assigned solely by that criterion. Unsupported encodings or different input files require review. The raw parser passed a synthetic compressed/uncompressed spectrum test. It has not been run against the original mzML files here.

The next review will compare apex positions, mass errors, sample and blank areas at fixed windows, precursor timing and energy-specific product spectra. Keep unsuccessful checks and the complete tolerance grid. Do not select only the tolerance yielding the largest sample-to-blank ratio.

## Reproduction

Run python analyse.py followed by the directory containing the four archived ZIP files in sources.tsv, then python figure.py (Matplotlib). Run python test.py to test the independent raw extraction reader. The reader creates only new output in the current project directory. The audit tables and figure can be read without running the scripts.
