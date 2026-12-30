# Step 59B | Review of high-area unresolved ions

**Decision.** Preserve all three feature records in the analytical inventory. Flag the two negative features for persistent solvent signal and POS_A_F1257 for a possible shared ion series. Exclude these records from counts of identified metabolites. Neither a specific biological origin nor contamination is established. No automatic merging or subtraction is justified.

## Suggested Results text

In the Notobitus affinis powder extract, the m/z 134.89464 trace showed maxima at 8.500 and 9.133 min on a broad signal. The intervening minimum reached 16.6% of the smaller maximum. A companion ion near m/z 136.89175 tracked both peaks (local Pearson r = 0.995 and 0.997). The m/z 99.92574 product exceeded or equalled 1% of the spectrum maximum in 150/150 sample and 79/81 solvent MS/MS events selecting m/z 134.89464 over the full runs. At m/z 132.9234 the same product was also observed within ±10 ppm in all 144 sample and 126 solvent spectra. The shared fragment therefore lacks specificity for the two sample features.

In positive mode, the m/z 686.20268 maximum occurred at 9.501 min in sample and 12.911 min in solvent. In each run a series spanning m/z 684.20–689.20 showed similar relative intensities at its own maximum. At the sample maximum the five higher channels correlated with m/z 684.20383 (r = 0.975–0.995). The m/z 686.20 to 684.20 local area ratios were 0.470 and 0.502 in sample and solvent, respectively. No direct m/z 686.20268 MS/MS selection was recorded. The apparent series may represent related ions, unresolved coelution or a combination. Neither the spacing nor coelution establishes an isotope assignment or a common chemical identity across runs.

## Quantitative checks

Sample-to-solvent area ratios at ±10 ppm use identical clock windows in each run, centered on sample maxima. The final column covers the common time range within each polarity. Full-run values include all peaks and backgrounds in the channel. They are a sensitivity check and cannot replace feature-specific ratios.

| Feature | ±6 s | ±12 s | ±18 s | Common run |
|---|---:|---:|---:|---:|
| NEG_A_F0317 |72.18|58.49|51.83|6.41|
| NEG_A_F0362 |24.22|18.10|16.34|6.41|
| POS_A_F1257 |385.89|440.26|368.70|3.85|

The two negative rows share the same full-run trace. The lower full-run ratios reflect signal outside the targeted times, especially the delayed solvent maximum in positive mode. They do not demonstrate a retention shift of the same molecule. The original archived ratios (53.95, 17.45 and 402.13) used different boundaries. The broad pedestal and other local maxima make integration sensitive to those choices.

### Isotope and fragment checks

At the two negative maxima the companion spacing was 1.997117 and 1.997064 m/z, with apex intensity ratios of 0.308 and 0.327. For unit charge, the chlorine-37 versus chlorine-35 mass difference is 1.997050 Da and the reference abundance ratio is approximately 0.320. These observations are compatible with a one-chlorine contribution. The search was exploratory. The data cannot determine a formula, whether chlorine is covalently bound, or whether a source cluster contributed. A comparable spacing occurred in solvent. Reference data from [NIST](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii2&ele=Cl).

In positive mode, both m/z 429.0892 and 341.018 reached 1% of base peak intensity in all 39 sample and 18 solvent spectra selecting m/z 684.20383. These observations belong to that neighboring precursor. Do not transfer them to m/z 686.20268. The later solvent signal warrants checking injection order, wash conditions and independent process blanks if available.

## Methods and reproduction

Run **py -3.12 analyze.py Step59_raw_mnrplr5p.zip** with the original uploaded ZIP, pandas, NumPy and Matplotlib in the extracted directory. The program checks archive integrity, exact export SHA-256, recorded source hashes against the Step 59A reference, MS1 counts and per-scan peak counts. Original mzML files were read on the workstation. This reanalysis used the targeted export. The four files represent one extract and solvent per polarity. Scan counts do not represent biological replicates.

MS1 traces sum positive centroid intensities in each window and use zero for missing peaks. Windows use trapezoidal integration with interpolated endpoints, no smoothing, baseline correction or time alignment. Series comparisons use the native MS1 scans within 18 s either side of each run's target apex, integrated between the first and last included scans. Negative peak correlations use the corresponding local sample windows. The product screen takes the largest centroid within ±10 ppm, normalized to the spectrum maximum, with no collision energy filter. Selected m/z is used before the isolation target. The 802/939 negative events exported included 40/53 without positive peaks. None of those empty events selected the principal m/z 134.89464 target.

The four sample and blank TSVs contain the 10 ppm MS1 traces. windows.tsv gives area sensitivity at 5, 10 and 20 ppm. series.tsv reports apex mass spacings, correlations and ratios. events.tsv covers nonempty exported MS/MS events and gives the monitored product columns in percent of base peak. summary.tsv lists detection counts. features.tsv preserves archived feature statistics. run.log gives additional diagnostics. The editable figure shows raw extracted traces and separate apex-centered comparisons.
