# Step 56B | Positive-mode precursor interference in Notobitus affinis

## Decision

Retain POS_A_F0006 as a sample-enriched choline-like ion and POS_A_F0041 as putative glycerophosphocholine (GPC). The GPC mass channel is the only observed local precursor channel passing this product screen. The data cannot determine the proportion of m/z 104 generated before MS1, identify free choline independently, or support a dietary content estimate.

## Suggested Results paragraph

In the powder extract, 14 of 3,615 positive-mode MS/MS events met the m/z 104.1071 product criterion, compared with zero of 3,601 solvent events. Within 16–46 s, 102 of 120 sample events met the precursor mass gate, spanning 20 distinct recorded precursor values. All six passing events selected m/z 258.11044, consistent with putative GPC. The m/z 104 product reached 71.2–100% of base peak intensity across two sets of acquisitions at collision energies 20, 30 and 40. Five events passed at ±5 ppm and six at ±10 and ±20 ppm. The m/z 104 and 258 MS1 signals peaked at 29.722 and 31.953 s, respectively. Their one-scan offset and the observed collision-induced fragmentation leave the source of the earlier signal unresolved.

## Audit findings

| Selected m/z | Passing sample events | MS2 times (s) | Interpretation |
|---|---:|---:|---|
|258.110443|6|33.424–37.041|Two local triplets, spectrum indices 139–141 and 153–155|
|494.325378|4|394.589–404.346|Includes index 1757 beyond the three archived spectra|
|522.355652|3|472.608–473.016|Late events|
|280.263657|1|477.277|Additional event 2127 at 3.19% of base peak. Distinct from 280.09246|

The two additional events explain the increase from 12 passing archived blocks to 14 raw events. The late events show that the product is shared. Their timing gives no direct support for an early contribution. MS2 acquisition times differ from feature apex times.

Of 122 local solvent events, 107 met the precursor gate and none passed the product screen. Three had no positive-intensity peak in the export. The solvent lacked corresponding local GPC selection. MS1 m/z 104 was measurable in solvent. In the fixed 22–40 s interval the sample and solvent areas were 3,572,513 and 3,417 intensity-seconds, reproducing Step 55. A small interpolated area at 522.35549 comes from the point at 20.8 s outside this interval. No observed sample centroid for that target fell inside 22–40 s. These are single injections.

Of the 49 retained higher-mass features peaking within 9 s of 29.722 s, five had a selected mass within ±10 ppm anywhere in 16–46 s. Only F0019 and F0041 had a match within an exploratory ±4.5 s of their own apex. A mass match alone cannot assign a spectrum. The previous archive contained query spectra for three of the 49. Missing MS/MS coverage precludes ruling out other sources.

### Isolation uncertainty

Immediately before the first GPC triplet, the MS1 centroid at 258.12038 had intensity 29,882 compared with 392,934 at 258.11043. A similar neighbor at 258.11962 preceded the second triplet. In an illustrative ±0.5 Da window, the ±10 ppm target accounted for 91.2% and 84.6% of summed intensity. These values describe nearby MS1 signals only. Instrument isolation offsets were absent. Neither precursor purity nor the chemical identity of the neighboring signal is established. The two triplets are repeated scans within one run.

## Methods and reproduction

The script checks the supplied export hash and ZIP integrity, verifies full event flags from exported summaries and independently recomputes the local base peaks and product screen from the positive-intensity peak lists. The original mzML hashes were recorded by the workstation extractor. Full spectra outside 16–46 s were unavailable here. The precursor must exceed 104.1071039755 by more than 1 Da. The strongest product within ±10 ppm must reach 1% of base peak. Local sensitivity checks use 5, 10 and 20 ppm and any positive intensity or ≥1%, ≥5% and ≥10%. Only the 258.11044 channel passed at any setting. These gates cannot survey every charge state or unselected ion. MS1 areas use ±10 ppm sums with linear endpoint interpolation and trapezoidal integration.

Extract this package and run the following from the folder containing check.py, features.tsv and the original result ZIP, with Python, pandas, NumPy and Matplotlib installed. The script overwrites generated tables and figures.

    py -3.12 check.py Step56_raw_ti78nuqg.zip

The Step 56A input features.tsv is included. passing.tsv lists all 14 events. local_events.tsv includes failed events and recomputed product percentages. sensitivity.tsv summarizes threshold changes. coverage.tsv links precursor masses to nearby archived features. traces.tsv and neighbors.tsv document MS1 signals and adjacent centroids. Figure axes use per-trace local maxima and per-spectrum base peaks, respectively. Use the SVG for editing.

## Next decision

For computational integration, assess whether any biological conclusion changes when POS_A_F0006 is excluded and GPC retained. Keep genetic evidence separate from chemical measurements. Direct testing of free choline would require authentic choline and GPC controls under matched acquisition conditions, including an assessment of source fragmentation.
