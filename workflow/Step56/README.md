# Step 56 | Screening possible contributors to m/z 104.1071

## Archived results

Among 1,240 positive features, 1,222 had sample m/z more than 1 Da above 104.10710398. Of these, 137 had archived queries (732 collision blocks). Three yielded a product within ±10 ppm at ≥1% of the block base peak. Each block counts once, regardless of the number of matches.

|Feature|Sample m/z|Apex in seconds|Passing blocks|
|---|---:|---:|---:|
|POS_A_F0041, putative GPC|258.11044|31.953|6/6|
|POS_A_F0651|494.32449|404.699|3/3|
|POS_A_F0796|522.35549|473.995|3/3|

Using the sample feature time of 29.722 s as the anchor, 37 higher-mass features fell within ±2.24 s. Only two had query spectra. Widening to ±9 s yielded 49 features, three with spectra. Only GPC passed in either window. Five of its six blocks also passed at ±5 ppm. Its m/z 104 product ranged from 71.2% to 100% of base peak. Neither F0019 nor F0046 passed. Treat the remaining 46 as unassessed. The mass and time gates are exploratory and omit some potential mechanisms, including lower-m/z multiply charged precursors.

The data support a sample-enriched choline-like feature. Collision-induced production of the ion cannot establish whether GPC fragmented in the source. Late peaks demonstrate that the ion is shared. The blocks are repeated spectral observations, not biological replicates. No free-choline concentration or source fraction can be inferred.

## Local raw-file check

From the Windows project root, after extracting this package into Step56, run

    py -3.12 .\Step56\raw56.py

Requires only Python 3.12. The script verifies both original positive mzML SHA-256 values under 01_mzML/positive, scans all MS2 events, and exports all positive-intensity MS1 and MS2 points from 16–46 seconds in both runs. This wider region includes flanking scans. The output is a new Step56_raw_*.zip in the project root. Original files are read only. This script passed a synthetic mzML test here. Actual raw-file results are pending.

Events report the most intense ±10 ppm product, falling back to ±20 ppm if absent. Primary requires >1 Da precursor excess, ±10 ppm and ≥1% of the event base peak. Selected precursor takes precedence over isolation target. Missing isolation offsets remain blank. Local event counts use MS2 acquisition times, whereas the archive uses feature times. Compare neighboring MS1 traces and the blank before interpreting event matches. Unfragmented precursors remain unresolved.

## Reproducibility

features.tsv includes all eligible higher-mass features. Zero blocks means no archived query. products.tsv retains all ±20 ppm product hits including multiple hits per block. To regenerate both tables from the previous archives, run

    py -3.12 .\Step56\archive.py Notobitus_Final_Publication_Dataset_Audit_v1.zip Step54_queries_qkxzovhd.zip

Run test.py to exercise compressed double and uncompressed single precision spectra with seconds and minutes.
