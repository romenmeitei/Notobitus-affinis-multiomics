# Acquisition and extraction audit

The four positive and negative powder and solvent mzML files matched the archived SHA-256 digests. All spectra reported centroid data and the expected scan polarity. The file headers identify Agilent QTOF, MassHunter 8.0 and ProteoWizard 4.0.26337. The recorded conversion options across all four acquisition folders were `--mzML --64 --zlib --filter "peakPicking vendor 1-"`. The original vendor conversion remains to be reproduced.

| Run | MS1 | MS2 |
|---|---:|---:|
| Positive powder | 404 | 3615 |
| Positive solvent | 412 | 3601 |
| Negative powder | 404 | 3616 |
| Negative solvent | 414 | 3600 |

Running check_raw.py with --extract on the four supplied mzMLs reproduced the targeted exports for Steps 52, 56, 59 and 62. See export_checks.tsv for member-level results. Text comparisons normalize line endings, and JSON comparisons use parsed values. Total scan counts above differ from targeted scan subsets by design. These checks establish reproducibility of the targeted extractions. They do not rebuild the 1,780-feature inventory from raw data.

## Vendor provenance update · 29 December 2026

The workstation report from Agilent_check_sc5edni6.zip contains 96 distinct run and file records representing 218,275,456 reported bytes. All reported actual SHA-1 values agree with the corresponding source records in the four mzML headers. There were no duplicate keys, missing entries, unreadable files or mismatches among the 96 records. SHA-256 values in the report provide a baseline for future local checks.

| Run | Matches | Reported bytes |
|---|---:|---:|
| Positive powder | 24/24 | 48,972,697 |
| Positive blank | 24/24 | 50,833,940 |
| Negative powder | 24/24 | 49,563,797 |
| Negative blank | 24/24 | 68,905,022 |

Within each polarity, the reported SHA-256 digest of AcqMethod.xml was identical for sample and blank. MSScan.bin, MSProfile.bin and MSPeak.bin differed between sample and blank. The method file hashes differed across polarities. These checks describe file provenance only. The repository contains the workstation report, not the original vendor binaries. The separate [MZmine replay](../workflow/MZReplay/README.md) succeeded. Vendor conversion remains open.

Run `python provenance/verify_report.py` to compare the included report to the mzML-derived manifest. Supply a new local report ZIP as the first argument to check it against the manifest and compare file sizes and SHA-256 values with this baseline.

## Verify Agilent files locally

Use Python 3.12. Run VerifyAgilent.py from the directory containing 01_mzML. It checks the mzML identities, reads the locally recorded source folder and compares the 24 AcqData files listed in each header against their archived SHA-1 values. It records fresh SHA-256 digests and reports missing, different or unreadable files. Supply the parent directory of all four .d folders as the optional argument if they have moved. The only new output is a small Agilent_check ZIP containing a TSV. No network access or raw data upload is performed. A complete match verifies only the listed files. The original files are still needed for conversion. The vendor files were unavailable during repository preparation.

## Recovered processing definitions

All 13 batch files in the review ZIP matched its inventory hashes. MZmine version 4.11.15 is recorded in each. Nine contain alignment and gap filling. The other four cover negative-mode mass detection or feature extraction. Pilot A and its reproduction counterpart have matching parameter fingerprints in each polarity. Several alternative workflows remain. The batch files alone cannot establish which workflow produced the published inventory.

The XML files here are templates. Workstation paths and recent-file history were removed. INPUT_ROOT denotes 01_mzML and OUTPUT_ROOT should be a new local directory. Use the original batches or configure paths in copies. Fingerprints use canonical batch steps after path normalization, excluding project saving. MZmine was subsequently rerun on the workstation. SIRIUS remains separate. The review report had two Windows path warnings for previously generated positive-mode QC CSVs. Neither was used to verify these exports.

For optional regeneration run inspect_runs.py with the project root and batch_review.py with the original review ZIP, each as a positional argument. These scripts overwrite derived tables in their own folder. Work in a copy. The review ZIP and raw mzMLs are excluded from this public-facing repository because they contain workstation paths.
