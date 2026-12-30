# Pilot A results • 29 December 2026

## Manuscript methods and results

Using MZmine 4.11.15, we repeated the positive and negative Pilot A workflows on the same four checksum-verified mzML files from one archived powder extract and its solvent blank. We compared final aligned, gap-filled tables by row ID and by sample and blank feature state, m/z, retention time, integrated area and peak height. Both exported tables were byte-identical to their historical counterparts. The historical and newly saved project containers had different hashes. The comparison covers the selected export fields, not the complete projects, spectra or intermediate tables.

We retained sample detections with no aligned blank detection or sample area at least five times the aligned blank area. This rule reconstructed exactly the 1,780 archived feature IDs. Each retained area divided by the total retained area within polarity, multiplied by 100, agreed with the Step 63 inventory within 5 × 10⁻¹⁰ percentage points. A missing aligned blank feature does not exclude background in the raw chromatogram.

| Mode | Aligned | Sample detected | 3× | 5× | 10× |
|---|---:|---:|---:|---:|---:|
| Positive | 2,945 | 1,506 | 1,247 | 1,240 | 1,238 |
| Negative | 1,088 | 611 | 545 | 540 | 538 |
| Total | 4,033 | 2,117 | 1,792 | 1,780 | 1,776 |

Run `python workflow/MZReplay/verify.py` from the repository root. This checks the supplied workstation export archive against the historical digests reported for 14 files, recomputes threshold membership and compares the retained measurements and percentages. The checks use the exported rows and the workstation's hash report. Whole project files were not transferred. The differing order of intermediate list names in positive mode is ignored when comparing list membership. A fresh run may show numerical or ordering differences. The strict verifier stops on any exported CSV byte difference. The workstation runner also provides row-level comparisons with numeric tolerances.

The threshold check applies to the whole aligned feature list. Step 65 separately tested full-run and local signal thresholds for 28 predicted amides. These analyses reuse the same acquisitions and cannot estimate biological variation.

## MZmine 4.11.15 • Pilot A reproduction

The two archived Pilot A batch definitions each have ten modules, including project save. Their processing fingerprints agree with the corresponding independent reproduction batches. The archived retained identifiers use POS_A and NEG_A. The Pilot A replay reproduced both historical exports. The original matrices and seven saved MZmine projects were listed in the workstation inventory. Only their selected historical hashes were available here.

## Independent check completed on 29 December 2026

Four mzML hashes matched. For each retained sample row and each detected blank counterpart we selected the nearest MS1 scan to its own archived apex RT. We looked within the greater of 0.002 Da or 5 ppm of the archived feature m/z and tested the closest intensity to the archived height. RT tolerance was 0.00001 min and height tolerance was 0.001% relative. This retrospective check uses known targets and heights. It does not reconstruct peak boundaries, integrated areas, alignment, gap filling or annotation.

| Run | Height and time matches | Eligible |
|---|---:|---:|
| POS sample | 1240 | 1240 |
| NEG sample | 540 | 540 |
| POS blank | 6 | 6 |
| NEG blank | 2 | 2 |

Only eight retained rows had an aligned blank classified DETECTED. The other blank channels can still carry background. A separate initial fixed ±0.005 Da check matched 1,778 sample rows. F1611 and F1835 were outside that absolute window at high mass, with offsets −3.745 and −4.758 ppm. Both were inside the Pilot A chromatogram builder tolerance. The two reference CSVs preserve both outcomes. Repeat with python apex.py PROJECT NEW.csv and append --fixed for the fixed check.

## Repeat the workstation run

Close open projects, ensure the existing MZmine 4.11.15 installation can run batches and use Python 3.12 from the folder containing 01_mzML. Run py -3.12 .\MZReplay\run.py. The runner checks SHA-256 on all four inputs, records accessible historical file matches and creates a fresh MZR_ directory. It writes absolute paths into new batch copies and invokes the console with -b for each polarity in sequence. Supply --exe followed by the quoted full console path if discovery fails. --prepare-only validates inputs and configures batches without running MZmine. --saved-only checks previous reproduction projects without launching the application.

Return MZReplay_review.zip. Raw data, logs and full projects remain local. Keep the new folder. A report can be produced even if a run failed. Check summary.json for exit codes, missing projects and XML errors. Compare the generated lists to the original Pilot A projects and the 1,780 retained reference rows. IDs are compared strictly. Numeric comparisons use 1e-6 relative and 1e-7 absolute tolerance. Area, m/z, retention time, height and feature state are checked separately by sample and blank. Missing, extra and renumbered rows require review. This does not rerun the downstream retention filter. Historical hashes are recorded separately from row comparisons. The release was tested on the four actual mzML files for the apex check and batch preparation. The parser was tested on synthetic XML. The uploaded workstation report records successful execution and parsing for both polarities.

Sources include the 16 December project checksum manifest, the retained analytical master in the final dataset audit and the batch templates in the v3 reproducibility repository. See https://mzmine.github.io/mzmine_documentation/latest/commandline_tool.html and https://github.com/mzmine/mzmine/tree/v4.11.15 for the CLI and project format.
