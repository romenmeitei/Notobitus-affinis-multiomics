# Reproduction boundaries

## What the runner validates

The top-level SHA256SUMS checks the release files byte for byte. Git line-ending conversion is disabled. The runner copies working files into an isolated directory, deletes each designated output before its producer starts and compares regenerated TSVs with the archived tables. It checks row order, column counts and text. Numeric differences are accepted at relative tolerance 1e-7 or absolute tolerance 1e-8. Figures, Excel metadata, timestamps and console logs are outside the numerical comparison. The verified table list is authoritative because the working directories contain supporting copies as well as regenerated files.

Byte-identical archived inputs are replaced by previously regenerated tables where available. See links.json. Other steps start from their own frozen inputs. The Step 60 archived export used two identically named columns for disjoint polarity rows. The replay checks that exactly one value exists per row and combines each pair. The resulting 25 columns agree with the Step 61 input. The Step 43 checksum check uses Python for Windows portability. Steps 43 and 44 share the Step44 working directory.

| Stages | Rebuilt | Starting evidence or remaining dependency |
|---|---|---|
| 43, 44 | Seven candidate classifications and overlapping domain summaries | Archived integrated domain, topology and residue tables from Step 42C. An independent retained-model mapping and four-profile search are documented in the [comparative audit](../workflow/GenomeAudit/README.md). Original candidate discovery and reconciliation remain upstream. |
| 47C, 49, 49B, 49C | Panel membership, alignment masks, distance checks, support and splits | Curated alignment archive and published-in-package tree evidence from 15 selected-model and four fixed-model runs. |
| 50–53, 55 | Area, coelution, precursor and window checks | Subsets of previous feature and chromatogram exports plus targeted Step 52 scans. Step 53 library-specific tables remain archived. |
| 54 and 54B | Private search replay verified separately. See [annotation audit](../workflow/AnnotationAudit/README.md) | Full library competition and shuffled-query tests require the original private archives. |
| 56, 56B, 57–59, 59B, 60–62, 62B | Target selection, precursor review, classes, background checks and grouping | Archived MS queries, previous classifications and original targeted exports. |
| 63–66 | Evidence inventory, combinatorial exclusions, filtering grid and comparisons | Derived tables and cached public-study MS1 traces. Mosquito label review and bee centroid audit are separate. |

## Independent genomic and tree audit

The separate [genomic replay](../workflow/GenomeAudit/README.md) includes a verified assembly hash, exon sequences, two remapping reports, four versioned Pfam checks, seven new alignments and 25 IQ-TREE reports. Run `python workflow/GenomeAudit/verify.py` for the offline audit. The external rerun requires the specified tools. Its results supplement the 95-table replay.

## Original instrument inputs

The four files and expected hashes are listed in workflow/Step59/expected.json. Supply the parent of 01_mzML to the following commands, substituting your project location. Run from the repository root. The first command only checks input hashes. The second creates new targeted exports in the external project and compares member content with the original four ZIPs, ignoring ZIP metadata, JSON layout and TSV line endings. Retain the original archives because downstream scripts pin archive checksums.

```powershell
.\.venv\Scripts\python.exe check_raw.py "D:\Project\Notobitus_affinis_Metabolomics"
.\.venv\Scripts\python.exe check_raw.py "D:\Project\Notobitus_affinis_Metabolomics" --extract
```

This optional path needs the original mzML files and was tested successfully on all four supplied mzML files. It does not recreate Agilent conversion, MZmine processing or SIRIUS prediction.

## Optional upstream analyses

- IQ-TREE 3.0.1 on Linux was used for the archived inference. Run `bash workflow/Step47C/run.sh --dry-run` and `bash workflow/Step49B/run.sh --dry-run` in a fresh copy. Omit --dry-run for new inference with iqtree3 on PATH. Seeds and alignment settings are in the two scripts. Use the resulting archives with the Step49 and Step49C analysis scripts in separate working copies. The default replay continues to use the archived evidence.
- For Step 54B copy workflow/Step54B to a new folder named Step54 beside the three full archives listed in inputs.sha256 inside that folder. Follow its Results.md. Only the experimental query archive is bundled here. The compact subset archives cannot substitute for the full library sources.
- To redownload the public traces, use fresh copies of workflow/Step65 and workflow/Step66. From each directory run `python extract.py` then `python analyze.py`. Use `python figure.py` for 65 and `python peaks.py` for 66. From 66 run `python audit.py` after extraction and `python mosquito.py` for the processed mosquito comparison. External access, consistent upstream checksums and additional disk space are required.
- Step-specific source manifests record historical archive hashes. The release uses smaller data subsets, removes machine paths and host descriptions from tree records and updates checksums in the curated package. Use root SHA256SUMS for the distributed snapshot. The original tarballs are not included.
