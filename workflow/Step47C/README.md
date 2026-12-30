# Step 47C | Comparative Kennedy pathway candidates

These are exploratory inputs for Leptoglossus phyllopus GCA_041002905.1. No trees have been inferred here. Run bash run.sh from the extracted folder on WS2 with IQ-TREE 3 in PATH. A new Step48 directory holds logs, models, unrooted trees and commands. The runner creates a tar.gz after all 15 distinct jobs complete. A dry run prints names only. The original Step47B ZIP is required only to regenerate the data with python3 build.py /path/to/archive.zip.

## Design

The build checks the supplied package manifest and matches full sequences to the curation records. It subsets the existing genomic MAFFT alignments using the earlier gene selection, retaining 16 insect representatives across five species, ten human controls and seven candidates. It excludes 36 alternate records and eight held sequences. Drosophila eas P54352 matches CHOL_REF_0012 and counts once. Group IDs are provisional. Separate identifiers do not guarantee distinct loci. See membership.tsv and species.tsv.

The working primary matrices are Kinase_Full_70, Cytidylyltransferase_Primary_70 and Phosphotransferase_Full_70. Use the remaining matrices to check sensitivity to region, column occupancy and reference selection. Occupancy is recalculated after subsetting. Keep columns with at least 70% or 80% standard amino acids. Map native U387 in CTRL_Q9C0D9 to unknown X only in derived tree inputs before filtering. No X survives. See columns.tsv and alignment_qc.tsv. The two primary cytidylyltransferase thresholds produce identical matrices, so the runner skips one. The four-sequence secondary domain is archived for architecture review only.

Reduced cytidylyltransferase panels omit CHOL_REF_0066 because its source labels conflict. FlyBase identifies Drosophila Pcyt2 as choline-phosphate cytidylyltransferase (https://flybase.org/reports/FBgn0035231). Do not use it as an ethanolamine control. Reduced phosphotransferase panels omit Rhodnius CHOL_REF_0045 (same core as 0050) and 0123 (61.04% model coverage). This jointly tests sampling and resulting column selection. Do not interpret identical core tips as resolved splits.

## Interpretation

core_identity.tsv uses unfiltered core or primary domain alignments and excludes pairwise gap columns. Denominators differ. The screen is descriptive. For each candidate compare the nearest supported clade across matrices, recording SH-aLRT and ultrafast bootstrap separately. Inspect composition warnings and support for competing branches. Treat unstable placement as unresolved. Matrix comparisons reuse sequences and are not independent replicates. Seek additional independently annotated hemipteran references distinguishing CHPT, CEPT and ethanolamine phosphotransferases before naming those loci. MP000027 covers only 55.84% of PF01066. A match to human SELENOI cannot establish selenocysteine incorporation. No candidate establishes activity or the presence of a Notobitus gene.

Commands use ModelFinder, 1000 SH-aLRT replicates, 1000 ultrafast bootstrap replicates with BNNI, two threads per sequential job and a fixed seed. See https://iqtree.github.io/doc/Command-Reference.
