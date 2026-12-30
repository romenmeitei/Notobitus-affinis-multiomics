# Step 49C | Phosphotransferases in Leptoglossus phyllopus

## Suggested manuscript text

Across four fixed-model analyses (LG+G4), MP000027 grouped with human SELENOI and a Rhodnius prolixus comparator (R0123) with 100% SH-aLRT and 100% ultrafast bootstrap support. This three-sequence grouping also appeared with 100/100 support in all four earlier phosphotransferase analyses containing R0123. When R0123 was excluded in the two reduced analyses, MP000027 paired with SELENOI (99.7–100/100). Relationships within the three-sequence group varied. We therefore describe MP000027 as EPT/SELENOI-like without inferring one-to-one orthology, selenocysteine incorporation or catalytic function.

MP000024 paired with the Halyomorpha halys bbc reference R0056 under LG+G4 in all four alignments. Only the 380-site full alignment met both working support thresholds (97.8/96). Support was lower for the matched region (89.9/68), the complementary region (96.3/93) and the separately aligned core (90.2/62). The same 131-site core lacked this pair under the previously selected MTZOA+G4 model. None of the ten analyses paired MP000024 exclusively with either human CHPT1 or CEPT1. We retain a provisional bbc-like phosphotransferase annotation with unresolved substrate specificity.

## Interpretation and checks

The ten trees reuse underlying data. Their agreement measures sensitivity, not independent replication. These analyses use the comparative genome GCA_041002905.1 and provide no direct genomic evidence in Notobitus affinis. Keep MP000024's unresolved start and MP000027's provisional N-terminal extension explicit. Integrate only broad comparative pathway evidence with the separate metabolomics data.

Support is SH-aLRT / UFBoot (%) with working thresholds of 80 and 95. The four fixed runs used 11 sequences, 1,000 replicates of each support procedure and BNNI. Matched is the part of the filtered full alignment spanning MP000024 residues 50–194. Outside is its complement. Core is a separate domain alignment. The full and core inputs correspond to the earlier 70% occupancy, unreduced panels. Unweighted Robinson–Foulds distances between model treatments were 2/16 (full) and 8/16 (core). The seed also changed, so the comparison does not isolate model effects from search variation.

No composition test failed. The fixed full search reported an unusually long NNI search and completed. R0045 and R0050 were identical in the fixed matched and core alignments. The fixed outside tree has a near-zero internal branch separating R0045 and R0050 together from the remaining tips (0/100). That warning concerns a different edge from the SELENOI group. Do not interpret the internal order of the latter as stable. The outside tree pairs MP000027 directly with human SELENOI at only 34.3/54.

## Files and reproduction

support.tsv summarizes exact unrooted splits. Absent means the tips occur but the exact grouping is missing. Not sampled means one or more requested tips are missing. R56 and R123 denote CHOL_REF_0056 and CHOL_REF_0123. MP24 and MP27 denote MP000024_RECONCILED and MP000027_RECONCILED. Human controls Q9C0D9, Q9Y6K0 and Q8WUD6 correspond to SELENOI, CEPT1 and CHPT1. See splits.tsv for every internal branch and audit.tsv for original commands and warnings. The Newick files preserve IQ-TREE branch lengths.

Run python3 analyse.py /path/to/Step48_m258ntvC.tar.gz /path/to/Step49B_ML_oOTROeCT.tar.gz in an empty working directory containing the script. The Python standard library suffices. The script writes the tables and trees, and prints the topology distances. The supplied archive hashes are in sources.tsv.
