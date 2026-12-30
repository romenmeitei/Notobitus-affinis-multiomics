# Step 49 | Kennedy pathway comparative phylogeny

## Results for the manuscript

In the comparative genome of *Leptoglossus phyllopus* (GCA_041002905.1), all four kinase trees separated MP000006 and ethanolamine kinase references from MP000004, MP000005 and choline kinase references (SH-aLRT/UFBoot, 100/100 throughout). MP000004 paired with the *Rhodnius prolixus* reference R0080 (98.4–99.1/99–100), and MP000006 paired with *Halyomorpha halys* R0120 (99.4–99.9/100). The two CHK-like candidates did not resolve into individual human CHKA and CHKB orthologues. Their duplication history remains uncertain.

All five cytidylyltransferase trees separated MP000017, the two insect Pect comparators and human PCYT2 from the remaining sequences (100/100). MP000013 fell on the PCYT1 side. Its immediate placement was poorly resolved, including a near-zero branch with 0/29 support in the primary-domain tree. The two-domain architecture of MP000017 provides additional context for a PCYT2-like assignment. Its specific pairing with R0075 had only 73–85% ultrafast bootstrap support.

All six phosphotransferase trees placed MP000027 on a branch with human SELENOI and, when present, R0123 (99.7–100/100). This supports a SELENOI-like sequence relationship. Its partial PF01066 coverage (55.84%) warrants review of the gene model. The results establish neither selenocysteine incorporation nor substrate use. MP000024 paired with R0056 in all full-length analyses (95.9–97.2/92–96), meeting both support criteria in two. The pairing disappeared in all core analyses. Human CEPT1 and CHPT1 formed a pair in all six trees, excluding MP000024. A specific CEPT1 assignment is unresolved.

## Figure legend

Maximum-likelihood topologies of kinase (A), cytidylyltransferase (B) and phosphotransferase (C) candidates in *L. phyllopus*. Panels use the curated full-length alignments for A and C and the primary domain for B, after filtering at 70% occupancy. Teal diamonds mark candidates, blue circles indicate human controls and dark circles represent insect references. R#### denotes CHOL_REF_####. Numbers show SH-aLRT and ultrafast bootstrap percentages in that order. Bold labels meet both descriptive thresholds. Branch lengths are schematic and the leftmost junction carries no rooting assumption. The Newick files retain estimated branch lengths.

## Methods and limitations

IQ-TREE 3.0.1 used ModelFinder with BIC, 1,000 SH-aLRT replicates, 1,000 ultrafast bootstrap replicates with BNNI, and seed 47048. The Step 47C primary matrices were retained. Each split was compared as an unordered bipartition. Support thresholds of 80% and 95% follow the IQ-TREE single-gene guidance (https://iqtree.github.io/doc/Frequently-Asked-Questions). A split supports a grouping, never every nested edge. Companion matrices reuse sequences and are sensitivity checks rather than independent replications. Reduced sets omit R0066 for cytidylyltransferases or R0045 and R0123 for phosphotransferases, with occupancy recomputed. No sampled outgroup establishes rooting. These are exploratory family placements. Direct evidence in *Notobitus affinis*, enzyme activity, metabolite concentration, and pathway flux require separate evidence.

All 15 searches completed. No sequence failed the reported composition screen. Four runs logged five unusually long NNI searches in total. Four cytidylyltransferase runs flagged one near-zero internal branch each. R0045 and R0050 are identical in two phosphotransferase core alignments. Avoid resolving those tips. MTZOA+G4 was the BIC choice in the three core phosphotransferase runs and provides no evidence for mitochondrial origin. Before narrowing MP000024, add independently annotated insect CHPT/CEPT and ethanolamine transferases and test model sensitivity on the same alignments. Prioritize independent gene-model review for MP000027.

Pairwise Robinson–Foulds distances compare unique nontrivial splits after restriction to shared taxa, without support filtering. Kinase distances were zero in all six comparisons. Cytidylyltransferase distances ranged from zero to six. All nine full-versus-core phosphotransferase comparisons had distance eight, while all six within-region comparisons had distance zero. Inspect topology_RF.tsv for denominators. Log likelihoods across different alignments are not directly comparable.

## Reproduction

From the extracted Step49 folder run `python3 analyse.py /path/to/Step48_m258ntvC.tar.gz` with matplotlib installed. The code expects the supplied IQ-TREE Newick format. It regenerates the figures and audit tables using membership.tsv. The original archive is needed only for regeneration. In placements.tsv, MP4 means MP000004_RECONCILED and R80 means CHOL_REF_0080, with analogous abbreviations. Absent means no such edge was present. All branch lengths and split memberships are available in bipartitions.tsv.
