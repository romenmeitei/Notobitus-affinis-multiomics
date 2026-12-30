# Step 49B | Phosphotransferase evidence in Leptoglossus phyllopus

## Results for the manuscript

In the comparative assembly GCA_041002905.1, MP000024 showed greater similarity to the Halyomorpha halys bbc reference XP_066904767.1 (326 identical residues over 419 jointly aligned sites) than to either human control. Within the 325 sites occupied by all 11 sequences in the filtered full alignment, MP000024 matched the H. halys reference at 267 sites, human CEPT1 at 202 and human CHPT1 at 179. Its pairing with the H. halys reference in three full-length maximum-likelihood analyses was absent from three domain analyses. The evidence supports a bbc-like phosphotransferase candidate with unresolved substrate specificity. The predicted protein starts with alanine, and neither boundary model identifies a canonical start.

MP000027 grouped with human SELENOI and, when included, Rhodnius prolixus R0123 in all six maximum-likelihood analyses. R0123 (JAA75719.1) is a putative sequence comparator, not an experimentally validated control. Relative to R0123, MP000027 had 239 identities in 375 aligned positions, including 130 in the 225 residues following its PF01066 match. The profile covers 86 of 154 model positions. The 16-residue N-terminal extension restores an initial methionine but leaves this profile span unchanged. These data support an EPT/SELENOI-like candidate and give no evidence for a simple truncation at residue 150. Both termini remain unverified by transcript data. Human SELENOI U387 aligns to a gap in MP000027. This establishes neither selenocysteine incorporation nor its evolutionary loss.

The four mapped aspartates are conserved in both candidates across boundary models. They cannot distinguish substrate use here. Keep both gene models provisional. These are comparative findings, not direct evidence for gene presence, expression or metabolic flux in Notobitus affinis.

## Sensitivity analysis

The primary evidence remains the Step 48 maximum-likelihood trees. The new exploratory check uses the same 11 tips throughout and neighbor joining with uncorrected amino acid mismatch distances after removing every column with any gap. The script resamples columns 1,000 times per view with replacement, randomizes tip order for ties and scores exact unrooted splits. All counts in distance_check.tsv after the three descriptive columns are out of 1,000. These counts are distinct from SH-aLRT and UFBoot. Views overlap and are not independent replications. Short regions, identical core sequences, a change in gap treatment and the simple distance model limit interpretation. The comparison does not isolate the effect of one method.

Full uses the 70% occupancy alignment. Matched and Outside partition that alignment using MP000024 positions 50–194 or their complement, assigning gaps by the preceding coordinate. Core uses the separately aligned domain panel at 70% occupancy. The four matrices contain 380, 145, 235 and 131 sites respectively. The gap-free subsets contain 325, 142, 183 and 106 sites. MP000027 + R0123 + human SELENOI appeared in 1,000/1,000 resamples per view. MP000024 + R0056 appeared 355, 449, 157 and 260 times respectively. Exclusive pairings of MP000024 with either human CEPT1 or CHPT1 never appeared. These frequencies cannot establish enzymatic specificity.

R0056 denotes CHOL_REF_0056 and R0123 denotes CHOL_REF_0123. CTRL_Q9Y6K0 is CEPT1, CTRL_Q8WUD6 is CHPT1 and CTRL_Q9C0D9 is SELENOI. identities.tsv uses the original unfiltered full alignment with pairwise gaps and nonstandard residues excluded. Regions are indexed by the candidate. last50 overlaps after. common_sites.tsv uses only shared sites from the smaller filtered panels. boundaries.tsv reports the alternative model status alongside both rows. The figures in Step 49 use the original primary trees.

## Reproduction and optional follow-up

From this extracted directory run bash run.sh on WS2 to test a common LG+G4 model across the four panels using the original IQ-TREE 3 workflow. The runner has been dry-tested only. This model is an analyst-selected sensitivity check, not the BIC winner in the original phosphotransferase runs. Keep results separate from the primary trees. The runner writes a new Step49B_ML directory and tar.gz. No earlier files are modified. Compare MP000024 + R0056 and MP000027 + R0123 + SELENOI across all four trees. Even a stable result does not establish substrate preference.

To independently regenerate the supplied tables in a separate working copy with Python and NumPy, run python3 check.py /path/to/Step47B_Phylogenetic_Curation.zip /path/to/Step47C.zip. Source hashes are in sources.sha256. The runner needs only the supplied files and IQ-TREE. For gene boundary validation, prioritize independent full-length transcripts spanning the 5′ start of MP000024 and the proposed extension and terminal exon of MP000027. Additional independently characterized insect comparators would be needed to strengthen functional annotation.

## Interpretation sources

NCBI Gene 36496 reports the Drosophila bbc relationship to both human CHPT1 and CEPT1. This record does not establish the activity of the Halyomorpha reference or of MP000024. https://www.ncbi.nlm.nih.gov/gene/36496

Human CHPT1 structural and biochemical work discusses the limits of transferring substrate selectivity across species. https://pubmed.ncbi.nlm.nih.gov/40435706/
