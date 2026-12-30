# Step 61 | Lipid subclasses and structural evidence

## Recommended interpretation

The positive-mode profile of the Notobitus affinis powder extract contains a prominent fatty-amide-like signal whose origin remains unresolved. Limit the claim to measured ion response. The lipid ranking depends on which background-sensitive signals are retained. Avoid claims of dietary lipid abundance, endogenous fatty amides or confirmed structures. Keep all original features for traceability.

## Suggested Results text

At a CANOPUS ClassyFire superclass probability threshold of 0.70, 41 positive and six negative features were classified as lipid-like. In positive mode, 32 fatty acyl features accounted for 23.52% of total area. Of these, 28 predicted fatty amides contributed 22.96% of total area and 82.04% of lipid-like area. Glycerolipids and glycerophospholipids accounted for 1.049% and 0.171% of total positive area, respectively. In negative mode, two predicted glycerophospholipid features contributed 1.260% of total area, three fatty acyl features contributed 0.978% and one feature without a passing class contributed 1.327%.

Removing the erucamide-like feature and its possible dimer reduced the lipid-like share from 27.99% to 19.80% of remaining positive area. Lipids still ranked first. When only the eight predicted fatty amides with persistent blank signals were removed from the original inventory, organic acids and derivatives ranked first (18.12%), followed by lipid-like molecules (15.35%). Removing all 28 predicted fatty amides left 5.03% of the original positive area assigned to other lipid-like features, equivalent to 6.52% of the remaining area. This last test measures dependence on a subclass and does not imply all amides are contaminants.

## Reconciling Step 60

The earlier global blank filter also removes large signals from competing classes. Lipids led under all 35 original configurations. Fatty amides comprised 68.98–82.54% of retained positive lipid-like area across those configurations. Omitting the retained fatty amides in each configuration changed the leading assigned superclass to organic acids and derivatives in 33 cases and organic nitrogen compounds in two. Configurations reuse the same data. Their counts are descriptive. Targeted exclusions are exploratory and intentionally asymmetric.

## Structural audit

Of 41 positive lipid-like features, 25 passed the library screen. Seven had one passing connectivity key, five had multiple keys and 13 had only unkeyed matches. Five best keyed matches agreed with the first structure prediction. Four of these had persistent blank signals. The other, POS_A_F0947, had two passing keys. None of the six negative lipid-like features passed the primary screen. No feature meets all three conditions of one passing key, agreement with the first structure prediction and no persistent blank flag. This cross-check is descriptive, not a formal identification standard.

| Feature | Observations | Reporting decision |
|---|---|---|
| POS_A_F1348 / F1357 | Erucamide-like match and possible protonated homodimer. Same sample apex, corrected trace correlation 0.976. F1357 yielded m/z 338.34269 in 6/6 blocks. Together they contributed 10.20% of original positive area. | Treat as one provisional group for interpretation. F1348 has persistent solvent signal. Source unresolved. |
| POS_A_F0933 | Oleamide was the top candidate among 12 passing connectivity keys. Persistent blank flag. | Retain at fatty-amide level. |
| POS_A_F0947 / F0941 | Sample apex 8.4953 min, corrected correlation 0.99977, spacing 18.01067 Da. F0947 yielded a product near F0941 in 3/6 blocks. | Tentative MAG 16:0 for F0947. Possible water loss for F0941. Avoid counting two independent MAG species. No glycerol position assigned. |
| POS_A_F0796 / F0651 | Both gave m/z 184.07332 and 104.10710 in 3/3 blocks each. The first has a connectivity mismatch and the second only unkeyed spectral support. | Retain tentative LPC 18:1 and LPC 16:1. No positional or double-bond geometry claims. |
| NEG_A_F0187 / F0007 | F0187 has a provisional cross-mode relationship to LPC 16:1 and an adduct discrepancy. F0007 gave m/z 140.01182 in 3/6 blocks. | Keep class-level evidence. Avoid additional species counts. |

The following contextual checks sit outside the 47-feature ClassyFire lipid set. POS_A_F0041 remains putative GPC. Its m/z 104 product occurred in 6/6 blocks. POS_A_F0629 showed a 141.01909 Da loss in 4/4 blocks. NEG_A_F0198 showed m/z 281.24860 and 196.03803 in 3/3 blocks. The two LPE candidates retain disagreement between ClassyFire and NPC. Keep both tentative and separate from the fixed superclass subtotal.

## Methods and limits

Class and subclass labels use the Step 58 threshold of 0.70. All percentages use integrated peak areas, separately by polarity. Representative filtering uses Step 60 decisions. In consensus runs any conflicting assigned labels within a group suppress its label at that level. The script checks retained counts and lipid shares for all 70 mode-specific rows. The figure uses the original ungrouped inventory. Panel A separates amides from other fatty acyls. Panel B uses the remaining denominator for each independent exclusion. Persistent means the archived persistent blank flag and flagged means membership in the earlier 14-feature review list.

Selected archived spectra were screened for the listed product masses and precursor offsets within 10 ppm of the product and at least 1% of the block maximum. The absolute and water-loss probes for F0947 can detect the same ion. Count the block once. Probes were chosen during exploratory review and are not independent proof of structure or source fragmentation. Sample apex times and correlations in the pair review come from links.csv. Inventory times are aligned feature times. No new experimental standards or replicates were available.

For source attribution, prioritize a full procedural blank using the same extraction materials, a solvent control and authentic standards for the leading fatty amides. Labware-derived oleamide has been documented elsewhere. The present data cannot establish its source. See [Scientific Reports](https://doi.org/10.1038/s41598-020-59093-1) and [Lipidomics Standards Initiative rules](https://lipidomicstandards.org/general-rules/).

## Files and reproduction

Run **py -3.12 analyze.py** in this folder with pandas, NumPy and Matplotlib. All computational inputs are included. inventory.tsv and spectral.tsv carry the original evidence. queries.zip contains the 12 selected Step 54 query files. links.csv and reference.tsv contain archived relationships and Step 60 summary results. The bundled decisions.tsv consolidates complementary positive and negative columns that shared column names in the Step 60 export. Each row had exactly one populated entry per pair.

Use lipid_review.tsv for individual features, profiles.tsv for class and subclass breakdowns, sensitivity.tsv for paired exclusion tests, amide_exclusions.tsv for exact omitted IDs, links_review.tsv for potential ion relationships and product_checks.tsv for individual probe outcomes. Step61.svg is editable.
