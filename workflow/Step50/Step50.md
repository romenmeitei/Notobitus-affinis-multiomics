# Choline-associated signals in Notobitus affinis and Kennedy pathway candidates in Leptoglossus phyllopus

## Results for the manuscript

In the *Notobitus affinis* extract, the putatively annotated choline feature (m/z 104.1071, [M]⁺, retention time 0.495 min) ranked first among 12 prioritized positive-ion annotations and ninth among 1,240 retained positive-ion features. Its integrated area accounted for 1.621% of the positive-ion signal. The archived sample-to-blank extracted-ion area ratio was 440.6. Choline eluted early and had a narrow peak. The archived spectral verification reported eight matched fragments and a cosine similarity of 0.874. Putative glycerophosphocholine (GPC) contributed 0.648%, and putative lysophosphatidylcholine (LPC) 18:1 and 16:1 contributed 0.089% and 0.083%, respectively. Together, the four representative features contributed 2.441% of the retained positive-ion signal. Tentative lysophosphatidylethanolamine (LPE) 16:1 contributed 0.047% of positive-ion signal and tentative LPE 18:1 contributed 0.109% of negative-ion signal.

Comparative analysis of *Leptoglossus phyllopus* (GCA_041002905.1) identified seven protein candidates spanning the three enzyme families of the Kennedy pathway. All four kinase trees separated the ETNK-like candidate MP000006 from the CHK-like candidates MP000004 and MP000005. All five cytidylyltransferase trees placed MP000017 with PCYT2 and Pect references, with MP000013 on the PCYT1 side. Both broad splits received 100% SH-aLRT and 100% ultrafast bootstrap support in their respective analyses. The immediate placement of MP000013 was weakly resolved. MP000027 consistently grouped with SELENOI and the *Rhodnius* comparator when both were present. MP000024 showed a model- and region-sensitive association with an insect bbc reference. Its substrate specificity remains unresolved.

## Interpretation

Only choline among the eight canonical substrate, intermediate and product nodes drawn in the figure appears in the 16 priority annotations. The list contains no priority assignment for phosphocholine, CDP-choline, phosphatidylcholine (PC), ethanolamine, phosphoethanolamine, CDP-ethanolamine or phosphatidylethanolamine (PE). This inventory-level observation cannot establish biological absence. GPC and LPC are related to PC turnover, and LPE is related to PE turnover. These lipids cannot substitute for direct identification of intact PC or PE or establish the direction of synthesis or degradation. The two datasets concern different species. They support a comparative hypothesis for future testing, without demonstrating a complete or active pathway in *N. affinis*. No inference about dietary choline content, gene expression, metabolic flux or population-level enrichment follows from these observations.

## Methods and checks

The analysis used Publication_1780_Feature_Evidence.csv and Publication_16_Priority_Annotations.csv from the final publication audit. We summed integrated areas separately for positive and negative ions and checked all 1,780 percentages against the supplied table to within 10⁻⁹ percentage points. The respective sums were 3,686,840.981843 and 1,181,210.356426 area units. Ranks are 1 plus the number of features with a larger area within polarity. We selected free choline, GPC and two LPC annotations for a descriptive choline-related subtotal. No response-factor correction was applied. The subtotal is an instrument-signal summary, not a choline equivalent, concentration or percentage by mass.

Each representative contributed once. Additional features POS_A_F0042 (GPC group G0001) and NEG_A_F0187 (LPC 16:1 group G0004) were excluded from the subtotal. The archived blank category was “no raw blank match” for GPC and LPC 16:1. Their missing ratios were left unassigned. The LPC 18:1 sample-to-blank ratio was 91.93. None of the six plotted features was flagged as persistent in blanks. The archived independent MS/MS panel covered choline, GPC (cosine 0.991, 10 fragments) and LPC 18:1 (0.918, seven fragments) among the six plotted signals. Restricting the subtotal to these three features gave 2.358%. LPC 16:1 lacked an independently rescored panel. Lipid positions and double-bond geometry remain unresolved. LPE 18:1 carries formula/adduct ambiguity. None of the priority identities was confirmed with an authentic standard.

As a separate sensitivity calculation, we removed the 14 flagged positive-ion records in the background audit from the full positive-ion denominator. None belonged to the four-feature subtotal. The same numerator (89,988.6635) then represented 3.358% of the smaller denominator (2,679,704.735243). The change is arithmetic. The flagged features are not established contaminants. We retained 2.441% as the primary estimate. Previously reported upstream positive-mode dependencies remain conditional. We used archived spectral checks and did not repeat raw-file conversion, peak extraction or spectral matching. This is a descriptive analysis with no biological replication inferred from feature counts.

The phylogenetic summary draws on Step 49 and Step 49C. The 15 original trees and four fixed-model sensitivity trees reuse sequences. Support refers to individual unrooted splits. The 16-residue alternative extension of MP000027 left PF01066 model coverage at 55.84%. Its family relationship does not establish selenocysteine incorporation. MP000024 lacks a verified canonical start. Both candidates require transcript evidence to establish their coding boundaries.

## Figure legend

**Figure. Choline-associated signals and comparative Kennedy pathway candidates.** A, representative LC–MS/MS features in *N. affinis*. Bars and ranks use separate positive- and negative-mode denominators. B, simplified canonical pathways with candidate protein families inferred in *L. phyllopus*. Green shading identifies a corresponding priority annotation in the separate metabolomics dataset. Arrows denote reference chemistry. Cofactors and diacylglycerol are omitted for clarity. Terminal placements are provisional and do not imply exclusive substrate use.

## Next validation priorities

1. Check choline with an authentic standard, retention time, fragmentation, matrix-matched calibration and an isotope-labelled internal standard in independently collected biological samples.
2. Target phosphocholine, CDP-choline and representative intact PC species to test the choline branch more directly. Include ethanolamine-branch counterparts for comparison.
3. Obtain species-matched transcript or genome evidence before assigning these loci to *N. affinis*. Check the start of MP000024 and both proposed MP000027 boundaries in *L. phyllopus*.

## Reproducibility and sources

Run python3 recalculate.py with the publication audit ZIP and background sensitivity ZIP as positional arguments, then python3 draw.py with Matplotlib installed. The enclosed TSV tables allow figure regeneration without the original archives. sources.tsv provides file hashes. The phylogeny folder contains derived tables and original matrix names. Core and full gene-tree sensitivity results were interpreted separately. The diagram uses a manually curated mapping recorded in pathway.tsv.

- PC synthesis and remodeling. https://pmc.ncbi.nlm.nih.gov/articles/PMC4821435/
- CDP-ethanolamine route. https://pmc.ncbi.nlm.nih.gov/articles/PMC3979399/
- Phospholipid remodeling. https://pmc.ncbi.nlm.nih.gov/articles/PMC7008953/
- Drosophila bbc annotation. https://www.ncbi.nlm.nih.gov/gene/36496
- Drosophila Pcyt2 nomenclature. https://flybase.org/reports/FBgn0035231
