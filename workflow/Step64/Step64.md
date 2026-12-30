# Step 64 | Publication readiness of the Notobitus powder study

28 December 2026 · Targeted literature and journal review, with a new computational sensitivity analysis

**Decision — revise before submission.** The current material supports an analytical case study on annotation uncertainty in one archived powder extract. A Q1 food-composition or insect-biology paper remains high risk. The biggest gains would come from verifiable specimen records, independent material and controls addressing the source of the fatty amides. Drafting can proceed now.

**Working title if identification is documented**

*How solvent background and ion grouping affect lipid-class interpretation in a dual-polarity LC–MS/MS profile of Notobitus affinis powder*

If species documentation cannot be recovered, use the highest supported taxonomic level. If even genus is uncertain, describe the material as an archived insect powder of reported origin. Do not imply confirmed human consumption of this species from a genus-level record.

## What is distinctive

A [Manipur survey](https://doi.org/10.1186/s42779-022-00132-9) reports use of Notobitus at genus level. [ITIS](https://www.itis.gov/servlet/SingleRpt/SingleRpt?search_topic=TSN&search_value=996245) lists N. affinis. Neither identifies the analyzed powder. A targeted web search for Notobitus affinis, Nematopus affinis and Notobitus with Manipur, edible insects, metabolomics, LC-MS, lipid composition and nutrition did not locate a directly comparable species-level study. This was not a systematic review of all bibliographic databases. Avoid priority claims such as “first report”.

A [cricket-powder case study in Foods](https://doi.org/10.3390/foods12122331) combined NMR, FT-ICR MS and GC-MS, including choline quantification. A [multi-species study in Food Control](https://www.sciencedirect.com/science/article/abs/pii/S0956713526004640) described 142 authentic samples from 10 species. The latter is a comparator for design, not a prescribed sample count. The most credible contribution here is the feature-level demonstration of how solvent overlap, redundancy and a few intense ions change a class ranking. [Prior work on oleamide interference](https://doi.org/10.1038/s41598-020-59093-1) provides a reason to investigate the source. It does not establish contamination in this extract.

## New analysis for the manuscript

Of 1,240 retained positive-ion features, 28 were assigned to fatty amides at the archived probability threshold of 0.70. Lipid-like and organic-acid superclasses accounted for 27.99% and 15.42% of original positive-ion area, respectively. Removing the five signals selected in Step 62 changed those shares to 15.30% and 18.13% of remaining area. This was an extreme selection by signal area. Among the 126 five-feature subsets of nine flagged amides, it removed the largest area. Only 16 of 98,280 subsets drawn from all 28 removed at least as much signal.

| Exclusion pool | Five-feature subsets | Ranking reversals | Share |
|---|---:|---:|---:|
| Original 28 amides | 98,280 | 1,693 | 1.72% |
| Original nine flagged amides | 126 | 35 | 27.78% |
| After reviewed grouping, 27 amides | 80,730 | 4,917 | 6.09% |
| After grouping, eight flagged amides | 56 | 28 | 50.00% |

Every five-feature reversal included the erucamide-like POS_A_F1348. In the ungrouped inventory, no single or paired amide exclusion reversed the ranking. Three of 3,276 triples did. After reviewed grouping, removing F1348 and F1397 sufficed. Preserve the baseline and show the extreme case beside the exhaustive results. Do not present any fraction as a p-value, a contamination probability or a fraction of independent samples. These are post hoc, correlated, equally counted combinations of features with unequal biological plausibility. The grouped analysis removes a possible F1348 dimer before testing exclusions.

## Reviewer-facing limits

- One sample run and one solvent run per polarity were available. Numbers of source insects and pools remain undetermined. The 1,780 feature rows are ion records. The 222 spectral queries, 48 primary matches and four shortlisted ions address different evidence levels. No authentic-standard identity is established.
- Present putative protocatechuic aldehyde and GPC as validation targets. Preserve the two uric-acid-like features separately. Removing a single peak maximum reduced their areas by 67–71%. The m/z 104 signal may include GPC-derived material. Avoid a free-choline concentration, nutrient claim or pathway flux inference.
- The seven inferred protein candidates belong to Leptoglossus phyllopus. Omit the comparative trees from the core food-chemistry narrative. Separate them as a hypothesis-generating analysis if scientifically necessary.
- Exclude population-level statistics, sample classification and biological enrichment tests based on treating scans or polarity as independent samples.

## Target journals

1. **Foods — Food Analytical Methods section.** Best conditional fit for an authenticated food-matrix study with replicated material and improved quality controls. The [section](https://www.mdpi.com/journal/foods/sections/Food_Analysis) explicitly includes metabolomics. The [publisher's 2025 JCR announcement](https://www.mdpi.com/journal/foods/news-and-conferences/news/17176) reports Q1, Food Science & Technology, 39/187. Show that the result persists across independently prepared material or add an independent analytical benchmark.
2. **Insects.** The [publisher](https://www.mdpi.com/journal/insects) currently lists JCR Q1 in Entomology. Consider only with a verified taxon and a replicated biological contrast, for example a clearly documented life-stage comparison. A single powder and another species' reference genome are a weak fit.

These are publisher-reported category quartiles, not an acceptance prediction. Recheck the institution's required ranking system at submission. The existing draft addresses Metabolomics. Do not reuse that cover letter unchanged. Its [reviewer guidance](https://doi.org/10.1007/s11306-025-02349-6) also makes data access, analytical quality and identification rigor relevant.

## Prioritized work plan

| Priority | Gap | Action and evidence needed |
|---|---|---|
| 1 | Taxonomy and chain of custody | Recover identification record, identifier, voucher or linked specimen evidence, site/date, life stage, pool size, storage and permissions. Verify the powder-to-voucher link. Narrow the title if unavailable. |
| 2 | F1348 origin | Check injection sequence, existing process blanks and adjacent runs. If absent, compare full extraction blanks using the same consumables with solvent injections bracketing the sample. Include erucamide and oleamide standards. A matching spectrum alone cannot establish origin. |
| 3 | Biological generalization | Use independently sourced, authenticated specimens or defined pools with independent extractions. Define the experimental unit and primary outcome before selecting sample size using pilot variation. Randomize injection order and track pooled QC. |
| 4 | Identity and abundance | Compare authentic standards under matched LC–MS/MS conditions. Prioritize GPC, choline and protocatechuic aldehyde. Test GPC fragmentation at varied source settings. Quantitation additionally needs calibration, matrix checks, recovery and sample-mass normalization. |
| 5 | Computational-only pathway | Lock rules before applying them to an independent, licensed public LC–MS/MS dataset with matched blanks. Test the change in class rank and background sensitivity. Report mismatched acquisition conditions and all failures. Treat this as workflow validation, without transferring species conclusions. |
| 6 | Reproducibility and submission | Recover the exact conversion and feature extraction settings, acquisition method, QC records and library versions. Rebuild the positive and negative matrices from original files if possible. Prepare a repository manifest with raw and processed data, code, provenance and permitted reference content. No deposit has been made. |

The archived draft still contains 11 author-confirmation paragraphs covering the sample, LC–MS methods, processing, declarations and availability. Resolve them against primary records. Use [mQACC reporting recommendations](https://doi.org/10.1007/s11306-022-01926-3) to distinguish performed QC from missing controls. If new experiments are unavailable, prioritize the independent dataset test and a transparent single-extract case report.

## Computational audit

All Step 63 checksums passed. Rebuilding in a new directory reproduced the inventory, priority and summary TSV files byte for byte. This checks the derived reporting layer, not the entire vendor-to-feature pipeline.

Run python check.py with the bundled inventory.tsv using Python 3. Run python figure.py with Matplotlib to regenerate the figure. The calculations enumerate one to five exclusions by feature ID. The flagged pool is the union of persistent blank signals and the earlier 14-feature review flag, restricted to predicted fatty amides. The original five are F1348, F1357, F0933, F1329 and F1397. The reviewed scenario keeps the archived within-polarity representative. A reversal occurs when excluded area exceeds the original gap between the two leading assigned superclasses within that scenario. Both divide by the same remaining area. See subsets.tsv for counts, influence.tsv for membership in reversing five-feature sets and minimal.tsv for reversing sets for which no single member can be restored without losing the reversal.
