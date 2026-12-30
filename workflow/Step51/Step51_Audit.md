# Publication-readiness audit | Notobitus affinis

**27 December 2026 · Decision: revise before submission.** Draft the descriptive metabolomics paper now. Keep the comparative phylogeny as a clearly bounded hypothesis in the supplement. Delay a nutrition or pathway-activity claim until there is direct evidence.

## What is defensible

The evidence supports a dual-polarity profile of the archived powder extract, 1,780 analytical features and 16 prioritized annotations. The choline-like feature ranks first among 12 prioritized positive-ion features and ninth among all 1,240 positive-ion features. Its 1.621% is an instrument response within positive mode. The archived sample-to-blank XIC ratio of 440.6 supports sample enrichment but cannot establish chemical identity. The label remains putative.

Trapezoidal integration of all 16 exported MZmine segments in minutes agreed with archived peak areas to within 0.000012% relative difference. All 16 percentages agree with the corresponding sums of retained areas. This confirms consistency of exported values. It does not independently validate raw acquisition, peak picking, blank correction, stability or metabolite identity. Seven segments have only one recorded point at or above half maximum. See area_check.tsv.

## The most important analytical issue

![Exported peak segments](Apex_check.png)

Choline-like POS_A_F0006 and glycerophosphocholine-like POS_A_F0041 peaked at 0.49537 and 0.53255 min. The difference is 2.23 s, one exported sampling interval. At the choline apex the GPC trace was 38.7% of its own maximum. At the GPC apex the choline trace was 30.0% of its own maximum. Each has only one point at or above half maximum. These are detected segments without a matched blank trace, not complete raw chromatograms. The distinct maxima do not establish baseline resolution.

The most intense product in the experimental GPC MS/MS export was m/z 104.10701487, only 0.856 ppm from the putative choline precursor at 104.10710398. This is a collision-induced product. Its presence cannot establish that fragmentation occurred before precursor selection. The offset maxima also caution against assigning the entire choline signal to a GPC fragment. The relative contributions cannot be calculated from these exports. A related example of source-generated choline ions from LPC is reported in [this preprint, figure supplement](https://www.biorxiv.org/content/10.1101/2022.11.27.517422v1.full.pdf#page=25). That example concerns a different matrix and precursor.

**Decision test.** Review full-run traces for m/z 104.1071 and 258.1104 from the same sample and blank injections, with scan times and integration limits. Compare authentic choline alone, GPC alone, a mixture and a matrix spike under the same LC conditions. Check whether the GPC-only injection generates an m/z 104 signal at its retention time and whether that signal changes with source conditions. If unresolved, retain the ion-level description and use a better-resolved targeted assay before reporting free choline. A high library cosine or sample-to-blank ratio alone cannot settle the origin of the ion.

## Corrections to Step 50

- Keep 2.441% as a supplementary descriptive sum of four selected ion areas only. Do not present it as an independent chemical pool. The 3.358% alternative follows removal of 14 flagged signals from the denominator. It does not strengthen the evidence for a larger choline content.
- Label choline, GPC and the two LPC assignments putative. Keep LPE assignments tentative. The LPC annotations do not resolve double-bond geometry. The LPE 18:1 formula/adduct conflict remains open.
- Only putative choline among the eight illustrated pathway nodes appears in the priority inventory. Other nodes were not prioritized. Absence from the inventory does not imply biological absence.
- Keep the seven gene models attributed to Leptoglossus phyllopus (GCA_041002905.1). These data cannot demonstrate a pathway in Notobitus. The PCYT2-like and EPT-like placements are useful hypotheses. Preserve the unresolved start of MP000024, substrate uncertainty and partial domain match of MP000027. No additional tree search resolves those evidence gaps.
- Prefer “comparative genomic context” to “integrated multiomics validation.” The samples and genome come from different species. Remove any claim of species-wide enrichment, dietary contribution, gene expression, pathway activity or flux.

## Submission priorities

| Priority | Evidence gap | What would close it |
|---|---|---|
| 1 | The archived draft contains author-confirmation placeholders. | Verify locality, date, source, identifier, voucher or traceable record, permissions where applicable, specimen count, pooling, storage and actual independent biological units. Report unknowns explicitly. |
| 2 | The extraction and acquisition methods are incomplete. | Recover mass, solvent, extraction and dilution details, LC column and gradient, MS settings, scan rate, sequence order, blanks, QC placement and technical variability. State the controls actually used. |
| 3 | The high-ranking ion may have multiple sources. | Resolve the choline/GPC question above or narrow the title and outcome to exploratory ion annotation. Review the other five sparsely sampled peaks as well. |
| 4 | The archive does not establish biological replication. | For species-level claims, obtain independent authenticated samples or lots and report their variation. Keep biological units distinct from injections, ion modes and different preparations. Choose sample size from the intended precision and observed variance. |
| 5 | Public accessions were placeholders in the supplied manuscript. | Link raw and open files, blanks, sample map, MZmine parameters, spectra, scripts, versions and checksums. Verify accession access before submission. Explain conditional positive-mode provenance. |
| 6 | Nutritional interpretation requires quantitative evidence. | For a composition paper, validate calibration, recovery, precision, matrix effects and quantification limits using suitable standards. Report mass per defined fresh or dry sample basis. Distinguish free from total choline. |

If identity or sampling records cannot be recovered, reconsider a species-specific title. If the primary goal is mechanistic biology, prioritize species-matched material and direct intermediate measurements before expanding the comparative analysis.

## Novelty and journal fit

A targeted web review used “Notobitus affinis” with metabolomics, LC-MS, choline, edible insect, bamboo bug, lipid and nutrition terms. It located taxonomic records but no directly matching LC–MS/MS study in the returned results. This was a limited search without exhaustive synonym, regional thesis or subscription database coverage. Avoid an absolute first-report claim. [Published cricket profiling](https://pmc.ncbi.nlm.nih.gov/articles/PMC10297444/) already includes choline, so its occurrence in edible insects is not the novelty. The strongest contribution is a traceable, confidence-qualified profile of an authenticated and relatively understudied material.

**Preferred applied route.** [Journal of Insects as Food and Feed](https://brill.com/fileasset/downloads_products/Author_Instructions/JIFF.pdf) after verification of edible use, independent sampling and targeted composition data. [SCImago](https://www.scimagojr.com/journalsearch.php?clean=0&q=21100830759&tip=sid) lists Q1 in Insect Science for 2025. This is a category-specific SJR assessment, not a JCR designation or an acceptance forecast.

**Alternative data route.** [Scientific Data](https://www.nature.com/sdata/submission-guidelines) only if the public dataset, analytical controls and documentation support reuse beyond this single case. A limited sample base weakens that case. [SCImago](https://www.scimagojr.com/journalsearch.php?clean=0&q=21100451321&tip=sid) lists Q1 in Library and Information Sciences for 2025. See [repository guidance](https://www.nature.com/sdata/policies/repositories) and [mQACC reporting recommendations](https://pmc.ncbi.nlm.nih.gov/articles/PMC9420093/). No journal ranking substitutes for an appropriate design.

## Suggested wording for the draft

**Working title pending specimen verification**

Dual-polarity LC–MS/MS profiling of *Notobitus affinis* powder with confidence-graded annotations of choline-associated ions

**Results**

Among 1,240 retained positive-ion features, a putative choline ion (m/z 104.1071) ranked ninth by integrated area and accounted for 1.621% of the total positive-ion area. A putative glycerophosphocholine feature contributed 0.648%. The two peak maxima were separated by one recorded sampling interval. Because the glycerophosphocholine product-ion spectrum also contained a dominant ion at m/z 104.1070, a contribution from in-source fragmentation could not be excluded. We therefore report relative ion responses and leave free choline concentration unresolved. Comparative protein candidates from *L. phyllopus* provide hypotheses for future work in *N. affinis*.

## Reproduction

Use python3 check.py followed by the three ZIP paths in the order in sources.tsv. The script requires Matplotlib. The chromatogram file supplies detected peak segments, the submission package supplies experimental MS/MS peaks and the publication audit supplies the feature inventory. The code regenerates the table and figure. The manuscript review used the supplied Step50.md and the draft inside the submission package.
