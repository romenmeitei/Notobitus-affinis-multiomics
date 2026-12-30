# Step 57 | What survives exclusion of m/z 104?

**Editorial decision.** Lead with the putative glycerophosphocholine (GPC) and lysophosphatidylcholine (LPC) annotations in the *Notobitus affinis* powder extract. Retain the choline-like feature in the analytical inventory with a source-ambiguity flag. Exclude it from the primary interpretive subtotal. Present the *Leptoglossus phyllopus* analysis as comparative context, preferably in a separate section or supplement.

## Suggested Results text

Four representative choline-associated ions contributed 89,988.66 area units (2.441% of retained positive-ion area). All six local MS/MS events meeting the m/z 104.1071 product criterion selected m/z 258.11044, consistent with putative GPC. Because a contribution from in-source fragmentation could not be excluded, we omitted m/z 104.1071 from the subtotal. The remaining three features contributed 30,229.53 area units (0.820%), a 66.4% reduction. Putative GPC accounted for 79.1% of the remaining subtotal. LPC 18:1 and LPC 16:1 together contributed 0.171% of retained positive-ion area. Excluding LPC 16:1 because its passing spectra lacked a connectivity key left 0.737% for GPC and LPC 18:1.

The original priority list contained one conditional assignment among the eight canonical compounds in the two mapped Kennedy pathway branches. No direct assignment remained after exclusion of the choline-like feature. This finding concerns annotation coverage in the priority list. It does not establish absence in the specimen. GPC and LPC provide lipid context but do not identify intact phosphatidylcholine or show the direction of lipid turnover.

## Comparative results

The seven reconciled candidates belong to *L. phyllopus* assembly GCA_041002905.1. They represent seven loci across three families. The archived domain-context audit supported 134 of 158 reference comparisons and left 24 unresolved. Comparisons can share sites. The broad ETNK–CHK split appeared in four of four kinase matrices and the PCYT2–PCYT1 split in five of five cytidylyltransferase matrices, each with 100% SH-aLRT and 100% ultrafast bootstrap support. These are sensitivity runs on shared sequences. MP000013's immediate placement remains uncertain.

MP000027 grouped with SELENOI and the Rhodnius comparator in all eight terminal-enzyme analyses containing the full trio. Its partial domain and uncertain boundary limit functional inference. The MP000024–R56 split appeared in all three selected full-length analyses and none of the three selected core analyses. The fixed core result had 62% ultrafast bootstrap support. Its substrate preference remains unresolved. Neither placement demonstrates a complete pathway, expression, synthesis or flux in *N. affinis*. Removing a metabolite cannot validate or invalidate protein placements in another species.

## Sensitivity and limits

- The fixed denominator is the sum of all 1,240 positive-ion feature areas (3,686,840.981843). Each of the four distinct representative groups contributes once. Excluding m/z 104 from both numerator and denominator produces 0.833%. Separately removing 14 background-flagged features from the denominator gives 1.128%. Neither choice changes the three-feature numerator. Negative-mode signals were kept separate.
- GPC has the strongest residual support among the tested references. At fixed energy 20, 19 of 37 initially passing records retained the matching criteria after two dominant-ion windows were removed. GPC was also sensitive to chromatographic sampling. Removing its apex scan reduced its area by 42.7% in the prior stress test. Reference counts are library-dependent.
- LPC 18:1 had one passing connectivity key, different from the top structure prediction. None of six fixed-scan reference records passed after two ion removals. LPC 16:1 had a passing spectral match without a usable connectivity key. Restrict both to tentative lipid species. No positional or geometric assignment is justified.
- Removing GPC as well as m/z 104 leaves only the two tentative LPC annotations. The substantive evidence therefore depends strongly on GPC. Do not use signal fractions as concentration, dietary composition, or a choline-equivalent total. One powder run and one solvent run cannot support population inference. The exclusions are exploratory and no authentic-standard confirmation is claimed.

## Reproduction and figure

Run **py -3.12 analyze.py** from this extracted directory with pandas, NumPy and Matplotlib installed. All required input tables are included. The analysis recalculates descriptive areas and audits prior results without refitting trees or reprocessing raw spectra. The optional extract.py reconstructs inputs/areas.tsv from the original publication audit and background sensitivity ZIPs in that order. SHA256SUMS covers the packaged files except itself.

The inputs directory includes Step 50 signal and curated pathway mappings with Step 43 and 49 series comparative tables, Step 52 apex stress results, Step 54B spectral competition and fixed-scan results, and Step 56B passing events. Earlier names are preserved for traceability. The node audit uses the curated Step 50 mapping and does not perform a new spectrum search. In scenarios.tsv the node count refers to the original priority mapping conditional on retaining m/z 104. Additional restrictions on GPC or LPC do not alter that mapping.

**Figure legend.** A, cumulative area fractions under six annotation scenarios with a fixed denominator. Bars represent alternative selections of the same features. B, provisional comparative assignments for seven loci in a separate species. Column headings indicate the reference branches used for comparison. Terminal enzyme specificity is unresolved. The panels have no paired biological samples.
