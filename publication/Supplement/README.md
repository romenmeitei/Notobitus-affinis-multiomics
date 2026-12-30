# Supplementary information

## Choline-related signals in powder attributed to *Notobitus affinis* and comparative genomics of the Kennedy pathway in *Leptoglossus phyllopus*

This package accompanies the 30 December 2026 author draft. The study covers one archived powder extract and a solvent injection in each polarity. No biological replicate series is implied.

## Reading the files

Open Table_index.tsv for the row count, SHA-256 digest and source path of each table. Import as UTF-8 tab-delimited text, except S18 which uses commas. Treat feature identifiers and accession strings as text. S01 is the final interpretive inventory. S24 is the earlier class analysis input. Earlier names in S04, S21 and S24 are historical search labels. Use S01 and S02 for the revised reporting status.

- S01–S05 cover the full feature inventory, original priority panel, structure concordance, search winners and shuffle results. S21 reports ranked competition. IDs starting with POS or NEG specify ion mode. The numerical suffix in the manuscript omits the A and F prefixes. For example, POS 1348 is POS_A_F1348.
- S06, S07 and S22 record local MS1 traces, all passing positive-mode product events and the local event review, respectively. Match the event role as well as its index. S06 contains additional channels beyond the two plotted. Times are seconds unless marked in minutes.
- S08, S09 and S17 provide prediction coverage, class profiles and scenario totals. The denominator includes every retained feature within that polarity. Area percentages are detector-response shares. They do not estimate mass fractions. A superclass label below the stated probability threshold does not count as assigned.
- S10–S14 and S23 cover amide windows, filtering, exhaustive subsets, individual influence and deliberate removal. Halfwidth zero denotes the common full-run interval. Other values denote seconds on each side of the recorded retention time. The ratio is undefined at zero blank area. Feature counts can include overlapping mass windows. Exclusion combinations have equal weight and use the same underlying observations.
- S15–S16 describe within-mode relationships and decisions. A group root is a bookkeeping label. The retained representative can have a different ID. Reviewed groups inform the main analysis. Series and Expanded are additional sensitivity scenarios.
- S18–S20 describe prediction-export checks, historical and rebuilt table hashes and run fingerprints. S19 refers to the original v6 audit filenames. S18 counts records across modules and ranks. Those rows cannot be added to infer numbers of compounds.

Missing fields or NA indicate unavailable or inapplicable values. An empty reporting label usually indicates that no name was adjudicated. A missing measured area is distinct from a measured zero. Cosine is the normalized spectral dot product. Remaining pairs and residual cosine refer to the winning pair after removal of its leading product window. Keys denote the first 14 InChIKey characters. A shared key does not resolve stereochemistry. The classification threshold is 0.70. The spectral threshold also requires at least six paired peaks.

## Supplementary figure legends

**Figure S1. Positive-mode class margins under targeted solvent screening.** Values are lipid-like minus organic-acid area shares in percentage points. Each panel covers 36 combinations of mass tolerance, integration interval and exclusion threshold. Each interval uses threefold, fivefold and tenfold thresholds from left to right. The panels compare the original inventory and reviewed within-polarity grouping. Only the targeted fatty amides were screened again. Table S11 supplies the values.

**Figure S2. Ranking reversals after selective exclusion.** Bars give the fraction of equally counted exclusion sets that put organic acids and derivatives ahead of lipid-like features. The two panels use different vertical scales. The original 28 predicted amides and the subset of nine flagged entries are shown separately. Tables S12–S13 also provide the grouped analysis. The fractions are descriptive.

## Reproduction

With Python 3.12, pandas 2.2.3, NumPy 2.3.5 and matplotlib 3.10.8 installed, run the following command from an extracted copy. The script rewrites the two Figure 2 files. It checks the feature counts, spectral shortlist, 72 settings and reversal totals, then recalculates the four plotted pairs of area shares from feature-level data.

    python review.py

The companion Notobitus-reproducibility-v6.zip supplies upstream code. Figure 1 comes from workflow/Step56B/check.py, Figure S1 from workflow/Step65/figure.py and Figure S2 from workflow/Step64/figure.py. The main and supplementary figures are included as PNG and editable SVG. Refer to the repository's docs/REPRODUCTION.md for scope. Fresh vendor conversion, protected spectral libraries and the SIRIUS prediction engine are outside this supplement.

## Comparative genomics and pathway analysis

All protein models are from *Leptoglossus phyllopus*, assembly GCA_041002905.1. The powder was attributed to *Notobitus affinis*. No genomic sequence for the powder was used. The comparative analysis is independent of the chemical annotation decisions.

- S25–S27 record seven representative models, 30 original entries and seven alternative protein boundaries. MP identifiers in these tables denote historical models. In remapping outputs the query name identifies the historical model.
- S28–S30 give the domain inventory, full reference projections and the CEPT1 aspartate subset. The 158 comparisons include repeated candidate positions. An unresolved coordinate is not evidence that the corresponding function is absent.
- S31–S32 contain independent translation checks and targeted Pfam results. The 14 queries are paired hypotheses for seven loci. The 30 reported segments include eight low-scoring segments outside the historical 22. Targeted E-values use a different search space.
- S33–S36 cover reference membership, alignment changes, residue projections and filtered matrices. CHK and ETNK denote choline kinase and ethanolamine kinase relatives. PCYT1 and PCYT2 denote the two cytidylyltransferase branches. The bbc designation follows the insect reference annotation. All assignments remain provisional.
- S37–S39 compare unrooted trees, focal groups and fixed models. RF counts unshared splits. Selection of references, region and occupancy affects comparisons. Support is SH-aLRT / ultrafast bootstrap in percent. The trees folder contains 15 model-selection repeats, four fixed runs, five repeats on altered matrices and one extended MP000027 analysis. The extension tree keeps the original tip name for matching. It contains the 391-residue hypothesis.
- S40 is a new post hoc screen from S01. It uses ten ion forms across seven targets and three windows. Formula refers to the parent composition, with choline entered as the intrinsic cation. A negative ppm error means observed mass below predicted mass. The script does not search raw spectra, fragments or alternative adducts. The mass-only flag describes the screen itself. Consult S01–S05 for separate annotation evidence. NEG_A_F0013 has no archived query. Do not add it to the shortlist.

**Figure S3. Primary maximum-likelihood trees.** Kinase and phosphotransferase panels use full alignments. Cytidylyltransferases use the primary domain. Each was filtered at 70% occupancy. Diamonds denote comparative candidates. Blue and dark circles indicate human and insect references. R labels abbreviate CHOL_REF identifiers. Bold support labels meet the working thresholds of 80 and 95. The layout conveys no rooting assumption. Newick files preserve estimated lengths.

From the extracted supplement, run `python pathway.py` to recreate S40 and `python map.py` to redraw Figure 3. The latter is a qualitative schematic. Figure 4 comes from workflow/GenomeAudit/figure.py in v6, and Figure S3 from the archived Step49 primary tree illustration. Run `python workflow/GenomeAudit/verify.py` in the v6 root for independent checks of the included genomic evidence. The v6_source column uses an exclamation point to separate archive and member names. The new S40 analysis is supplied here and postdates v6.
