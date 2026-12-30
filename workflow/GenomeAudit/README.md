# Comparative genomic and phylogenetic audit

The reference assembly belongs to *Leptoglossus phyllopus* (GCA_041002905.1). The archived chemical measurements came from material attributed to *Notobitus affinis*. The comparison cannot establish a gene, an enzyme activity or a metabolic pathway in the sampled species.

## Findings for the manuscript

All 19 IQ-TREE repeats on the original matrices recovered the archived unrooted topology, substitution model and log-likelihood at the reported precision. All SH-aLRT values matched. The only change in ultrafast bootstrap support was one percentage point in the reduced phosphotransferase core panel at 70% occupancy. Ten tree files matched byte for byte. All six sensitivity analyses recovered their corresponding archived topology. See the comparison tables for branch support and exact input hashes.

Reanalysis of the three full-length phosphotransferase panels preserved the MP000024 and *Halyomorpha halys* bbc pairing. Ultrafast bootstrap support shifted from 96%, 96% and 92% on the original matrices to 92%, 93% and 86% after realignment (70%, reduced 70% and 80% occupancy, respectively). None of the three realigned panels met the 95% working cutoff for that branch. The separate extended-query analysis gave 97% support. Substrate specificity remains unresolved. The MP000027 grouping with SELENOI retained 100/100 SH-aLRT and ultrafast bootstrap support in these full-length tests, including the extended-query analysis. We retain the term SELENOI-like without inferring selenocysteine incorporation or enzymatic activity.

![Full-length phosphotransferase bootstrap sensitivity](placement.png)

[Editable vector figure](placement.svg) · [Figure source](figure.py)

**Figure caption.** Bootstrap support for two prespecified splits in full-length phosphotransferase trees. Panel A pairs MP000024 with CHOL_REF_0056. Panel B groups MP000027 with human SELENOI and CHOL_REF_0123 when sampled. Reduced matrices omit CHOL_REF_0045 and CHOL_REF_0123. The extended-query run applies the 70% occupancy filter to a new alignment containing the longer MP000027 model. Treat this as a joint sensitivity analysis because both the sequence and alignment changed. The axis starts at 80%. Run `python workflow/GenomeAudit/figure.py` with the repository dependencies to regenerate the figure.

## Genome evidence

We retrieved the [NCBI assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_041002905.1/) and verified the decompressed FASTA against the original checksum in the Step 47B archive. Miniprot 0.18-r281 mapped seven retained sequences and seven boundary alternatives. We extracted each predicted coding interval from the assembly, joined segments in transcript order, verified phase, reverse-complemented minus-strand segments and translated with the standard genetic code. All mapped to the chromosomes and strands in the archived manifest. Thirteen of 14 query records matched end to end, including all seven boundary alternatives. These paired models represent seven loci. Four boundary alternatives lack an initial ATG.

The 375-residue MP000027 query mapped residues 8–375 with 366 identities and two substitutions (Y8F, K9Q). The chromosome-only search reproduced this placement with default sampling. The 391-residue alternative recovered an upstream coding segment and translated exactly, including the original 375 residues at positions 17–391. Its first coding segment spans CM082757.1 positions 12,381,847–12,381,921 on the plus strand. The 48 additional nucleotides encode 16 residues. The shorter query therefore has genomic sequence support within the longer prediction. The actual transcript start and protein product remain unresolved.

[Genomic results](genome_comparison.tsv) · [Forward-strand intervals](coding_intervals.tsv) · [Whole-genome mapping](remap.gff) · [Chromosome check](chromosome_check.gff)

## Domain and residue checks

We searched the 14 query records against PF01066.28, PF01467.33, PF01633.27 and PF01636.30 using PyHMMER 0.11.2. All 22 previously retained domain hits matched on accession, protein coordinates, model coordinates and bit score at one decimal. Eight further reported segments scored at most 9.7 bits. We retained these for transparency and did not promote them to annotations. Search-space-dependent E-values from this targeted test are separate from the original values. The exercise does not assess completeness of a proteome-wide or full-Pfam search.

Four of seven MAFFT alignments were byte-identical. Kinase full, kinase core and phosphotransferase full differed. We checked all 161 sequence records against the archived coordinate manifest and reprojected each reference site through the original and recomputed alignments. All 158 full/domain mapping comparisons agreed, including eight priority aspartates. This comparison includes unchanged gaps and unavailable domain positions. All 24 previously unresolved rows remain unresolved. The run did not recalculate topology predictions, local quality flags or reference selection.

[Domain results](hmmsearch.tsv) · [Profile hashes](profiles.tsv) · [Alignment results](alignment_comparison.tsv) · [Residue projections](residues.tsv) · [Filtered matrices](matrices.tsv)

## Tree inference

The 19 direct repeats used the archived matrices. Fifteen used ModelFinder and four used LG+G4. We compared exact unrooted splits on the same labeled tips. RF is the count of splits found in only one tree. Zero indicates matching topologies. Support changes are absolute percentage-point differences on shared splits. Likelihoods are comparable only on the same matrix and model.

Five of 16 filtered matrices changed after realignment. The duplicate cytidylyltransferase primary 80% panel was again omitted from inference. We ran five additional trees using the original selected models on the changed matrices. A sixth sensitivity run substituted the 391-residue MP000027 sequence, realigned the full phosphotransferase panel and applied the 70% filter. The extension directory retains the MP000027_RECONCILED tip label solely to match tree splits. Its input sequence is the longer hypothesis. These sensitivity runs used one thread instead of two and could differ in both search and alignment. They are dependent checks on the same underlying data.

[Tree comparisons](tree_comparison.tsv) · [Tested groups](placements.tsv)

## Offline verification

From the repository root, run `python workflow/GenomeAudit/verify.py` with Python 3.12. The script translates the included DNA, tests the remapping and domain tables, rebuilds projections and alignment masks, and recomputes split and support comparisons. Run `python reproduce.py --verify-only` to check every distributed file against the release manifest.

## Fresh analyses on Linux

Use a new output folder outside the repository. The external tools are optional for offline verification. Install PyHMMER 0.11.2 in an isolated Python environment. Put miniprot, mafft and iqtree3 on PATH. The MAFFT archive uses the executable name mafft.bat on Linux. Supply a wrapper named mafft that invokes that executable by absolute path. External resources may change. The downloader rejects checksum drift.

```bash
python -m pip install pyhmmer==0.11.2
A=workflow/GenomeAudit
python "$A/fetch.py" ../audit-input
python "$A/rerun.py" ../genome-run --assembly ../audit-input/genome.fa --profiles ../audit-input
python "$A/rerun.py" ../tree-run --phylogeny --frozen-alignments
python "$A/rerun.py" ../realign-run --phylogeny
```

The frozen option uses the seven saved repeat alignments for the sensitivity matrices. Both modes use the archived IQ-TREE inputs for direct repeats. The realign option regenerates MAFFT outputs and tests any changed matrices. Multithreaded alignment can change gap placement and the set of affected matrices. Run the genome and tree branches separately if memory is limited. The full assembly index exceeded available memory at default sampling here. We used miniprot -M 3 -t 3 for the whole genome and -t 2 with default sampling on CM082757.1. The whole-genome mapping used about 5.24 GB peak resident memory.

Tool downloads and SHA-256 digests of the archives used in this audit

- [Miniprot v0.18](https://codeload.github.com/lh3/miniprot/tar.gz/refs/tags/v0.18) · e1b5c08571fa3a4aa225da8ec9c6e744cd116b4dc50d9e187114cffe336921ee
- [MAFFT 7.526](https://mafft.cbrc.jp/alignment/software/mafft-7.526-linux.tgz) · bf59d016f1b2030bc7fc83b7715ae1f0823570de3bd059c26eb522a72f9c2952
- [IQ-TREE 3.0.1](https://github.com/iqtree/iqtree3/releases/download/v3.0.1/iqtree-3.0.1-Linux-intel.tar.gz) · 2fe1f38daba07a7fb00b696572291e9a72a4e18918619c57c70f63857096bdbc

The IQ-TREE Linux binary used here was built on 5 May 2025. The archived build was dated 9 July 2025. Seeds were 47048 for selected-model and sensitivity trees and 49027 for fixed-model trees. Each used 1,000 SH-aLRT and 1,000 ultrafast bootstrap replicates with BNNI. Working cutoffs were 80 and 95, respectively. Source profiles came from the [InterPro Pfam API](https://www.ebi.ac.uk/interpro/) using the version checks and hashes in this folder.

The original discovery search, reconstruction of all 30 historical models and their selection are outside this audit. Remapping retained predictions to their source assembly checks consistency. It provides no independent experimental or transcript evidence.
