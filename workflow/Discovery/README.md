# Cross-species genome search

The search used GCA_041002905.1 (*Leptoglossus phyllopus*) and the six archived kinase, cytidylyltransferase and phosphotransferase family panels from Step47B. We collapsed repeated stable IDs after checking family and sequence identity. We checked each query against its accession record and excluded the target genus by requiring that no input record belonged to Leptoglossus. None of the seven reported models or their coordinates entered the search. Selection of the reference panels came from the same study.

## Rerun from the repository root

Use Python 3.12 and miniprot 0.18-r281 on PATH. See the [source archive checksum and build reference](../GenomeAudit/README.md). The first command downloads the assembly and four Pfam profiles. Only genome.fa is needed here. If the assembly is already available, skip that command and substitute its path. The script verifies the uncompressed assembly digest.

```bash
python workflow/GenomeAudit/fetch.py ../reference
python workflow/Discovery/search.py ../reference/genome.fa ../new_search
python workflow/Discovery/compare.py ../new_search
diff -u workflow/Discovery/hits.tsv ../new_search/hits.tsv
diff -u workflow/Discovery/overlap.tsv ../new_search/overlap.tsv
```

To reduce memory use, a batch closes at the first new contig after 140 million bases. All 1,665,572,385 bases in 141 contigs were searched in nine batches. Miniprot reports local ranks per batch. GFF identifiers restart per batch, so the parser uses adjacent CDS records and output row numbers. The 87-query FASTA has SHA-256 b8442881ce3a3459785a916aca535565e55bb57c7c7c9f28dc6a84edae717a35.

## Findings and limits

85 of 87 queries returned 99 alignments. hits.tsv preserves all reported alignments, including weak hits, in batch order. Coordinates are one-based and inclusive. Each archived reconciled model was compared with every hit in the same family on the same chromosome and strand. The best hit maximizes shared CDS bases, then the fraction of hit CDS covered, then row number. No identity or coverage threshold was imposed. The denominator is the union of annotated CDS bases in the remapping, which may include stop codons and omit unmapped termini.

All seven loci had a best overlap of 99.46–100% of the mapped model and 97.61–100% of the hit (rounded). Only one query overlapped MP000027. This is positional corroboration by a separate search. It does not reproduce the historical selection of seven from 30 models, establish complete gene boundaries, infer expression or demonstrate the pathway in Notobitus. The offline check recomputes both tables from stored hit coordinates without running miniprot.
