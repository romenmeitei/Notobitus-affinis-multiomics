# Release and data access

## Provenance

- Powder LC–MS results are study-derived. Original filenames occur in the archived scan records. The four mzML files, vendor runs, MZmine projects, and local spectral libraries are excluded.
- The comparative assembly is [Leptoglossus phyllopus GCA_041002905.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_041002905.1/). Protein accessions and alignment provenance are retained in inputs/Step47B_Phylogenetic_Curation.zip and workflow/Step47C/membership.tsv. Preserve source attribution and review terms for reference sequences before release.
- [MTBLS14098](https://www.ebi.ac.uk/metabolights/MTBLS14098) contributes six yeast runs. [MTBLS14413](https://www.ebi.ac.uk/metabolights/MTBLS14413) contributes 13 honey bee runs. Both were marked CC0 at retrieval. Source URLs and hashes are recorded in Step65/sources.tsv and Step66/urls plus raw.sha256. [MTBLS9881](https://www.ebi.ac.uk/metabolights/MTBLS9881) supplies processed mosquito annotations under EMBL-EBI terms. The derived summary and retrieval script are included. Use the original studies for biological attribution.
- Match and prediction tables preserve source identifiers where available. Reference library spectra are excluded. Third-party resources retain their own terms. See original_archives.tsv for local archive fingerprints. These are historical inputs, not a list of additional downloads required for the offline run.

The comparative audit includes short coding intervals from GCA_041002905.1, fresh outputs and stable identifiers. The genome and Pfam profiles are separate public downloads. Preserve attribution and review distribution rights. Use the archived species names and accession when reporting comparative analyses.

The publication folder includes the integrated manuscript draft and author notes. Review these before sharing.

## Before publication

1. Confirm specimen identity, collection and voucher documentation, author order, affiliations and institutional permission to distribute derived data. Review original run labels for public disclosure.
2. Retain the verified source files, repeat vendor conversion and retain the Pilot A execution logs and recover spectral library releases, SIRIUS configuration and upstream genome scripts. Record unavailable inputs explicitly. Deposit raw data and method metadata in appropriate study repositories and add accessions here.
3. Decide code and data licensing with the rights holders. No license is assigned in this draft. Add a citation file when author metadata and persistent identifiers are settled.
4. Review the private repository and the latest Actions run before changing visibility. Confirm all authors approve the selected files.
5. Tag the reviewed commit, archive the release and cite the resulting persistent identifier in the manuscript. Preserve the SHA-256 manifest with that version.

## Verification record

The offline calculation was run locally with Python 3.12 on Linux. See verified.json for the 95 tables and links.json for 34 reused inputs. Unit tests cover inventory size, shortlist, tree counts, the blank grid, cross-study overlap and rejection of changed content. Targeted mzML exports were verified separately. IQ-TREE inference and private-library replay were completed in separate audits. See GitHub Actions for hosted results.
