# Release and data access

## Provenance

- Powder LC–MS results are study-derived. Original filenames occur in the archived scan records. The four mzML files, vendor runs, MZmine projects, and local spectral libraries are excluded.
- The comparative assembly is [Leptoglossus phyllopus GCA_041002905.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_041002905.1/). Protein accessions and alignment provenance are retained in inputs/Step47B_Phylogenetic_Curation.zip and workflow/Step47C/membership.tsv. Preserve source attribution and review terms for reference sequences before release.
- [MTBLS14098](https://www.ebi.ac.uk/metabolights/MTBLS14098) contributes six yeast runs. [MTBLS14413](https://www.ebi.ac.uk/metabolights/MTBLS14413) contributes 13 honey bee runs. Both were marked CC0 at retrieval. Source URLs and hashes are recorded in Step65/sources.tsv and Step66/urls plus raw.sha256. [MTBLS9881](https://www.ebi.ac.uk/metabolights/MTBLS9881) supplies processed mosquito annotations under EMBL-EBI terms. The derived summary and retrieval script are included. Use the original studies for biological attribution.
- Match and prediction tables preserve source identifiers where available. Reference library spectra are excluded. Third-party resources retain their own terms. See original_archives.tsv for local archive fingerprints. These are historical inputs, not a list of additional downloads required for the offline run.

The comparative audit includes short coding intervals from GCA_041002905.1, fresh outputs and stable identifiers. The genome and Pfam profiles are separate public downloads. Preserve attribution and review distribution rights. Use the archived species names and accession when reporting comparative analyses.

The publication folder includes the integrated manuscript draft and author notes. Review these before sharing.

## Version 1.0.0-rc.1

This research snapshot includes the [cross-species genome search](../workflow/Discovery/README.md), [assay manifest and conversion settings](../provenance/DEPOSIT.md), and [project citation](../CITATION.cff). The citation uses collective attribution until the software author list is confirmed. The manuscript remains a draft.

No software licence has been granted. The [proposed MIT terms](PROPOSED_LICENSE.md) require rights-holder approval. Data and third-party material are outside that proposal.

The Zenodo draft has reserved 10.5281/zenodo.25786239. Do not cite it until the archive is published. The raw-data accession remains pending. For the final release, confirm credit and rights, update the manuscript and accession, and archive the tagged source and checksums in that same Zenodo record. Avoid a duplicate automatic deposit.
