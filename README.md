# Notobitus affinis | Reproducible LC–MS and comparative pathway analysis

[Release candidate 1.0.0-rc.1](docs/RELEASE.md) · [Independent genome search](workflow/Discovery/README.md) · [Acquisition and spectral dependencies](provenance/DEPOSIT.md) · [Citation](CITATION.cff)

**Research snapshot · 30 December 2026 · integrated study · author review**

This repository tests how solvent background, ion grouping and spectral evidence affect interpretation of one archived insect powder extract attributed to *Notobitus affinis*. Protein candidates come from a different species, *Leptoglossus phyllopus* (GCA_041002905.1). Their phylogeny provides comparative context only.

[Manuscript PDF](publication/Notobitus_Integrated.pdf) · [Editable manuscript](publication/Notobitus_Integrated.docx) · [Supplement](publication/Supplement/README.md) · [40-table source index](publication/Supplement/Table_index.tsv)

![Chemical observations and comparative Kennedy pathway candidates](publication/Supplement/figures/Fig3.png)

## What can be reproduced here?

The integrated command runs all bundled audits, recomputes the core tables, assembles the supplement and checks the publication files. The GitHub Actions workflow runs the same command and saves the supplement and comparison logs as an artifact on success.

| Component | Offline evidence and limits |
|---|---|
| Core analysis | Rebuild 95 tables across 25 stages from archived inputs and compare against the reference outputs. |
| Metabolomics | Check acquisition records, MZmine exports and spectral evidence for 1,780 retained features and 222 spectral queries. |
| Comparative genomics | Translate included coding intervals and compare domain coordinates, 158 residue projections and splits in 25 trees. [GenomeAudit](workflow/GenomeAudit/README.md) describes optional external inference. |
| Integrated supplement | Assemble S01–S39 from versioned source tables, recompute S40 from S01, check 25 Newick files and redraw Figures 2 and 3. The other figures are archived. |

**Scope.** This is a derived-data replay. Fresh vendor conversion, raw instrument files, full spectral libraries, SIRIUS prediction and initial genome-wide discovery are outside the offline run. The manuscript is a draft with author confirmations pending. No authentic-standard identification, species-level quantification or pathway flux is inferred.

[Replay scope](docs/REPRODUCTION.md) · [Verified outputs](docs/verified.json) · [Evidence workbook](workflow/Step63/Step63.xlsx) · [Data and publication checklist](docs/RELEASE.md)

[Acquisition audit](provenance/README.md) · All four original mzML files passed SHA-256 verification and reproduced four targeted extraction archives. All 96 vendor source-file fingerprints reported by the workstation matched the mzML records. The [Pilot A rerun](workflow/MZReplay/README.md) reproduced both exported feature tables. Vendor conversion remains open.

## Run from the repository root

Clone the repository with an authorized GitHub account, then enter the project folder.

```bash
git clone https://github.com/romenmeitei/Notobitus-affinis-multiomics.git
cd Notobitus-affinis-multiomics
```

Use Python 3.12. After package installation the default replay runs locally without network access. Allow several minutes. The optional output directory must be new.

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run_study.py --out results
```

**Linux or macOS**

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run_study.py --out results
```

Success prints **PASS integrated study**. The generated supplement is `results/Notobitus_Integrated_Supplement.zip`. See `results/replay/verified.json` and `results/replay/links.json` for numerical comparisons and reused inputs. Select a new output directory on each run. Use `python reproduce.py --verify-only` for checksums or `python reproduce.py` for the original 25-stage replay alone. Run the commands with the virtual environment interpreter.

## Evidence and limits

| Question | Result | Inspect |
|---|---|---|
| How many features were retained? | 1,240 positive and 540 negative. Among 222 spectral queries, 48 met the primary screen and four features remained on the shortlist. | [Inventory](workflow/Step63/inventory.tsv) and [interpretation](workflow/Step63/Results.md) |
| Is free choline established? | No. The m/z 104 and 258 maxima were one MS1 scan apart. A contribution from GPC is unresolved. | [Precursor audit](workflow/Step56B/Results.md) |
| Does blank filtering change the leading assigned class? | Lipid-like features led in all 72 targeted settings. A separate deliberate five-feature exclusion reversed that ordering. | [Grid](workflow/Step65/grid.tsv) and [subsets](workflow/Step64/subsets.tsv) |
| How transferable are mass windows? | Nine predicted amide windows passed fivefold screening in powder and bee hemolymph. Pooled bee QC variation was high for all nine. | [Insect comparison](workflow/Step66/README.md) |
| Which proteins are supported? | Seven comparative candidates. Phosphotransferase placement depends on model and region for MP000024. | [Tree analyses](workflow/Step49/Step49.md) and [sensitivity](workflow/Step49C/Results.md) |

![Positive-ion area share sensitivity](workflow/Step65/Step65.png)

The unit of inference is one extract with one solvent blank per polarity. Feature counts are not molecule counts. Integrated signal shares cannot establish concentrations, diet, pathway flux or population-level enrichment. The later evidence review supersedes early provisional labels. Use the public comparisons as exploratory checks.

Run `python workflow/MZReplay/verify.py` to verify the workstation tables separately from the 25-stage replay.
 
[Annotation audit](workflow/AnnotationAudit/README.md) · Nine spectral-search tables and 11 SIRIUS export comparisons matched byte for byte. Run `python workflow/AnnotationAudit/verify.py` for the offline feature check.

[Comparative genome and tree audit](workflow/GenomeAudit/README.md) · Run `python workflow/GenomeAudit/verify.py` to retranslate coding intervals, check residue projections and compare tree splits. This analysis concerns *Leptoglossus phyllopus*. It cannot demonstrate pathway activity in the sampled insect.

## Repository map

- `inputs/` contains compact project extracts, curated protein records and tree evidence.
- `workflow/` holds numbered scripts, reference tables, figures and historical notes. Individual folders preserve their original naming.
- `legacy/` contains recovered earlier scripts for provenance. They require additional inputs and are outside the default run.
- `tests/` and `.github/workflows/replay.yml` provide regression tests and a Linux CI job.

This is a replay of derived evidence. Original vendor conversion, feature picking, library search and fresh tree inference are outside the default run. Read [REPRODUCTION.md](docs/REPRODUCTION.md) before using standalone stage commands. No public release, DOI or open-source license is implied.
