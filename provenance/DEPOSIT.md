# Acquisition and dependency record

[Assay manifest](assays.tsv) links each injection to its original Agilent directory and its converted file. The powder extract was attributed to Notobitus affinis. Positive and negative measurements of that extract do not constitute biological replicates. Two solvent injections serve as polarity-specific blanks. See [vendor checks](source_check.tsv) for 96 file digests. Original directories are external.

## Prepare the data deposit

Run the following in a fresh checkout on Windows with Python 3.12. Replace the first path with the parent of the four .d folders. The script writes four ZIPs, an inventory and checksums to a new directory. Any changed or missing baseline file stops packaging. Inspect additional files and embedded paths for personal details. Do not upload the staging inventory before review.

```powershell
py -3.12 provenance/package_vendor.py "D:\Acquisitions" "D:\Deposit"
```

For [MetaboLights](https://www.ebi.ac.uk/metabolights/), pair the vendor directories and converted files using assays.tsv. Enter the study contact, sample source, voucher status, preparation, column, gradient, ion-source settings, acquisition parameters and sample order from laboratory records. Confirm the current submission format with the study editor. No accession has been assigned in this release.

## Vendor conversion

All four original mzML headers report ProteoWizard 4.0.26337 and MassHunter 8.0. The command-line parameters agree across runs except for input and output paths. From the checkout, with the archived Windows msconvert installation and vendor reader available, use a fresh destination.

```powershell
$source = "D:\Acquisitions"
$dest = "D:\ConversionCheck"
if (Test-Path $dest) { throw "Choose a new destination" }
Import-Csv provenance/assays.tsv -Delimiter "`t" | ForEach-Object {
    $out = Join-Path $dest ("01_mzML\" + $_.polarity)
    New-Item -ItemType Directory -Force -Path $out | Out-Null
    & msconvert (Join-Path $source $_.vendor) --mzML --64 --zlib --filter "peakPicking vendor 1-" --outdir $out
    if ($LASTEXITCODE -ne 0) { throw $_.vendor }
}
py -3.12 check_raw.py $dest --extract
```

This command is reconstructed from the recorded flags. It has not been executed against the original directories here. Embedded locations and conversion metadata can change file hashes. If verification fails, preserve both files and compare scan identifiers, retention times, precursors and decoded arrays before assessing equivalence. Never replace the baseline. The four original converted files matched their recorded SHA-256 values and reproduced the Step52, 56, 59 and 62 exports.

## Spectral resources

[libraries.tsv](libraries.tsv) records byte counts, MSP Name headers and SHA-256 for the exact four [GNPS](https://gnps.ucsd.edu/) and [MoNA](https://mona.fiehnlab.ucdavis.edu/) subsets. These are archived subsets, with upstream releases and download dates unconfirmed. Updated downloads cannot be assumed equivalent. Do not redistribute reference spectra without the applicable permissions.

The [private replay](../workflow/AnnotationAudit/README.md) used these container SHA-256 values.

| ZIP | SHA-256 |
|---|---|
| MS2_Mirror_Plot_Review_v1.zip | 0c33d1ab5d24fa138c43492b40270d4b8e1ca824567f97e9105a5956e7e1a778 |
| Notobitus_Final_Publication_Dataset_Audit_v1.zip | 3a18d38446ee92cd981bada67c4778e2d245c589c9a3f4773a43bd1ec030f0b9 |

The search used 222 archived queries and 24,825 positive and 2,354 negative library records. The six-peak minimum and cosine threshold of 0.70 retained 46 positive and two negative queries. Nine spectral tables and 11 SIRIUS comparison tables matched byte for byte. SIRIUS prediction itself remains external. The repository does not establish the original prediction database snapshot or full settings.
