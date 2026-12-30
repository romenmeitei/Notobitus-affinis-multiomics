# Annotation reproducibility audit · 29 December 2026

## Results for manuscript preparation

We repeated the archived targeted spectral search for 222 SHA-256-verified queries. The primary screen required at least six matched peaks and cosine ≥0.70. It retained 46 of 138 positive and 2 of 84 negative queries. Nine regenerated search and sensitivity tables matched their archived bytes. We separately rebuilt 11 SIRIUS comparison tables from historical and previously recomputed exports. All 11 matched their archived bytes. This exercise did not execute the SIRIUS prediction engine or retrieve current library versions.

Of 4,455 historical module records, 4,282 matched strictly, 153 differed only in link formatting and 20 differed in lipid metadata across two features. All 4,455 agreed on the defined core fields. The prior recomputation required a longer timeout (900 versus 300 seconds) for 30 formula records across three positive features. None of those three features or the two lipid exceptions passed the primary spectral screen. The recomputation also returned 34 additional negative CANOPUS records and two additional structure candidates. We excluded these from historical agreement rates. The 169 historical rank-one connectivity keys agreed with the integrated search table. The additional top key for NEG_A_F0152 came from the later export only.

## Four retained features

| Feature | Working interpretation | Cosine | After dominant product removal | Remaining pairs | Shuffles ≥ observed / 199 |
|---|---|---:|---:|---:|---:|
| POS_A_F0041 | Putative glycerophosphocholine | 0.9952 | 0.9758 | 7 | 0 |
| NEG_A_F0053 | Putative protocatechuic aldehyde | 0.9034 | 0.8488 | 7 | 8 |
| POS_A_F0056 | Uric acid-like, positive | 0.9450 | 0.9129 | 13 | 0 |
| NEG_A_F0014 | Uric acid-like, negative | 0.9765 | 0.9595 | 6 | 0 |

Each library winner agreed with the corresponding rank-one SIRIUS connectivity key. The glycerophosphocholine structure record had a link-formatting change. The other three rank-one records agreed strictly. Query intensity shuffling within collision-energy blocks (seed 54027) tests score sensitivity. Counts are neither false discovery rates nor evidence of identity. For NEG_A_F0053, 109 of 199 shuffles passed the primary threshold, although only eight reached the observed score. Retain the positional-isomer caveat. The two narrow uric acid-like peaks remain separate observations. The choline-like signal may include fragmentation of glycerophosphocholine. Avoid claims of independent free choline, concentrations or biological replication.

## Reproduce from the repository root

Run `python workflow/AnnotationAudit/verify.py` for the offline check. It joins the four included SIRIUS summaries with Step 54B and Step 63 by feature ID and compares the result to [feature_audit.tsv](feature_audit.tsv). The top formula and top structure are separate rankings. Empty values indicate unavailable evidence. [matches.tsv](matches.tsv) records all 20 comparisons. The offline check can hash the nine search tables and four included SIRIUS tables directly. The other seven require private inputs.

For a full comparison, use Linux with g++, Python 3.12 and the repository requirements. Place MS2_Mirror_Plot_Review_v1.zip and Notobitus_Final_Publication_Dataset_Audit_v1.zip in a private directory outside the checkout. The third query ZIP is bundled. See [input hashes](../Step54B/inputs.sha256). Run with a new output directory.

```bash
python workflow/AnnotationAudit/private.py /path/to/private /path/to/new-output
```

Keep the output private. It contains copies of the source archives. The runner checks the inputs, extracts the negative master and 18 positive source archives, rebuilds the historical comparisons, repeats the spectral search and permutations and checks all 20 output hashes. This reruns the archived targeted search only. Historical database versions, prediction models, fingerprint vectors and the original shorter-timeout run remain unverified. Review third-party distribution terms before sharing any underlying libraries.
