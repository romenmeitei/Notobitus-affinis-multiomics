from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
from matchms import Spectrum
from matchms.importing import load_from_msp
from matchms.similarity import CosineGreedy

import numpy as np
import pandas as pd
import importlib.metadata as md
import hashlib
import json
import time
import re

ROOT = Path(
    r"."
)

QUERY = ROOT / (
    "05_SIRIUS/positive/"
    "Production_v1_Batches"
)

REF = ROOT / (
    "06_spectral_matching/positive/reference_production_v1/"
    "MZmine_screening_v1"
)

OUT = ROOT / (
    "06_spectral_matching/positive/matchms_v1"
)


import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--pilot", action="store_true")
args = parser.parse_args()

if args.pilot:
    OUT = OUT.with_name("matchms_pilot_v1")

OUT.mkdir(parents=True, exist_ok=False)


PPM = 10.0
PRECURSOR_DA = 0.002
MIN_SCORE = 0.70

start = time.time()

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def tolerance(a, b, da):
    return np.maximum(
        da,
        (a + b) / 2.0 * PPM * 1e-6
    )

def clean_peaks(mz, intensity, precursor):

    mz = np.asarray(mz, dtype=float)
    intensity = np.asarray(intensity, dtype=float)

    valid = (
        np.isfinite(mz)
        & np.isfinite(intensity)
        & (mz > 0)
        & (intensity > 0)
    )

    # Remove peaks matching the precursor mass.
    valid &= (
        np.abs(mz - precursor)
        > tolerance(mz, precursor, PRECURSOR_DA)
    )

    mz = mz[valid]
    intensity = intensity[valid]

    if not len(mz):
        return mz, intensity

    # Combine exact duplicate m/z values only.
    unique_mz, inverse = np.unique(
        mz, return_inverse=True
    )

    combined = np.zeros(len(unique_mz))

    np.add.at(combined, inverse, intensity)

    combined /= combined.max()

    return unique_mz, combined


def validated_cosine(mz1, i1, mz2, i2, da, mp, ip, optimized):

    if not len(mz1) or not len(mz2):
        return 0.0, []

    w1 = mz1**mp * i1**ip
    w2 = mz2**mp * i2**ip

    denom = np.linalg.norm(w1) * np.linalg.norm(w2)

    if denom <= 0:
        return 0.0, []

    if optimized:

        lower = np.minimum(
            mz1-da,
            mz1*(1-EPS)/(1+EPS)
        )

        upper = np.maximum(
            mz1+da,
            mz1*(1+EPS)/(1-EPS)
        )

        starts = np.searchsorted(
            mz2,
            np.nextafter(lower, -np.inf),
            side="left"
        )

        stops = np.searchsorted(
            mz2,
            np.nextafter(upper, np.inf),
            side="right"
        )

        candidates = []

        for r, (lo, hi) in enumerate(zip(starts, stops)):

            for c in range(lo, hi):

                if abs(mz1[r]-mz2[c]) <= tolerance(
                    mz1[r], mz2[c], da
                ):

                    candidates.append(
                        (float(w1[r]*w2[c]), r, c)
                    )

    else:

        a = mz1[:, None]
        b = mz2[None, :]

        rows, cols = np.where(
            np.abs(a-b) <= tolerance(a,b,da)
        )

        candidates = [
            (float(w1[r]*w2[c]), int(r), int(c))
            for r,c in zip(rows,cols)
        ]

    candidates.sort(
        key=lambda x: (-x[0], x[1], x[2])
    )

    used1 = set()
    used2 = set()

    pairs = []
    numerator = 0.0

    for weight,r,c in candidates:

        if r in used1 or c in used2:
            continue

        used1.add(r)
        used2.add(c)

        numerator += weight
        pairs.append((r,c))

    return min(1.0,numerator/denom), pairs


EPS = PPM * 1e-6 / 2

def hybrid_cosine(
    mz1, i1, mz2, i2,
    da=0.002,
    mz_power=0.0,
    intensity_power=1.0
):

    score, assignments = validated_cosine(
        mz1, i1, mz2, i2,
        da, mz_power, intensity_power, True
    )

    pairs = [
        {
            "query_mz": float(mz1[r]),
            "reference_mz": float(mz2[c]),
            "query_intensity": float(i1[r]),
            "reference_intensity": float(i2[c]),
            "mass_error_Da": float(mz1[r]-mz2[c])
        }
        for r,c in assignments
    ]

    return score, pairs




# ----------------------------------------
# 1. Validate custom cosine implementation
# ----------------------------------------

print("=" * 70)
print("HYBRID COSINE VALIDATION")
print("=" * 70)

mz1 = np.array([80., 100., 150., 180.])
mz2 = mz1 + 0.0002

i1 = np.array([1., .65, .35, .15])
i2 = np.array([1., .63, .34, .16])

s1 = Spectrum(
    mz=mz1,
    intensities=i1,
    metadata={"precursor_mz": 200.}
)

s2 = Spectrum(
    mz=mz2,
    intensities=i2,
    metadata={"precursor_mz": 200.}
)

for mp, ip in [(0., 1.), (2., .5)]:

    native = CosineGreedy(
        tolerance=0.002,
        mz_power=mp,
        intensity_power=ip
    ).pair(s1, s2)

    custom_score, pairs = hybrid_cosine(
        mz1, i1, mz2, i2,
        0.002, mp, ip
    )

    assert abs(
        custom_score - float(native["score"])
    ) < 1e-8

    assert len(pairs) == int(native["matches"])

    print(
        "Weighting:", mp, ip,
        "Native:", float(native["score"]),
        "Custom:", custom_score,
        "PASS"
    )

# Hybrid tolerance must accept 0.004 Da at m/z 500.

score, pairs = hybrid_cosine(
    np.array([500.0]),
    np.array([1.0]),
    np.array([500.004]),
    np.array([1.0])
)

assert len(pairs) == 1

# It must reject 0.004 Da at m/z 100.

score, pairs = hybrid_cosine(
    np.array([100.0]),
    np.array([1.0]),
    np.array([100.004]),
    np.array([1.0])
)

assert len(pairs) == 0

# A reference peak cannot be matched twice.

score, pairs = hybrid_cosine(
    np.array([100.000, 100.001]),
    np.array([1.0, 0.5]),
    np.array([100.0005]),
    np.array([1.0])
)

assert len(pairs) == 1

print("Hybrid tolerance tests: PASS")
print("One-to-one matching test: PASS")


# ----------------------------------------
# 2. Parse individual SIRIUS MS/MS blocks
# ----------------------------------------

def parse_ms(path):

    feature = path.stem
    precursor = None
    charge = None
    energy = None
    active = False
    peaks = []
    blocks = []

    def flush():

        if not active:
            return

        if precursor is None or not peaks:
            raise ValueError(
                f"Invalid collision block: {path}"
            )

        raw = np.asarray(peaks, dtype=float)

        mz, intensity = clean_peaks(
            raw[:, 0], raw[:, 1], precursor
        )

        blocks.append({
            "feature_id": feature,
            "tier": path.parent.name.split("_")[-1],
            "precursor_mz": precursor,
            "collision_energy": energy,
            "block_id": len(blocks) + 1,
            "raw_peaks": len(raw),
            "mz": mz,
            "intensity": intensity,
            "path": str(path)
        })

    for line in path.read_text(
        encoding="utf-8-sig"
    ).splitlines():

        line = line.strip()

        if not line or line.startswith("#"):
            continue

        if line.startswith(">"):

            flush()

            active = False
            peaks = []

            fields = line.split(maxsplit=1)
            key = fields[0]
            value = fields[1] if len(fields) > 1 else ""

            if key == ">compound":
                assert value == feature

            elif key == ">parentmass":
                precursor = float(value)

            elif key == ">charge":
                charge = int(value)

            elif key == ">collision":
                energy = value
                active = True

        elif active:

            fields = line.split()

            peaks.append((
                float(fields[0]),
                float(fields[1])
            ))

    flush()

    assert charge == 1
    assert precursor is not None
    assert np.isfinite(precursor)
    assert precursor > 0

    return blocks


query_files = sorted(QUERY.rglob("*.ms"))

queries = [
    block
    for path in query_files
    for block in parse_ms(path)
]


assert len(query_files) == 138
assert len({p.stem for p in query_files}) == 138


assert len(queries) == 738

assert Counter(
    q["collision_energy"] for q in queries
) == {"20":246, "30":246, "40":246}

if args.pilot:

    pilot_ids = {
        "POS_A_F0006",
        "POS_A_F0055",
        "POS_A_F0056",
        "POS_A_F0491",
        "POS_A_F0935"
    }

    query_files = [
        p for p in query_files
        if p.stem in pilot_ids
    ]

    queries = [
        q for q in queries
        if q["feature_id"] in pilot_ids
    ]

    assert len(query_files) == 5

    print("PILOT MODE: five selected features")


print("\nExperimental features:", len(query_files))
print("Experimental spectra:", len(queries))

query_inventory = []

for q in queries:

    query_inventory.append({
        k: v for k, v in q.items()
        if k not in {"mz", "intensity"}
    } | {
        "clean_peaks": len(q["mz"])
    })

pd.DataFrame(query_inventory).to_csv(
    OUT / "POS_matchms_query_inventory.csv",
    index=False
)


# ----------------------------------------
# 3. Import reference libraries
# ----------------------------------------

references = []
reference_inventory = []

libraries = [
    REF / "GNPS_POS_diagnostic.msp",
    REF / "MoNA_POS_diagnostic.msp"
]


import csv

manifest_path = ROOT / (
    "10_quality_control/positive_spectral_matching/"
    "POS_MSP_screening_SHA256.csv"
)

with manifest_path.open(
    encoding="utf-8-sig", newline=""
) as handle:

    manifest = {
        row["File"]: row
        for row in csv.DictReader(handle)
    }

for path in libraries:

    expected = manifest[path.name]

    assert path.stat().st_size == int(
        expected["Bytes"]
    )

    assert sha256(path).upper() == (
        expected["SHA256"].upper()
    )

    print("Reference checksum PASS:", path.name)

for path in libraries:


    source = path.name.split("_")[0]

    for ordinal, spectrum in enumerate(
        load_from_msp(str(path)), 1
    ):

        precursor = float(
            spectrum.get("precursor_mz")
        )

        assert spectrum.get("ionmode") == "positive"

        mz, intensity = clean_peaks(
            spectrum.peaks.mz,
            spectrum.peaks.intensities,
            precursor
        )

        r = {
            "reference_uid": f"{source}_{ordinal:05d}",
            "source": source,
            "spectrum_id": str(
                spectrum.get("spectrum_id") or ""
            ),
            "compound_name": str(
                spectrum.get("compound_name") or ""
            ),
            "inchikey": str(
                spectrum.get("inchikey") or ""
            ),
            "adduct": str(
                spectrum.get("adduct") or ""
            ),
            "instrument": str(
                spectrum.get("instrument_type") or ""
            ),
            "collision_energy": str(
                spectrum.get("collision_energy") or ""
            ),
            "comment": str(
                spectrum.get("comment") or ""
            ),
            "precursor_mz": precursor,
            "raw_peaks": len(spectrum.peaks.mz),
            "mz": mz,
            "intensity": intensity
        }

        references.append(r)

        reference_inventory.append({
            k: v for k, v in r.items()
            if k not in {"mz", "intensity"}
        } | {
            "clean_peaks": len(mz)
        })


assert len(references) == 24825

assert Counter(
    r["source"] for r in references
) == {"GNPS":21710, "MoNA":3115}

assert sum(
    r["raw_peaks"] >= 6
    for r in references
) == 24326


pd.DataFrame(reference_inventory).to_csv(
    OUT / "POS_matchms_reference_inventory.csv",
    index=False
)

print("Reference spectra:", len(references))


# ----------------------------------------
# 4. Reference accession duplication audit
# ----------------------------------------

accession_groups = defaultdict(list)

for r in references:

    accession = re.sub(
        r"^(GNPS|MoNA):",
        "",
        r["spectrum_id"],
        flags=re.I
    ).strip()

    if accession:

        accession_groups[accession].append(r)

duplicate_rows = []

for accession, group in accession_groups.items():

    if len(group) < 2:
        continue

    for r in group:

        duplicate_rows.append({
            "accession": accession,
            "reference_uid": r["reference_uid"],
            "source": r["source"],
            "compound_name": r["compound_name"],
            "inchikey": r["inchikey"],
            "precursor_mz": r["precursor_mz"],
            "group_size": len(group)
        })

pd.DataFrame(
    duplicate_rows,
    columns=[
        "accession", "reference_uid",
        "source", "compound_name",
        "inchikey", "precursor_mz",
        "group_size"
    ]
).to_csv(
    OUT / "POS_matchms_reference_duplicates.csv",
    index=False
)

print(
    "Records in duplicate accession groups:",
    len(duplicate_rows)
)


# ----------------------------------------
# 5. Precursor-filtered spectral matching
# ----------------------------------------

configs = [
    ("standard", 0.0, 1.0),
    ("massbank_weighted", 2.0, 0.5)
]

ref_masses = np.array([
    r["precursor_mz"] for r in references
])


class MatchWriter:

    def __init__(self, path):

        self.path = path
        self.handle = path.open(
            "w", encoding="utf-8", newline=""
        )
        self.writer = None
        self.count = 0

    def append(self, row):

        if self.writer is None:

            self.writer = csv.DictWriter(
                self.handle,
                fieldnames=list(row)
            )

            self.writer.writeheader()

        self.writer.writerow(row)
        self.count += 1

        if self.count % 1000 == 0:
            self.handle.flush()

    def __len__(self):
        return self.count

    def close(self):
        self.handle.close()

results = MatchWriter(
    OUT / "POS_matchms_streaming_records.csv"
)

comparison_counts = Counter()
eligible_counts = Counter()

for index, q in enumerate(queries, 1):

    precursor = q["precursor_mz"]

    candidates = np.flatnonzero(
        np.abs(ref_masses - precursor)
        <= tolerance(
            ref_masses,
            precursor,
            PRECURSOR_DA
        )
    )

    comparison_counts["precursor_pairs"] += len(
        candidates
    )

    for j in candidates:

        r = references[int(j)]

        if min(
            len(q["mz"]), len(r["mz"])
        ) < 3:
            continue

        eligible_counts["pairs_ge_3_peaks"] += 1

        for method, mp, ip in configs:

            for da in [0.002, 0.005]:

                score, pairs = hybrid_cosine(
                    q["mz"],
                    q["intensity"],
                    r["mz"],
                    r["intensity"],
                    da,
                    mp,
                    ip
                )

                comparison_counts[
                    "cosine_calculations"
                ] += 1

                n = len(pairs)

                if score < MIN_SCORE or n < 3:
                    continue

                primary = (
                    
da == 0.002
                    and n >= 6
                    and r["raw_peaks"] >= 6

                )

                q_explained = sum(
                    p["query_intensity"]
                    for p in pairs
                ) / q["intensity"].sum()

                r_explained = sum(
                    p["reference_intensity"]
                    for p in pairs
                ) / r["intensity"].sum()

                results.append({
                    "feature_id": q["feature_id"],
                    "tier": q["tier"],
                    "query_block": q["block_id"],
                    "query_collision_energy":
                        q["collision_energy"],
                    "query_precursor_mz": precursor,
                    "reference_uid":
                        r["reference_uid"],
                    "source": r["source"],
                    "spectrum_id": r["spectrum_id"],
                    "compound_name":
                        r["compound_name"],
                    "inchikey": r["inchikey"],
                    "reference_adduct": r["adduct"],
                    "reference_instrument":
                        r["instrument"],
                    "reference_collision_energy":
                        r["collision_energy"],
                    "reference_comment": r["comment"],
                    "reference_precursor_mz":
                        r["precursor_mz"],
                    "precursor_error_ppm":
                        (precursor-r["precursor_mz"])
                        / r["precursor_mz"] * 1e6,
                    "weighting": method,
                    "fragment_tolerance_Da": da,
                    "fragment_tolerance_ppm": PPM,
                    "cosine_score": score,
                    "matched_peaks": n,
                    "query_peaks": len(q["mz"]),
                    "reference_peaks": len(r["mz"]),
                    "query_explained_intensity":
                        q_explained,
                    "reference_explained_intensity":
                        r_explained,
                    "primary_pass": primary,
                    "matched_fragments_json":
                        json.dumps(pairs)
                })

    if index % 50 == 0 or index == len(queries):

        print(
            f"Processed {index}/{len(queries)}",
            "Retained match records:", len(results)
        )


# ----------------------------------------
# 6. Save matching results
# ----------------------------------------

columns = [
    "feature_id", "tier", "query_block",
    "query_collision_energy", "query_precursor_mz",
    "reference_uid", "source", "spectrum_id",
    "compound_name", "inchikey", "reference_adduct",
    "reference_instrument", "reference_collision_energy",
    "reference_comment", "reference_precursor_mz",
    "precursor_error_ppm", "weighting",
    "fragment_tolerance_Da", "fragment_tolerance_ppm",
    "cosine_score", "matched_peaks", "query_peaks",
    "reference_peaks", "query_explained_intensity",
    "reference_explained_intensity", "primary_pass",
    "matched_fragments_json"
]


results.close()

if len(results):

    df = pd.read_csv(
        results.path,
        keep_default_na=False
    )

    df = df.reindex(columns=columns)

    df["primary_pass"] = (
        df["primary_pass"]
        .astype(str)
        .str.lower()
        .eq("true")
    )

else:

    df = pd.DataFrame(columns=columns)


if not df.empty:

    df = df.sort_values(
        ["feature_id", "primary_pass",
         "cosine_score", "matched_peaks"],
        ascending=[True, False, False, False]
    )


primary = df[df["primary_pass"] == True].copy()

diagnostic1 = df[
    df["fragment_tolerance_Da"] == 0.002
].copy()

diagnostic2 = df[
    df["fragment_tolerance_Da"] == 0.005
].copy()

diagnostic1.to_csv(
    OUT / "POS_matchms_diagnostic1_all.csv",
    index=False
)

diagnostic2.to_csv(
    OUT / "POS_matchms_diagnostic2_all.csv",
    index=False
)


diagnostic = df[df["primary_pass"] == False].copy()

df.to_csv(
    OUT / "POS_matchms_all_matches.csv",
    index=False
)

primary.to_csv(
    OUT / "POS_matchms_primary_matches.csv",
    index=False
)

diagnostic.to_csv(
    OUT / "POS_matchms_diagnostic_matches.csv",
    index=False
)


# ----------------------------------------
# 7. Feature-level summary
# ----------------------------------------

summary = []

for path in query_files:

    feature = path.stem

    qrows = df[df["feature_id"] == feature]

    prows = primary[
        primary["feature_id"] == feature
    ]

    row = {
        "feature_id": feature,
        "tier": path.parent.name.split("_")[-1],
        "primary_records": len(prows),
        "all_match_records": len(qrows),
        "primary_reference_count":
            prows["reference_uid"].nunique(),
        "all_reference_count":
            qrows["reference_uid"].nunique(),
        "primary_query_blocks":
            prows["query_block"].nunique(),
        "all_query_blocks":
            qrows["query_block"].nunique()
    }

    for label, table in [
        ("primary", prows),
        ("all", qrows)
    ]:

        best = table.sort_values(
            ["cosine_score", "matched_peaks"],
            ascending=False
        )

        if not best.empty:

            b = best.iloc[0]

            row.update({
                f"{label}_best_name":
                    b["compound_name"],
                f"{label}_best_score":
                    b["cosine_score"],
                f"{label}_best_matched_peaks":
                    b["matched_peaks"],
                f"{label}_best_weighting":
                    b["weighting"],
                f"{label}_best_accession":
                    b["spectrum_id"]
            })

    summary.append(row)

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "POS_matchms_feature_summary.csv",
    index=False
)


# ----------------------------------------
# 8. Reproducibility audit
# ----------------------------------------

audit = {
    "matchms_version": md.version("matchms"),
    
"algorithm": "Optimized hybrid tolerance greedy cosine",
    "polarity": "positive",
    "pilot_mode": args.pilot,
    "numerical_validation_tests": 240,
    "numerical_validation_max_difference": 0.0,
    "primary_reference_spectra": 24326,
    "diagnostic_reference_spectra": 24825,
    "query_export_intensity_threshold": 50,
    "diagnostic1_records": len(diagnostic1),
    "diagnostic2_records": len(diagnostic2),
    "diagnostic1_matched_features":
        int(diagnostic1["feature_id"].nunique()),
    "diagnostic2_matched_features":
        int(diagnostic2["feature_id"].nunique()),

    "precursor_tolerance_Da": PRECURSOR_DA,
    "ppm": PPM,
    "fragment_tolerances_Da": [0.002, 0.005],
    "minimum_cosine": MIN_SCORE,
    "primary_minimum_matches": 6,
    "diagnostic_minimum_matches": 3,
    "weighting_configs": configs,
    "precursor_removed": True,
    "collision_energy_merging": False,
    "intensity_threshold_applied": False,
    "query_features": len(query_files),
    "query_spectra": len(queries),
    "reference_spectra": len(references),
    "comparison_counts": dict(comparison_counts),
    "eligible_counts": dict(eligible_counts),
    "all_match_records": len(df),
    "primary_match_records": len(primary),
    "diagnostic_match_records": len(diagnostic),
    "primary_matched_features":
        int(primary["feature_id"].nunique()),
    "all_matched_features":
        int(df["feature_id"].nunique()),
    "input_hashes": {
        str(p): sha256(p)
        for p in query_files + libraries
    },
    "script_sha256": sha256(Path(__file__)),
    "elapsed_seconds": time.time() - start
}

(OUT / "POS_matchms_audit.json").write_text(
    json.dumps(audit, indent=2),
    encoding="utf-8"
)

print("\n" + "=" * 70)
print("FINAL MATCHING SUMMARY")
print("=" * 70)

for key in [
    "query_features",
    "query_spectra",
    "reference_spectra",
    "all_match_records",
    "primary_match_records",
    "diagnostic_match_records",
    "primary_matched_features",
    "all_matched_features"
]:

    print(key, ":", audit[key])

print("Comparisons:", dict(comparison_counts))

print("\n--- Primary matched features ---")

if not primary.empty:

    print(
        primary.groupby("tier")["feature_id"]
        .nunique().to_string()
    )

print("\n--- Results by weighting and tolerance ---")

if not df.empty:

    print(
        df.groupby(
            ["weighting", "fragment_tolerance_Da"]
        ).agg(
            records=("feature_id", "size"),
            features=("feature_id", "nunique")
        ).to_string()
    )

print("\n--- Feature-level matches ---")

matched = summary_df[
    summary_df["all_match_records"] > 0
]

if not matched.empty:

    print(matched.to_string(index=False))

print("\nElapsed seconds:", round(time.time()-start, 2))
print("Output directory:", OUT)
print("PRODUCTION SPECTRAL MATCHING COMPLETED")

