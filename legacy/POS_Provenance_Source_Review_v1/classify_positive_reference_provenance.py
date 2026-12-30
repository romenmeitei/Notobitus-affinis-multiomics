import csv
import json
import re
import sys
import hashlib

from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path(sys.argv[1])

PROV = ROOT / (
    "10_quality_control/positive_spectral_matching/"
    "reference_provenance_v1"
)

MATCH = ROOT / (
    "06_spectral_matching/positive/matchms_v1"
)

OUT = ROOT / (
    "10_quality_control/positive_spectral_matching/"
    "provenance_sensitivity_v1"
)

if OUT.exists() and any(OUT.iterdir()):
    raise RuntimeError(f"Output already populated: {OUT}")


def read_csv(path):
    with path.open(
        encoding="utf-8-sig", newline=""
    ) as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return

    fields = list(dict.fromkeys(
        k for row in rows for k in row
    ))

    with path.open(
        "w", encoding="utf-8-sig", newline=""
    ) as f:
        writer = csv.DictWriter(
            f, fieldnames=fields
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for chunk in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(chunk)

    return h.hexdigest()


def value(row, key):
    return str(
        row.get(key) or ""
    ).strip()


def lower(row, key):
    return value(row, key).lower()


def valid_key(key):
    return bool(re.fullmatch(
        r"[A-Z]{14}-[A-Z]{10}-[A-Z]",
        key
    ))


def classify(r):

    uid = r["reference_uid"]

    key = value(r, "inchikey")
    library_type = lower(r, "Library_type")
    name_status = lower(r, "Name_status")
    entry_kind = lower(r, "Name_entry_kind")
    structure = lower(r, "Structure_status")
    normalization = lower(r, "Normalization_status")
    agreement = lower(
        r, "Inventory_JSON_key_agreement"
    )

    # Two reviewed MassQL-derived records.
    if uid in {"GNPS_03833", "GNPS_03901"}:
        return (
            "P5",
            "Reviewed conflicting derived annotations "
            "from the same source spectrum"
        )

    if lower(r, "JSON_linkage") != "unique":
        return "P6", "Unresolved metadata linkage"

    if (
        library_type in {
            "propagated", "massql derived"
        }
        or entry_kind == "derived"
        or name_status == "excluded"
        or lower(r, "Name_qualifier") == "candidate"
    ):
        return "P5", "Derived or qualified annotation"

    if not valid_key(key):
        return "P6", "Missing or invalid InChIKey"

    if agreement == "false":
        return "P6", "Conflicting structural identifier"

    if name_status in {
        "unresolved", "stereo_conflict"
    }:
        return "P6", "Unresolved name or stereo conflict"

    if library_type == "standard":

        if (
            name_status == "accepted"
            and structure == "pass"
            and normalization == "pass"
            and agreement == "true"
        ):
            return "P1", "Standard; metadata checks passed"

        return "P2", "Standard; incomplete checks or warning"

    if library_type == "multiplex synthesis":

        if (
            name_status in {
                "accepted", "connectivity_only"
            }
            and structure == "pass"
            and agreement == "true"
        ):
            return "P3", "Multiplex; connectivity supported"

        return "P6", "Multiplex; insufficient identity metadata"

    return "P4", "Other library; provenance review needed"


references = read_csv(
    PROV / "POS_Matched_Reference_Provenance.csv"
)

assert len(references) == 4170

reference_index = {}

for r in references:

    uid = r["reference_uid"]

    assert uid not in reference_index

    category, reason = classify(r)

    r["Provenance_category"] = category
    r["Provenance_reason"] = reason

    key = value(r, "inchikey")

    r["Connectivity_key"] = (
        key[:14] if valid_key(key) else ""
    )

    r["S1_eligible"] = True

    r["S2_eligible"] = (
        category in {"P1", "P2", "P3", "P4"}
    )

    r["S3_eligible"] = category == "P1"

    reference_index[uid] = r


print("\n===== REFERENCE CLASSIFICATION =====")

for category, count in sorted(Counter(
    r["Provenance_category"] for r in references
).items()):
    print(category, count)


# Read existing spectral matches.
matches = read_csv(
    MATCH / "POS_matchms_all_matches.csv"
)

assert len(matches) == 42923

assert sum(
    lower(r, "primary_pass") == "true"
    for r in matches
) == 14773

feature_ids = sorted({
    r["feature_id"] for r in matches
})

print("\nMatched features:", len(feature_ids))

groups = defaultdict(list)

for r in matches:

    uid = r["reference_uid"]

    assert uid in reference_index

    ref = reference_index[uid]

    r["Provenance_category"] = ref[
        "Provenance_category"
    ]

    r["Connectivity_key"] = ref[
        "Connectivity_key"
    ]

    r["Reference_SPLASH"] = ref["splash"]

    for scenario in ("S1", "S2", "S3"):

        r[f"{scenario}_eligible"] = ref[
            f"{scenario}_eligible"
        ]

    groups[r["feature_id"]].append(r)


# Rank connectivity groups using primary spectral
# matches only. Diagnostic matches are counted
# separately and cannot determine the primary leader.

candidate_rows = []
feature_summary = []

for feature_id in feature_ids:

    rows = groups[feature_id]

    summary = {
        "Feature_ID": feature_id
    }

    for scenario in ("S1", "S2", "S3"):

        eligible = [
            r for r in rows
            if r[f"{scenario}_eligible"]
        ]

        primary = [
            r for r in eligible
            if lower(r, "primary_pass") == "true"
        ]

        diagnostic = [
            r for r in eligible
            if lower(r, "primary_pass") != "true"
        ]

        connectivity_groups = defaultdict(list)

        for r in primary:

            if r["Connectivity_key"]:
                connectivity_groups[
                    r["Connectivity_key"]
                ].append(r)

        candidates = []

        for key, records in connectivity_groups.items():

            best = sorted(
                records,
                key=lambda r: (
                    -float(r["cosine_score"]),
                    -int(r["matched_peaks"]),
                    r["reference_uid"]
                )
            )[0]

            uids = {
                r["reference_uid"]
                for r in records
            }

            accessions = {
                r["spectrum_id"].split(":", 1)[-1]
                for r in records
                if r["spectrum_id"]
            }

            splashes = {
                r["Reference_SPLASH"]
                for r in records
                if r["Reference_SPLASH"]
            }

            candidates.append({
                "Feature_ID": feature_id,
                "Scenario": scenario,
                "Connectivity_key": key,
                "Candidate_name": best["compound_name"],
                "Best_InChIKey": best["inchikey"],
                "Best_cosine": float(best["cosine_score"]),
                "Matched_peaks": int(best["matched_peaks"]),
                "Best_reference_UID": best["reference_uid"],
                "Best_reference_accession": best["spectrum_id"],
                "Best_reference_adduct": best["reference_adduct"],
                "Best_provenance": best["Provenance_category"],
                "Best_weighting": best["weighting"],
                "Primary_match_records": len(records),
                "Reference_UID_count": len(uids),
                "Accession_count": len(accessions),
                "Distinct_SPLASH_count": len(splashes),
                "Query_block_count": len({
                    r["query_block"] for r in records
                })
            })

        candidates.sort(
            key=lambda r: (
                -r["Best_cosine"],
                -r["Matched_peaks"],
                r["Connectivity_key"]
            )
        )

        for rank, c in enumerate(candidates, 1):
            c["Candidate_rank"] = rank
            candidate_rows.append(c)

        summary[f"{scenario}_match_records"] = len(
            eligible
        )

        summary[f"{scenario}_primary_records"] = len(
            primary
        )

        summary[f"{scenario}_diagnostic_records"] = len(
            diagnostic
        )

        summary[f"{scenario}_primary_without_key"] = sum(
            not r["Connectivity_key"] for r in primary
        )

        summary[f"{scenario}_connectivity_groups"] = len(
            candidates
        )

        summary[f"{scenario}_best_key"] = ""
        summary[f"{scenario}_best_name"] = ""
        summary[f"{scenario}_best_cosine"] = ""
        summary[f"{scenario}_best_provenance"] = ""
        summary[f"{scenario}_score_margin"] = ""

        if candidates:

            best = candidates[0]

            summary[f"{scenario}_best_key"] = best[
                "Connectivity_key"
            ]

            summary[f"{scenario}_best_name"] = best[
                "Candidate_name"
            ]

            summary[f"{scenario}_best_cosine"] = best[
                "Best_cosine"
            ]

            summary[f"{scenario}_best_provenance"] = best[
                "Best_provenance"
            ]

            if len(candidates) > 1:

                summary[f"{scenario}_score_margin"] = (
                    candidates[0]["Best_cosine"]
                    - candidates[1]["Best_cosine"]
                )

    k1 = summary["S1_best_key"]
    k2 = summary["S2_best_key"]
    k3 = summary["S3_best_key"]

    if not k1:
        status = "No primary connectivity candidate"

    elif k1 == k2 == k3:
        status = "Stable across all scenarios"

    elif k1 == k2 and not k3:
        status = "Stable S1-S2; no S3 candidate"

    elif k1 == k2 and k3 != k1:
        status = "Conservative candidate changes"

    elif not k2:
        status = "Primary connectivity lost after filtering"

    else:
        status = "Provenance-dependent candidate"

    summary["Sensitivity_status"] = status

    feature_summary.append(summary)


# Aggregate scenario contributions.

scenario_summary = []

for scenario in ("S1", "S2", "S3"):

    eligible = [
        r for r in matches
        if r[f"{scenario}_eligible"]
    ]

    primary = [
        r for r in eligible
        if lower(r, "primary_pass") == "true"
    ]

    scenario_summary.append({
        "Scenario": scenario,
        "Eligible_reference_UIDs": sum(
            r[f"{scenario}_eligible"]
            for r in references
        ),
        "Match_records": len(eligible),
        "Primary_match_records": len(primary),
        "Diagnostic_match_records": (
            len(eligible) - len(primary)
        ),
        "Matched_features": len({
            r["feature_id"] for r in eligible
        }),
        "Primary_matched_features": len({
            r["feature_id"] for r in primary
        }),
        "Primary_features_with_connectivity": sum(
            bool(r[f"{scenario}_best_key"])
            for r in feature_summary
        )
    })


assert scenario_summary[0]["Match_records"] == 42923

assert scenario_summary[0][
    "Primary_match_records"
] == 14773

assert len(feature_summary) == len(feature_ids)

assert all(
    not r["S3_eligible"] or r["S2_eligible"]
    for r in references
)

assert all(
    not r["S2_eligible"] or r["S1_eligible"]
    for r in references
)


OUT.mkdir(parents=True, exist_ok=True)

write_csv(
    OUT / "POS_Classified_Reference_Provenance.csv",
    references
)

write_csv(
    OUT / "POS_Provenance_Annotated_Matches.csv",
    matches
)

write_csv(
    OUT / "POS_Provenance_Connectivity_Candidates.csv",
    candidate_rows
)

write_csv(
    OUT / "POS_Feature_Provenance_Sensitivity.csv",
    feature_summary
)

write_csv(
    OUT / "POS_Provenance_Scenario_Summary.csv",
    scenario_summary
)

audit = {
    "reference_records": len(references),
    "match_records_preserved": len(matches),
    "primary_match_records_preserved": 14773,
    "matched_features": len(feature_ids),
    "provenance_categories": dict(Counter(
        r["Provenance_category"]
        for r in references
    )),
    "scenario_summary": scenario_summary,
    "sensitivity_status": dict(Counter(
        r["Sensitivity_status"]
        for r in feature_summary
    )),
    "reviewed_derived_reference_UIDs": [
        "GNPS_03833", "GNPS_03901"
    ],
    "original_records_modified": False,
    "spectral_matches_deleted": 0,
    "confirmed_identity_assignment": False,
    "ranking_metric": (
        "Best primary cosine; matched peaks as tie-breaker"
    ),
    "status": "PASS"
}

audit["output_sha256"] = {
    p.name: sha256(p)
    for p in OUT.glob("*.csv")
}

(
    OUT / "POS_Provenance_Sensitivity_Audit.json"
).write_text(
    json.dumps(audit, indent=2),
    encoding="utf-8"
)

print("\n===== PROVENANCE SENSITIVITY AUDIT =====")
print(json.dumps(audit, indent=2))

print("\nPROVENANCE SENSITIVITY: PASS")
print("Output:", OUT)

