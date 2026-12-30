import csv
import json
import re
import sys
import hashlib

from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path(sys.argv[1])

REF = ROOT / (
    "06_spectral_matching/positive/"
    "reference_production_v1"
)

MATCH = ROOT / (
    "06_spectral_matching/positive/matchms_v1"
)

OUT = ROOT / (
    "10_quality_control/positive_spectral_matching/"
    "reference_provenance_v1"
)

if OUT.exists() and any(OUT.iterdir()):
    raise RuntimeError(
        f"Output directory already populated: {OUT}"
    )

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

def as_text(value):
    if value is None:
        return ""

    if isinstance(value, (dict, list)):
        return json.dumps(
            value, ensure_ascii=True
        )

    return str(value)

def metadata_map(items):
    result = defaultdict(list)

    for item in items or []:
        if isinstance(item, dict):
            key = str(
                item.get("name", "")
            ).strip().lower()

            value = as_text(
                item.get("value")
            )

            if value and value not in result[key]:
                result[key].append(value)

    return {
        k: " | ".join(v)
        for k, v in result.items()
    }

def number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return None

def sha256(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for chunk in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(chunk)

    return h.hexdigest()

original = read_csv(
    REF / "reference_inventory.csv"
)

reference = read_csv(
    MATCH / "POS_matchms_reference_inventory.csv"
)

assert len(original) == 26556
assert len(reference) == 24825

original_index = {}

for row in original:
    key = (
        row["source"].upper(),
        row["record"]
    )

    assert key not in original_index
    original_index[key] = row

reference_index = {
    r["reference_uid"]: r
    for r in reference
}

assert len(reference_index) == 24825

match_counts = Counter()
primary_counts = Counter()
feature_sets = defaultdict(set)
best_scores = defaultdict(float)

total_matches = 0

with (
    MATCH / "POS_matchms_all_matches.csv"
).open(
    encoding="utf-8-sig", newline=""
) as f:

    for row in csv.DictReader(f):

        uid = row["reference_uid"]

        assert uid in reference_index

        total_matches += 1
        match_counts[uid] += 1

        feature_sets[uid].add(
            row["feature_id"]
        )

        best_scores[uid] = max(
            best_scores[uid],
            float(row["cosine_score"])
        )

        if row["primary_pass"].lower() == "true":
            primary_counts[uid] += 1

assert total_matches == 42923
assert len(match_counts) == 4170
assert sum(primary_counts.values()) == 14773

print("Match records:", total_matches)
print("Matched reference UIDs:", len(match_counts))

targets = {}
accessions = defaultdict(set)

for uid in match_counts:

    row = reference_index[uid]

    m = re.search(
        r"(GNPS|MoNA)\s+record\s+(\d+)",
        row["comment"],
        re.IGNORECASE
    )

    assert m is not None, uid

    source = row["source"].upper()

    assert source == m.group(1).upper()

    key = (source, m.group(2))

    ref = original_index[key]

    accession = row["spectrum_id"].split(
        ":", 1
    )[-1]

    assert accession == ref["accession"]

    assert abs(
        float(row["precursor_mz"])
        - float(ref["precursor"])
    ) <= 1e-6

    targets[uid] = ref

    accessions[source].add(accession)

print("Original inventory linkage: PASS")

# Recover candidate metadata from retained JSONL.
# Do not assume accession alone is unique.

recovered = defaultdict(list)
scanned = Counter()

for source, filename in [
    ("GNPS", "GNPS_retained.jsonl"),
    ("MONA", "MoNA_retained.jsonl")
]:

    print("\nReading:", filename, flush=True)

    with (REF / filename).open(
        encoding="utf-8-sig"
    ) as f:

        for line_number, line in enumerate(f, 1):

            obj = json.loads(line)
            scanned[source] += 1

            if source == "GNPS":

                md = obj.get("metadata") or {}

                accession = as_text(
                    md.get("SPECTRUMID")
                )

                if accession not in accessions[source]:
                    continue

                norm = obj.get("normalization") or {}
                policy = norm.get("mass_policy") or {}
                name_norm = (
                    norm.get("name_normalization") or {}
                )

                record = {
                    "JSONL_line": line_number,
                    "JSON_accession": accession,
                    "JSON_splash": as_text(
                        md.get("SPLASH")
                    ),
                    "JSON_inchikey": as_text(
                        md.get("INCHIAUX")
                    ),
                    "JSON_name": as_text(
                        md.get("COMPOUND_NAME")
                    ),
                    "JSON_adduct": as_text(
                        md.get("ADDUCT")
                    ),
                    "Original_name": as_text(
                        md.get("ORIGINAL_COMPOUND_NAME")
                    ),
                    "Submitted_name": as_text(
                        md.get("SUBMITTED_NAME")
                    ),
                    "Formula": as_text(
                        md.get("FORMULA")
                    ),
                    "Exact_mass": as_text(
                        md.get("EXACTMASS")
                    ),
                    "Experimental_precursor": as_text(
                        md.get("PEPMASS_EXPERIMENTAL")
                    ),
                    "Theoretical_precursor": as_text(
                        md.get("PEPMASS_THEORETICAL")
                    ),
                    "Acquisition_file": as_text(
                        md.get("FILENAME")
                    ),
                    "Acquisition_scan": as_text(
                        md.get("EXTRACTSCAN")
                    ),
                    "Instrument_model": as_text(
                        md.get("INSTRUMENT_MODEL")
                        or md.get("INSTRUMENT")
                    ),
                    "Fragmentation_method": as_text(
                        md.get("FRAGMENTATION_METHOD")
                    ),
                    "Library_quality": as_text(
                        md.get("LIBRARYQUALITY")
                    ),
                    "Library_category": as_text(
                        policy.get("library_category")
                    ),
                    "Library_type": as_text(
                        policy.get("library_type")
                    ),
                    "Structure_status": as_text(
                        norm.get("structure_status")
                    ),
                    "Normalization_status": as_text(
                        norm.get("validation_status")
                    ),
                    "Name_status": as_text(
                        name_norm.get("status")
                    ),
                    "Name_entry_kind": as_text(
                        name_norm.get("entry_kind")
                    ),
                    "Name_qualifier": as_text(
                        name_norm.get("qualifier")
                    ),
                    "Reference_MS1_available": bool(
                        obj.get("ms1")
                    ),
                    "Reference_MS2_explained": as_text(
                        obj.get("ms2_explained_intensity")
                    ),
                    "Acquisition_metadata": as_text({
                        k: v for k, v in md.items()
                        if not k.startswith(
                            ("NPCLASSIFIER", "CHEMONT")
                        )
                    })
                }

            else:

                accession = as_text(obj.get("id"))

                if accession not in accessions[source]:
                    continue

                md = metadata_map(
                    obj.get("metaData")
                )

                compounds = obj.get("compound") or []

                compound = (
                    compounds[0] if compounds else {}
                )

                cm = metadata_map(
                    compound.get("metaData")
                )

                splash = obj.get("splash") or {}

                if isinstance(splash, dict):
                    splash = splash.get("splash", "")

                names = [
                    x.get("name", "")
                    for x in compound.get("names", [])
                    if isinstance(x, dict)
                ]

                record = {
                    "JSONL_line": line_number,
                    "JSON_accession": accession,
                    "JSON_splash": as_text(splash),
                    "JSON_inchikey": as_text(
                        compound.get("inchiKey")
                    ),
                    "JSON_name": " | ".join(names),
                    "JSON_adduct": md.get(
                        "precursor type", ""
                    ),
                    "Formula": cm.get(
                        "molecular formula", ""
                    ),
                    "Experimental_precursor": md.get(
                        "precursor m/z", ""
                    ),
                    "Instrument_model": md.get(
                        "instrument", ""
                    ),
                    "Fragmentation_method": md.get(
                        "fragmentation method", ""
                    ),
                    "MoNA_compound_count": len(compounds),
                    "MoNA_compound_computed": as_text(
                        compound.get("computed")
                    ),
                    "MoNA_score": as_text(
                        (obj.get("score") or {}).get(
                            "score"
                        )
                    ),
                    "MoNA_tags": as_text(
                        obj.get("tags")
                    ),
                    "MoNA_annotations": as_text(
                        obj.get("annotations")
                    ),
                    "MoNA_library": as_text(
                        obj.get("library")
                    ),
                    "Acquisition_metadata": as_text(
                        obj.get("metaData")
                    ),
                    "Compound_metadata": as_text(
                        compound.get("metaData")
                    )
                }

            recovered[(source, accession)].append(
                record
            )

    print(
        source,
        "JSONL records scanned:",
        scanned[source],
        flush=True
    )

assert sum(scanned.values()) == 26556

print("\nResolving original metadata records...")

results = []
exceptions = []

for uid, ref in targets.items():

    source = ref["source"].upper()

    candidates = recovered.get(
        (source, ref["accession"]), []
    )

    splash = ref["splash"].strip()

    if splash:
        candidates = [
            c for c in candidates
            if c["JSON_splash"] == splash
        ]

    if len(candidates) > 1:

        precursor = float(ref["precursor"])

        consistent = []

        for c in candidates:

            mz = number(
                c.get("Experimental_precursor")
            )

            if mz is not None:
                if abs(mz - precursor) <= 1e-6:
                    consistent.append(c)

        if consistent:
            candidates = consistent

    if len(candidates) > 1:

        key = ref["inchikey"].strip()

        if key:
            consistent = [
                c for c in candidates
                if c["JSON_inchikey"] == key
            ]

            if consistent:
                candidates = consistent

    base = {
        "reference_uid": uid,
        "source": ref["source"],
        "original_record": ref["record"],
        "accession": ref["accession"],
        "name": ref["name"],
        "library": ref["library"],
        "precursor": ref["precursor"],
        "adduct": ref["adduct"],
        "inchikey": ref["inchikey"],
        "splash": ref["splash"],
        "original_provenance": ref["provenance"],
        "match_records": match_counts[uid],
        "primary_match_records": primary_counts[uid],
        "matched_feature_count": len(feature_sets[uid]),
        "matched_features": ";".join(
            sorted(feature_sets[uid])
        ),
        "best_cosine": best_scores[uid],
        "JSON_candidate_count": len(candidates)
    }

    if len(candidates) != 1:

        base["JSON_linkage"] = (
            "missing" if not candidates
            else "ambiguous"
        )

        exceptions.append(base.copy())
        results.append(base)
        continue

    c = candidates[0]

    base["JSON_linkage"] = "unique"

    base.update(c)

    experimental = number(
        c.get("Experimental_precursor")
    )

    theoretical = number(
        c.get("Theoretical_precursor")
    )

    base["Reference_mass_error_ppm"] = ""

    if (
        experimental is not None
        and theoretical is not None
        and theoretical > 0
    ):
        base["Reference_mass_error_ppm"] = (
            1e6 * (experimental - theoretical)
            / theoretical
        )

    base["Inventory_JSON_key_agreement"] = (
        ref["inchikey"] == c["JSON_inchikey"]
        if ref["inchikey"] and c["JSON_inchikey"]
        else ""
    )

    results.append(base)

assert len(results) == 4170

assert sum(
    r["match_records"] for r in results
) == 42923

assert sum(
    r["primary_match_records"] for r in results
) == 14773

# Library-level contributions.

groups = defaultdict(list)

for r in results:
    groups[
        (r["source"], r["library"])
    ].append(r)

library_summary = []

for (source, library), rows in groups.items():

    features = set()

    for r in rows:
        features.update(
            r["matched_features"].split(";")
        )

    library_summary.append({
        "Source": source,
        "Library": library,
        "Matched_reference_UIDs": len(rows),
        "Match_records": sum(
            r["match_records"] for r in rows
        ),
        "Primary_match_records": sum(
            r["primary_match_records"] for r in rows
        ),
        "Matched_features": len(features),
        "Unique_JSON_linkages": sum(
            r["JSON_linkage"] == "unique"
            for r in rows
        )
    })

library_summary.sort(
    key=lambda r: r["Match_records"],
    reverse=True
)

OUT.mkdir(parents=True, exist_ok=True)

write_csv(
    OUT / "POS_Matched_Reference_Provenance.csv",
    results
)

write_csv(
    OUT / "POS_Reference_Provenance_Exceptions.csv",
    exceptions
)

write_csv(
    OUT / "POS_Matched_Library_Contributions.csv",
    library_summary
)

audit = {
    "original_inventory": len(original),
    "search_reference_inventory": len(reference),
    "matched_reference_UIDs": len(results),
    "total_match_records": total_matches,
    "primary_match_records": sum(
        primary_counts.values()
    ),
    "JSONL_records_scanned": dict(scanned),
    "JSON_linkage_counts": dict(Counter(
        r["JSON_linkage"] for r in results
    )),
    "matched_references_by_source": dict(Counter(
        r["source"] for r in results
    )),
    "exceptions": len(exceptions),
    "identity_assignment_performed": False,
    "spectral_matches_removed": 0,
    "status": (
        "PASS" if not exceptions
        else "REVIEW_REQUIRED"
    )
}

audit["output_sha256"] = {
    p.name: sha256(p)
    for p in OUT.glob("*.csv")
}

(OUT / "POS_Reference_Provenance_Audit.json").write_text(
    json.dumps(audit, indent=2),
    encoding="utf-8"
)

print("\n===== PROVENANCE EXTRACTION AUDIT =====")
print(json.dumps(audit, indent=2))

print("\n===== TOP 25 MATCHED LIBRARIES =====")

for row in library_summary[:25]:
    print(
        row["Source"],
        "|", row["Library"],
        "| References:", row["Matched_reference_UIDs"],
        "| Matches:", row["Match_records"],
        "| Primary:", row["Primary_match_records"],
        "| Features:", row["Matched_features"]
    )

print("\nPROVENANCE EXTRACTION:", audit["status"])
print("Output:", OUT)
