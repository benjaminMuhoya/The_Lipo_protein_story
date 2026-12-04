#!/usr/bin/env python3
"""Audit CardioChek lipid recovery from same-record mg/dL measurements."""

import argparse
import csv
from collections import Counter
from decimal import Decimal, InvalidOperation
from pathlib import Path


FIELDS = {
    "total": "Total.cholesterol.mg.dL.",
    "hdl": "HDL.cholesterol.mg.dL",
    "triglycerides": "Triglycerides.mg.dL",
    "ldl": "LDL.cholesterol.mg.dL",
    "non_hdl": "Non.HDL.mg.dL",
}
ID = "Unique.ID"
FASTING = "Participant.fasting.yes.no"
EMPTY = {"", "NA", "NAN", "N/A", "NULL", "0"}


def measurement(value):
    try:
        number = Decimal(value.strip())
    except InvalidOperation:
        return None
    return number if number.is_finite() and number > 0 else None


def estimate_ldl(total, hdl, triglycerides):
    if all(value is None for value in (total, hdl, triglycerides)):
        return None, "no_numeric_panel_inputs"
    if None in (total, hdl, triglycerides):
        return None, "incomplete_numeric_panel_inputs"
    # The analyzer suppresses the calculation at 400 mg/dL and above.
    if triglycerides >= 400:
        return None, "triglycerides_400_or_higher"
    if not (100 <= total <= 400 and 20 <= hdl <= 120 and 50 <= triglycerides):
        return None, "outside_strip_numeric_range"
    estimate = total - hdl - triglycerides / 5
    if estimate <= 0:
        return None, "nonpositive_estimate"
    return estimate, "eligible_friedewald_estimate"


def audit(records):
    counts = Counter()
    candidates = []
    ids = set()
    for row in records:
        uid = row[ID].strip()
        if not uid or uid.upper() in EMPTY or uid in ids:
            raise ValueError("Input requires one unique, nonmissing Unique.ID per record")
        ids.add(uid)
        raw = {name: row[column].strip() for name, column in FIELDS.items()}
        values = {name: measurement(value) for name, value in raw.items()}
        total, hdl, triglycerides, ldl, non_hdl = values.values()
        counts["participants"] += 1
        for name in ("total", "hdl", "ldl"):
            if values[name] is None:
                counts[f"{name}_without_positive_numeric_value"] += 1

        def add_candidate(name, estimate, method, status):
            candidates.append({ID: uid, "field": FIELDS[name], "original": raw[name],
                               "estimate_mg_dL": format(estimate, "f"), "method": method,
                               "status": status, "fasting": row.get(FASTING, "")})

        predicted, status = estimate_ldl(total, hdl, triglycerides)
        if ldl is None and raw["ldl"].upper() in EMPTY:
            counts[f"ldl_{status}"] += 1
            if predicted is not None:
                add_candidate("ldl", predicted, "Friedewald", status)
        elif ldl is None:
            counts["ldl_unresolved_nonnumeric_record"] += 1
        elif predicted is not None:
            counts["ldl_validation_pairs"] += 1
            counts["ldl_validation_within_1_mg_dL"] += abs(ldl - predicted) <= 1

        if total is not None and hdl is not None and non_hdl is not None:
            counts["non_hdl_validation_pairs"] += 1
            counts["non_hdl_validation_within_1_mg_dL"] += abs(total - hdl - non_hdl) <= 1
        if non_hdl is None:
            continue
        if raw["total"].upper() in EMPTY and hdl is not None:
            name, value, method = "total", non_hdl + hdl, "non-HDL plus HDL"
            check, _ = estimate_ldl(value, hdl, triglycerides)
            in_range = 100 <= value <= 400 and 20 <= hdl <= 120
        elif raw["hdl"].upper() in EMPTY and total is not None:
            name, value, method = "hdl", total - non_hdl, "total cholesterol minus non-HDL"
            check, _ = estimate_ldl(total, value, triglycerides)
            in_range = 20 <= value <= 120 and 100 <= total <= 400
        else:
            continue
        if in_range:
            corroborated = check is not None and ldl is not None and abs(check - ldl) <= 1
            status = "corroborated_by_recorded_ldl" if corroborated else "review_candidate"
            counts[f"{name}_{status}"] += 1
            add_candidate(name, value, method, status)

    return counts, candidates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Private cohort CSV or TSV with field lipids")
    parser.add_argument("output_dir", type=Path, help="Private directory for audit and candidate reports")
    args = parser.parse_args()
    with args.input.open(encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t" if args.input.suffix.lower() == ".tsv" else ",")
        missing = {ID, *FIELDS.values()} - set(rows.fieldnames or [])
        if missing:
            parser.error("Missing cohort columns: " + ", ".join(sorted(missing)))
        counts, candidates = audit(rows)
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
    with (args.output_dir / "cardiochek_recovery_counts.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["metric", "participants"])
        writer.writerows(sorted(counts.items()))
    with (args.output_dir / "cardiochek_recovery_candidates.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, [ID, "field", "original", "estimate_mg_dL", "method", "status", "fasting"])
        writer.writeheader()
        writer.writerows(candidates)


if __name__ == "__main__":
    main()
