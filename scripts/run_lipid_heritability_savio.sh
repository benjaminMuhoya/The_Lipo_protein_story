#!/bin/bash
#SBATCH --job-name=lipid_h2
#SBATCH --account=fc_ayroleslab
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_normal
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --output=lipid_h2_%j.out
#SBATCH --error=lipid_h2_%j.err

set -euo pipefail

# Submit this script from Evan_merged_genotypes after placing the three scaled
# lipid trait CSVs in that directory:
#   sbatch run_lipid_heritability_savio.sh

WORKDIR="${WORKDIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$WORKDIR"

GCTA="${GCTA:-$WORKDIR/gcta64}"
GRM_PREFIX="${GRM_PREFIX:-$WORKDIR/turkana_unrelated_grm}"
BFILE_PREFIX="${BFILE_PREFIX:-$WORKDIR/turkana_unrelated_bfile}"

WHOLE_CSV="${WHOLE_CSV:-$WORKDIR/lipid_heritability_traits_scaled_whole_population.csv}"
URBAN_CSV="${URBAN_CSV:-$WORKDIR/lipid_heritability_traits_scaled_urban.csv}"
RURAL_CSV="${RURAL_CSV:-$WORKDIR/lipid_heritability_traits_scaled_rural.csv}"

OUTDIR="${OUTDIR:-$WORKDIR/lipid_heritability_results}"
PHENO_DIR="$OUTDIR/phenotypes"
RESULT_DIR="$OUTDIR/gcta_reml"
MIN_N="${MIN_N:-50}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

required_files=(
  "$GCTA"
  "$GRM_PREFIX.grm.bin"
  "$GRM_PREFIX.grm.N.bin"
  "$GRM_PREFIX.grm.id"
  "$BFILE_PREFIX.bed"
  "$BFILE_PREFIX.bim"
  "$BFILE_PREFIX.fam"
  "$WHOLE_CSV"
  "$URBAN_CSV"
  "$RURAL_CSV"
)

for required_file in "${required_files[@]}"; do
  if [[ ! -s "$required_file" ]]; then
    echo "ERROR: required file is missing or empty: $required_file" >&2
    exit 1
  fi
done
if [[ ! -x "$GCTA" ]]; then
  echo "ERROR: GCTA is not executable: $GCTA" >&2
  exit 1
fi
if ! command -v python3 >/dev/null 2>&1; then
  echo "ERROR: python3 is required for UID-safe CSV matching." >&2
  exit 1
fi
if ! [[ "$MIN_N" =~ ^[0-9]+$ ]] || (( MIN_N < 2 )); then
  echo "ERROR: MIN_N must be an integer of at least 2; observed: $MIN_N" >&2
  exit 1
fi

mkdir -p "$PHENO_DIR" "$RESULT_DIR"

# Match CSV Unique.ID to the GRM/FAM IDs, preserve GRM order, and write the
# headerless GCTA phenotype files and FID/IID keep files. The BED itself has no
# IDs, so the corresponding .fam file is the BED ID boundary checked here.
python3 - \
  "$GRM_PREFIX.grm.id" \
  "$BFILE_PREFIX.fam" \
  "$PHENO_DIR" \
  "$MIN_N" \
  "$WHOLE_CSV" \
  "$URBAN_CSV" \
  "$RURAL_CSV" <<'PY'
import csv
import math
import os
import sys
from collections import Counter

grm_id_path, fam_path, outdir, min_n_text, whole_path, urban_path, rural_path = sys.argv[1:]
min_n = int(min_n_text)
traits = ["Triglycerides", "HDL_cholesterol", "LDL_cholesterol", "Total_cholesterol"]
trait_paths = {
    "whole": whole_path,
    "urban": urban_path,
    "rural": rural_path,
}

def read_id_pairs(path, label):
    pairs = []
    with open(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) < 2:
                raise SystemExit(f"ERROR: {label} line {line_number} has fewer than two columns: {path}")
            pairs.append((fields[0], fields[1]))
    if not pairs:
        raise SystemExit(f"ERROR: no IDs found in {label}: {path}")
    duplicates = [pair for pair, count in Counter(pairs).items() if count > 1]
    if duplicates:
        raise SystemExit(f"ERROR: duplicate FID/IID pairs in {label}: {duplicates[:5]}")
    return pairs

def read_traits(path, population):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = ["Unique.ID", *traits]
        missing = [name for name in required if name not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"ERROR: {population} CSV is missing columns {missing}: {path}")
        rows = {}
        for line_number, row in enumerate(reader, 2):
            uid = (row["Unique.ID"] or "").strip()
            if not uid:
                raise SystemExit(f"ERROR: blank Unique.ID at {path}:{line_number}")
            if uid in rows:
                raise SystemExit(f"ERROR: duplicate Unique.ID {uid!r} in {path}")
            rows[uid] = row
    if not rows:
        raise SystemExit(f"ERROR: no participant rows in {path}")
    return rows

def unique_id_lookup(pairs, column):
    counts = Counter(pair[column] for pair in pairs)
    return {pair[column]: pair for pair in pairs if counts[pair[column]] == 1}

def phenotype_value(text, path, uid, trait):
    value_text = (text or "").strip()
    if value_text in {"", "NA", "NaN", "nan", "N/A"}:
        return "-9", False
    try:
        value = float(value_text)
    except ValueError as exc:
        raise SystemExit(
            f"ERROR: nonnumeric {trait} value {value_text!r} for UID {uid!r} in {path}"
        ) from exc
    if not math.isfinite(value):
        raise SystemExit(f"ERROR: nonfinite {trait} value for UID {uid!r} in {path}")
    return format(value, ".17g"), True

grm_pairs = read_id_pairs(grm_id_path, "GRM ID file")
fam_pairs = read_id_pairs(fam_path, "BED/FAM file")
fam_set = set(fam_pairs)
grm_not_in_fam = [pair for pair in grm_pairs if pair not in fam_set]
if grm_not_in_fam:
    raise SystemExit(
        "ERROR: GRM contains FID/IID pairs absent from the BED/FAM file; examples: "
        + repr(grm_not_in_fam[:5])
    )

population_rows = {
    population: read_traits(path, population)
    for population, path in trait_paths.items()
}
whole_uids = set(population_rows["whole"])
urban_uids = set(population_rows["urban"])
rural_uids = set(population_rows["rural"])
if not urban_uids.issubset(whole_uids) or not rural_uids.issubset(whole_uids):
    raise SystemExit("ERROR: Urban and Rural UIDs must be subsets of the whole-population UIDs.")
overlap_groups = urban_uids & rural_uids
if overlap_groups:
    raise SystemExit(f"ERROR: UIDs occur in both Urban and Rural files: {sorted(overlap_groups)[:5]}")

# Select the GRM column that carries Unique.ID. IID is preferred only when the
# overlap is tied and both columns resolve to the same FID/IID pairs.
iid_lookup = unique_id_lookup(grm_pairs, 1)
fid_lookup = unique_id_lookup(grm_pairs, 0)
iid_overlap = whole_uids & set(iid_lookup)
fid_overlap = whole_uids & set(fid_lookup)
if len(iid_overlap) > len(fid_overlap):
    id_column = 1
    id_label = "IID"
elif len(fid_overlap) > len(iid_overlap):
    id_column = 0
    id_label = "FID"
elif iid_overlap:
    common = iid_overlap & fid_overlap
    conflicting = [uid for uid in common if iid_lookup[uid] != fid_lookup[uid]]
    if conflicting:
        raise SystemExit(
            "ERROR: Unique.ID matches FID and IID equally but maps to different people; examples: "
            + repr(conflicting[:5])
        )
    id_column = 1
    id_label = "IID"
else:
    raise SystemExit("ERROR: no whole-population Unique.ID values match either GRM FID or IID.")

chosen_ids = [pair[id_column] for pair in grm_pairs]
if len(chosen_ids) != len(set(chosen_ids)):
    raise SystemExit(f"ERROR: chosen GRM {id_label} values are not unique; UID matching is ambiguous.")

print(f"GRM IDs: {len(grm_pairs)}")
print(f"BED/FAM IDs: {len(fam_pairs)}")
print(f"Unique.ID matched against GRM column: {id_label}")
print(f"Whole CSV-to-GRM overlap: {sum(uid in whole_uids for uid in chosen_ids)}")

count_path = os.path.join(outdir, "analysis_sample_counts.tsv")
with open(count_path, "w", newline="", encoding="utf-8") as count_handle:
    count_writer = csv.writer(count_handle, delimiter="\t", lineterminator="\n")
    count_writer.writerow(["population", "matched_ids", "trait", "nonmissing_n"])

    for population in ("whole", "urban", "rural"):
        path = trait_paths[population]
        rows = population_rows[population]
        matched = [(pair, rows.get(pair[id_column])) for pair in grm_pairs]
        matched = [(pair, row) for pair, row in matched if row is not None]
        if not matched:
            raise SystemExit(f"ERROR: no {population} UIDs match the GRM and BED/FAM IDs.")

        pheno_path = os.path.join(outdir, f"{population}.gcta.pheno")
        keep_path = os.path.join(outdir, f"{population}.keep")
        nonmissing = {trait: 0 for trait in traits}

        with open(pheno_path, "w", encoding="utf-8", newline="") as pheno_handle, \
             open(keep_path, "w", encoding="utf-8", newline="") as keep_handle:
            for (fid, iid), row in matched:
                values = []
                for trait in traits:
                    value, observed = phenotype_value(row[trait], path, row["Unique.ID"], trait)
                    values.append(value)
                    nonmissing[trait] += int(observed)
                pheno_handle.write("\t".join([fid, iid, *values]) + "\n")
                keep_handle.write(f"{fid}\t{iid}\n")

        print(f"{population}: matched IDs = {len(matched)}")
        for trait in traits:
            n = nonmissing[trait]
            count_writer.writerow([population, len(matched), trait, n])
            print(f"  {trait}: nonmissing N = {n}")
            if n < min_n:
                raise SystemExit(
                    f"ERROR: {population} {trait} has N={n}, below MIN_N={min_n}; REML was not started."
                )

print(f"Wrote phenotype/keep files and sample counts under: {outdir}")
PY

populations=(whole urban rural)
traits=(Triglycerides HDL_cholesterol LDL_cholesterol Total_cholesterol)

for population in "${populations[@]}"; do
  mkdir -p "$RESULT_DIR/$population"
  for trait_index in "${!traits[@]}"; do
    trait="${traits[$trait_index]}"
    mpheno=$((trait_index + 1))
    output_prefix="$RESULT_DIR/$population/$trait"

    echo "Running GCTA REML: population=$population trait=$trait mpheno=$mpheno"
    "$GCTA" \
      --reml \
      --grm "$GRM_PREFIX" \
      --pheno "$PHENO_DIR/$population.gcta.pheno" \
      --mpheno "$mpheno" \
      --keep "$PHENO_DIR/$population.keep" \
      --reml-maxit 100 \
      --thread-num "$THREADS" \
      --out "$output_prefix"

    if [[ ! -s "$output_prefix.hsq" ]]; then
      echo "ERROR: GCTA did not create the expected result: $output_prefix.hsq" >&2
      exit 1
    fi
  done
done

# Collect V(G)/Vp (SNP heritability), its SE, the raw 95% interval, LRT P value,
# and GCTA's analyzed N. Reconcile N against the preprocessing counts.
python3 - "$PHENO_DIR/analysis_sample_counts.tsv" "$RESULT_DIR" "$OUTDIR/heritability_summary.tsv" <<'PY'
import csv
import os
import sys

count_path, result_dir, summary_path = sys.argv[1:]
populations = ["whole", "urban", "rural"]
traits = ["Triglycerides", "HDL_cholesterol", "LDL_cholesterol", "Total_cholesterol"]

with open(count_path, newline="", encoding="utf-8") as handle:
    expected = {
        (row["population"], row["trait"]): int(row["nonmissing_n"])
        for row in csv.DictReader(handle, delimiter="\t")
    }

def read_hsq(path):
    values = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2:
                values[fields[0]] = fields[1:]
    if "V(G)/Vp" not in values or len(values["V(G)/Vp"]) < 2:
        raise SystemExit(f"ERROR: heritability estimate V(G)/Vp is absent from {path}")
    if "n" not in values:
        raise SystemExit(f"ERROR: analyzed sample size n is absent from {path}")
    return values

with open(summary_path, "w", newline="", encoding="utf-8") as handle:
    fieldnames = [
        "population", "trait", "h2_VG_over_Vp", "SE", "CI95_low_raw",
        "CI95_high_raw", "LRT_P_value", "N", "hsq_file"
    ]
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
    writer.writeheader()

    for population in populations:
        for trait in traits:
            path = os.path.join(result_dir, population, trait + ".hsq")
            values = read_hsq(path)
            h2 = float(values["V(G)/Vp"][0])
            se = float(values["V(G)/Vp"][1])
            n = int(float(values["n"][0]))
            expected_n = expected[(population, trait)]
            if n != expected_n:
                raise SystemExit(
                    f"ERROR: N mismatch for {population} {trait}: preprocessing={expected_n}, GCTA={n}"
                )
            p_value = values.get("Pval", [""])[0]
            writer.writerow({
                "population": population,
                "trait": trait,
                "h2_VG_over_Vp": h2,
                "SE": se,
                "CI95_low_raw": h2 - 1.96 * se,
                "CI95_high_raw": h2 + 1.96 * se,
                "LRT_P_value": p_value,
                "N": n,
                "hsq_file": path,
            })

print(f"All 12 REML analyses passed N reconciliation.")
print(f"Summary: {summary_path}")
PY

echo "Completed at: $(date)"
column -t -s $'\t' "$OUTDIR/heritability_summary.tsv" || cat "$OUTDIR/heritability_summary.tsv"
