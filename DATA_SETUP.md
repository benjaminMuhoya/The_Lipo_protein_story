# Data setup

The repository contains study code. Use the approved study data bundle with the
paths shown below. The input bundle and generated results are ignored by Git.

## Starting inputs

| Path | Description |
| --- | --- |
| `data/raw/RAW_Data_for_NMR_ANALYSIS.csv` | Merged Turkana phenotypes with the legacy Nightingale NMR columns in their established order. Set `JULY_STORY_MERGED_NMR_INPUT` to use another local path. |
| `data/raw/watowich_sampling_sites.tsv` | Private site lookup. Use `Sampling.location`, `Y_latitude`, `X_longitude`, and optionally `Standardized_name`. The coordinate-QC table with `median_latitude`, `median_longitude`, and `coordinate_qc_pass` is also accepted. |
| `data/raw/Kenya_density_2020_2pt5_min.txt` | The [original 2020 GPW density grid](https://github.com/mwatowich/Multi-population_lifestyle_scales/blob/d6efdb04eec2498bcb1167f31a7ccb55b6883271/data/Kenya_density_2020_2pt5_min.txt). |
| `data/meta_analysis/raw/Meta_analysis_Frozen_April_2025.csv` | Frozen input for the separate global lipid meta-analysis. |

Run `Rscript run_lipoprotein_story.R` from the repository root. Eligibility
comes from the four-digit year prefix of `Unique.ID`. The runner excludes Magadi and participants whose
sampling sites lack a valid coordinate match before scoring. The inclusion
log records both UID and timestamp years and a reason for each exclusion.
The cutoff applies to the Turkana cohort.
The global meta-analysis continues to use its independent frozen input.

The runner stages the filtered, scored cohort and runs the original analysis
scripts in a fresh private directory. It preserves the merged source file.
Use `JULY_2026_MODULES=00,01,02,37,38 Rscript run_lipoprotein_story.R` to run
cutoff preparation, the lifestyle volcano and histograms, and the correlation circle.

## Watowich scores

The Turkana formulas follow the pinned [Watowich source revision](https://github.com/mwatowich/Multi-population_lifestyle_scales/tree/d6efdb04eec2498bcb1167f31a7ccb55b6883271/scripts).
The calculated fields are household style of life, material wealth,
subsistence, acculturation, traditional diet, market diet, the three-category
Turkana lifestyle classification, and site-level urbanicity.

The crosswalk uses the corrected language field, current household
salt/sugar/oil frequency questions, and the direct milk-type question. Blood
frequency uses the continuity field when the original is missing. The
acculturation formula references the education value it computes. Material
wealth follows the published electricity default. Traditional diet keeps the
direction of the public script, with higher scores indicating more
traditional consumption.

The established `MW_scores_*` fields, including any older `*_trim` slots needed
by NMR preprocessing, receive the new Watowich values. No additional trimming
is applied to those scores. `PeriUrban` is the pipeline spelling of the
published peri-urban category. Urbanicity uses the cutoff cohort for site
summaries and leaves sites with fewer than five records used in the published
sex-count step, incomplete site inputs, or unavailable coordinates unscored.

## Additional inputs by analysis

| Path or command | Analysis |
| --- | --- |
| `data/raw/turkana_mvpa_8Mar2024.txt` | Activity and environmental analysis |
| `data/raw/framingham/RAW_Data_for_NMR_ANALYSIS_python_ran.csv` | Framingham and composite risk |
| `data/raw/framingham/cvd_risk_results_male_female.csv` | Sampling location names and coordinates |
| `data/raw/framingham/turkana_apoe_19Aug2025.txt` | APOE analysis |
| `data/raw/environmental/participants_with_temp.csv` and `data/raw/environmental/temperature.csv` | Temperature linkage and validation |
| `python3 scripts/33_dietary_variable_audit.py` | Generates the dietary variable table used by module 34 |
| `results/CEPTresults/<trait>/*_LMM.assoc.txt` | GEMMA inputs to the CETP plots and triglyceride allele-frequency analysis |

Framingham and environmental participant tables, when supplied, are restricted
to the same eligible IDs. Any staged Framingham lifestyle labels come from the
new scores. To generate a dietary audit for the cutoff cohort, run
`python3 scripts/33_dietary_variable_audit.py` inside the printed private run
directory, then launch the dietary modules there with `Rscript run_all.R`.
Stage any independently generated association results in that run only after
checking that they use the intended cohort.

The Python scripts require pandas and NumPy.
The supervised dietary models also require the Bioconductor package mixOmics.

## CardioChek lipid recovery audit

From a private prepared run directory, audit the original field measurements with
`python3 scripts/support/audit_cardiochek_lipid_recovery.py data/raw/RAW_Data_for_NMR_ANALYSIS.csv data/processed/cardiochek_audit`.
The audit applies the Friedewald equation to numeric strip measurements in mg/dL
and follows the analyzer's triglyceride limit of less than 400 mg/dL. It flags
potential total cholesterol or HDL reconstructions from non-HDL and records
whether the reconstruction agrees with recorded LDL to within 1 mg/dL.
The input and main analysis continue to use their recorded values. Keep the
candidate table private because it contains participant IDs.

Run `Rscript run_meta_analysis.R` for the global lipid analysis on its own.
The standalone figure builder reads analysis outputs plus the processed NMR
dataset. Its list of source paths is in `scripts/31_build_combined_manuscript_figures.R`.
