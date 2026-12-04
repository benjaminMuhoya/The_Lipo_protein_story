# Lipoprotein Story

Self-contained, modular reorganization of the April 2026 NMR workflow. Original scripts and raw inputs are immutable references. Generated or cleaned data are written only to `data/processed/`; analysis outputs are grouped under `results/<analysis>/`.

## Run

Use R 4.5.2 or a compatible recent R release. From the project root, install
the required packages once:

```bash
Rscript install_dependencies.R
```

Put the approved input bundle in the locations listed in [Data setup](DATA_SETUP.md).
Run the workflow from the repository root:

```bash
Rscript run_lipoprotein_story.R
```

The runner takes the first four digits of `Unique.ID` as the Turkana cohort
year, retains participants through 2024 with verified site GPS outside Magadi,
and calculates the eight Turkana
[Watowich lifestyle measures](https://github.com/mwatowich/Multi-population_lifestyle_scales/tree/d6efdb04eec2498bcb1167f31a7ccb55b6883271)
before running the analyses, lifestyle distributions, correlation circle, and
manuscript figure builder. Each run writes to
a private directory under `data/processed/watowich_through_2024/`. Its logs
report cohort inclusion, UID and timestamp disagreements, and score coverage.
Use `Rscript run_all.R` from that run directory to rerun selected modules on
the same prepared cohort.

The runner validates inputs, executes modules independently, continues after module errors, verifies raw-file hashes, records session information, and writes execution and output manifests under `logs/`.

## Run one analysis independently

Every numbered script can also initialize itself in a clean R session. From the project root, use:

```bash
Rscript scripts/21_lipoprotein_cargo_enrichment.R
Rscript scripts/22_subclass_particle_number_lifestyle.R
```

Replace the filename with any other numbered module. The same scripts can be launched from inside `scripts/`, sourced from RStudio, or run with `JULY_2026_PIPELINE_ROOT` set explicitly. Each script locates the project, loads shared helpers and required packages, validates its inputs, and writes to its existing analysis-specific folder under `results/`. Modules that use the core NMR workspace recreate the prepared objects when necessary. Framingham downstream modules load `data/processed/framingham_two_group_analysis_dataset.rds` and give a clear missing-input error if the preparation module has not yet created it.

## Long-running analyses from Terminal

From any directory, run:

```bash
Rscript scripts/run_long_analyses.R
```

This runs the CLR/PERMANOVA analysis followed by the retained marker-to-metabolite mediation analysis. Results are written to their existing analysis folders under `results/`. Live and historical console output is appended to `logs/long_analyses_console.log`; `logs/long_analyses_status.csv` is updated after every module.

## Inputs

- `data/raw/RAW_Data_for_NMR_ANALYSIS.csv`
- `data/raw/turkana_mvpa_8Mar2024.txt`
- `data/raw/framingham/` contains the upstream cohort, APOE, sample-map, CVD metadata, and existing Python-derived Framingham dataset.

## Authoritative methods

`scripts/original/NMR_Volcanoes_Apr_2026.R` controls current NMR preprocessing, volcano, interactions, field correlations, subclass, fatty-acid, bootstrap, activity, composition, heatmap, and marker-to-metabolite mediation methods. Unique inflammation, environmental, and risk-association work is retained from the project-local `NMR_2025.R`. Framingham data preparation and risk models are corrected from the standalone Framingham script.

Shared paths, validation, palettes, labels, and bootstrap helpers are under `R/`.

## Lipoprotein relative-cargo analysis

`scripts/21_lipoprotein_cargo_enrichment.R` performs subclass-specific relative-cargo CLR regressions; it is not a category over-representation enrichment test. It tests relative TG, PL, CE, and FC composition within every HDL, LDL, VLDL, and IDL subclass using four-part zero replacement and CLR transformation, followed by Rural-reference HC3 lifestyle models adjusted for a three-degree-of-freedom age spline and sex. BH correction is applied once across all 56 subclass-by-cargo tests. Complete statistics, exact CLR analysis data, diagnostics, significant results, and the FDR-significant forest plot remain under `results/lipoprotein_cargo_enrichment/` for path compatibility.

The lifestyle-volcano coefficients use the same Rural reference and report Urban minus Rural. Outcomes are explicitly described as log10-transformed, z-standardized processed abundances. The retained preprocessing applies the documented IQR exclusion once before and once after transformation. The composition module retains its subclass-comparison PERMANOVA and additionally reports covariate-adjusted Rural-versus-Urban PERMANOVA results separately for each subclass, with dispersion diagnostics and interpretation qualifiers.

## Global lipid meta-analysis modules

Modules 23–26 use the unchanged input `data/meta_analysis/raw/Meta_analysis_Frozen_April_2025.csv` (SHA-256 `81d4cdcc5845397542cc799f1b471f0f58ca4d2cd0257c2473ff03ec2c247076`). Run all of them without rerunning the NMR modules with `Rscript run_meta_analysis.R`, or run any numbered script directly with `Rscript scripts/<script>.R`.

- `23_meta_pairwise_cohens_d.R`: true pairwise Cohen's d versus Framingham.
- `24_meta_population_lipid_distributions.R`: population lipid distributions.
- `25_meta_population_clustering.R`: scaled total cholesterol and LDL/HDL-ratio clustering.
- `26_meta_geographic_analysis.R`: absolute-latitude, region, and biome analyses.
- `29_meta_cross_cohort_heritability.R`: cross-cohort heritability using the updated Turkana whole-population estimates and published comparison cohorts.

Outputs are under `results/meta_analysis/<analysis>/`, including figures, complete tables, logs, diagnostics, exact plot data where applicable, and manifests. Dependencies are `dplyr`, `ggplot2`, and `cluster`; modules validate their own requirements and columns.

Modules 23, 24, 26, and 29 reproduce retained methods. Module 25 reproduces the intended clustering after fixing the original loss of pooled population labels. Region and biome are labeled new methodological additions because the attached source cleaned those fields but did not contain analyses; module 26 adds participant-N-weighted descriptions and weighted linear models for them separately.

The final batched ANOVA, its batch-standardized contrasts, and its forest plot are intentionally excluded. The archived attached source at `scripts/original/meta_analysis_attached.R` is retained for provenance and is never executed.

The main runner supports targeted execution without unrelated modules, for example `JULY_2026_MODULES=23,25,29 Rscript run_all.R`. Values may be module numbers or full filenames.

## Dietary, CETP, and candidate-SNP workflows

The main runner now includes scripts 34, both scripts numbered 35, and both scripts numbered 36. It reports and skips these modules when the Python dietary-audit output or required GEMMA/allele-frequency inputs are absent. Run a specific duplicate-number module by its full filename; selecting `35` or `36` runs both scripts with that number.

Separate scripts generate the sampling map (32), sample-size and lifestyle
figures (37), combined Manhattan plot (37), and the field/NMR correlation
overview (38). The GCTA/Savio heritability estimation scripts run separately.
The CETP regional figures and allele-frequency comparisons consume existing
GEMMA results.

## Combined manuscript figures

After the required analyses have completed, run the final plotting-only stage independently:

```bash
Rscript scripts/31_build_combined_manuscript_figures.R
```

It assembles Figures 1–5 under `results/combined_manuscript_figures/figures/`, validates source availability, and writes the panel source manifest under `tables/`. It can be enabled as the final optional runner stage with `JULY_RUN_COMBINED_FIGURES=1 Rscript run_all.R`; it never reruns statistical models.

To rebuild the subclass figure on its own, run
`COMBINED_FIGURE_ONLY=4 Rscript scripts/31_build_combined_manuscript_figures.R`
from the prepared run directory. It uses the processed NMR data and the
subclass abundance, cargo enrichment, and particle-number outputs from
modules 05, 21, and 22. The left column contains the abundance donuts and
lifestyle forest plots. The right column contains the positive and negative
SCLQT–NMR circles and the matched-subclass Pearson |r| dot plot. The dot plot
marks strengths below 0.30 and highlights `S_HDL_P`.

### Local publication workspace

Run `python3 scripts/support/prepare_publication_workspace.py VERIFIED_RUN PUBLICATION_FOLDER`
from the code checkout to set up the private manuscript workspace from a
verified run. The workspace has runnable scripts under `scripts/`, analysis
outputs under `results/`, and graphics under `figures/`. Combined figure
tables and diagnostics are in `results/combined_results/`, and exports are in
`figures/combined_figures/`. The existing analysis paths resolve to these
locations, so the same figure command works from the publication folder.
`results/imported_run_manifest.csv` records the source and checksum of the
files at import.

The `figures/` directory contains the saved manuscript exports. Rebuilt figures
are written under `results/combined_manuscript_figures/figures/` for comparison.
