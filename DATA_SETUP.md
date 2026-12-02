# Data setup

The repository contains study code. Use the approved study data bundle with the
paths shown below. The input bundle and generated results are ignored by Git.

## Starting inputs

| Path | Description |
| --- | --- |
| `data/raw/framingham/THGP_database_TurkanaOnly_corrected_merged_2025-10-02.csv` | Full Turkana cohort used to prepare the NMR input |
| `data/meta_analysis/raw/Meta_analysis_Frozen_April_2025.csv` | Frozen input for the global lipid meta-analysis |

From the repository root, run `Rscript run_lipoprotein_story.R`. The first stage
reproduces `data/raw/RAW_Data_for_NMR_ANALYSIS.csv` from the full cohort and
checks any existing copy before proceeding. The downstream modules treat this
CSV as an immutable input. They write prepared objects to `data/processed/`
and figures and tables to `results/`.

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

For a fresh setup, generate the NMR CSV first and run the Python prerequisites:

```bash
JULY_2026_MODULES=00 Rscript run_lipoprotein_story.R
python3 scripts/33_dietary_variable_audit.py
(cd data/raw && python3 ../../scripts/support/Framingham_CVD_turkana_script.py)
mv data/raw/RAW_Data_for_NMR_ANALYSIS_python_ran.csv data/raw/framingham/
```

The Python scripts require pandas and NumPy.
The supervised dietary models also require the Bioconductor package mixOmics.

Run `Rscript run_meta_analysis.R` for the global lipid analysis on its own.
The standalone figure builder reads analysis outputs plus the processed NMR
dataset. Its list of source paths is in `scripts/31_build_combined_manuscript_figures.R`.
