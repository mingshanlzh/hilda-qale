# R code: High-Dimensional Distributions of Quality-Adjusted Life Expectancy: A Panel Data Approach

Shan Jiang, Ali Furkan Kalay, Bonny Parkinson, Richard Cookson, Yuanyuan Gu. Code version of 28 November 2026, for the manuscript file of 13 November and the appendix file of 14 November 2026 as updated on 28 November 2026.

## 1. Files

| File | What it does | Lines |
|---|---|---|
| `00_functions.R` | Functions shared by the three scripts: closed-form Gompertz survival, income paths, utility curves and anchors, integration, ABS calibration, inequality measures, age adjustment, bootstrap | ~320 |
| `01_main_analysis.R` | One training window: panel assembly, multiple imputation, survival models, utility types and curves, income-transition models, static and dynamic predictions, old-age calibration | ~390 |
| `02_final_results.R` | Final Wave 24 results: samples, LE and QALE by age, sex and SEIFA with age-adjusted gaps, inequality decomposition, EDE and equity weights, remoteness, stress test, survival-parameter draws, complete-case refit | ~320 |
| `03_validation.R` | Out-of-sample validation and the checks quoted in the text: utility validation, prediction rules, income transitions, static versus dynamic, ABS gradient, deaths 2020-2023 | ~470 |

Table and figure code (LaTeX tables, ggplot figures) is not included; every number in the tables and the text is in the objects the scripts save, under the names given in section 3.

## 2. How to run

Put the four files in `C:/data/code/` and run from `C:/data` (each script calls `setwd("C:/data")`):

```
Rscript code/01_main_analysis.R 24      # final predictions, Waves 12-24
Rscript code/01_main_analysis.R 19      # primary validation split
Rscript code/01_main_analysis.R 17      # then 18, 20, 23
Rscript code/02_final_results.R
Rscript code/03_validation.R
```

Inputs under `C:/data`: `HILDA/HILDA_2024 wave/Combined_l240c.dta` to `Combined_x240c.dta` (HILDA Release 24.0c, Waves 12-24), `HILDA/HILDA_2024 wave/Master_x240c.dta` (Release 24.0c master file: year of birth and deaths), `results_20260614/cross sectional approach/DO004_20112024.xlsx` (ABS life tables by IRSAD decile, 2011-2024) and `references/Rodda 2025 VIH/1-s2.0-S1098301525001226-mmc6.xlsx` (supplementary file 6 of Rodda et al. 2025, sheets S2.3 and S2.4). Packages: tidyverse, data.table, haven, survival, flexsurv, splines, mice, nnet, readxl, lme4, MASS (tested with R 4.3.3).

`01_main_analysis.R` writes `results/window_12_<wave>/`, which holds unit-record data and must stay with the licensed data. `02_final_results.R` and `03_validation.R` write aggregates only (`results/final_results*.csv`, `results/validation*.csv`). Most of the run time is the imputation (`mice`, one imputation, 10 cycles); the predictions take minutes.

## 3. Where each result comes from

| Paper | Script, section | Saved object |
|---|---|---|
| Table 1, Table S3.1 | 02, section 2 | `samples` |
| Table 2 Panel A, Table S5.1 | 03, section 2 | `uval_metrics` (window 19) |
| Table 2 Panel B, Table S5.4 | 03, section 3 | `rules_metrics` (window 19) |
| Table S5.2, Table S5.3, Figure S5.1 | 03, section 2 | `uval_boot`, `uval_scoreboard`, `uval_within_sd` |
| Section S5.4, comparison by target year | 03, section 2 | `uval_horizons` (pooled over horizon cells by their sum of weights) |
| Table S5.5 | 03, section 3 | `rules_boot` (September rules), `rules_boot_eb` (shrunk anchor rows) |
| Table S5.6 | 03, section 3 | `rules_metrics` (all windows) |
| Table 3, Tables S6.2-S6.3 | 03, section 6 | `abs_rows` (row 3; row 6 for the note), `abs_windows`, `abs_cells` |
| Table 4, Table S6.4, Figure S6.1 | 03, section 5 | `table4`, `static_dynamic_by_income`, `static_dynamic_windows` |
| Table 5, Table S4.1 | 02, section 3 | `qale_cells`, `le_cells` |
| Table 6 | 02, section 4 | `table6_A`, `table6_B`, `table6_C` |
| Figure 1 | 03, section 2 | comparison set of window 19 (unit-record, not saved) |
| Figure 2, Tables S6.1, S6.6, S6.7 | 03, section 4 | `transition_matrices`, `transition_accuracy`, `transition_logloss`, `mobility` |
| Tables S2.1-S2.2 | 02, section 9 | `complete_case`, `complete_case_gradient` |
| Tables S3.2-S3.4 | 01, section 4 | `cox_ph_tests.rds`, `distribution_selection_aic_bic.rds`, `gompertz_models.rds` |
| Table S3.5 | 02, section 7 | `agevarying` |
| Table S3.6 | 03, section 7 | `deaths_by_risk`, `deaths_by_seifa`, `deaths_summary` |
| Tables S4.2-S4.3 | 02, section 5 | `remoteness_cells`, `remoteness_gaps`, `intersections` |
| Table S4.4 | 02, section 7 | `stress` |
| Table S6.5 | 02, section 6 | `one_vs_30_paths` |
| Tables S7.1-S7.2 | 02, section 6 | `calibration_means`, `calibration_gaps` |
| Section S6.4, one path against thirty in the validation cohort (paired differences) | 03, section 5 | `one_vs_30_validation` |
| Table S7.3 | 02, section 8 | `survival_draws` |
| Checks quoted in the text (imputed values of later deaths, analysis set, covariate change, utility floor, non-annual transition pairs, SF-6D and income moves with the held-out log loss) | 03, sections 4 and 8 | `check_*`, `transition_pairs`, `transition_sf6d` |

## 4. Switches and version note

`01_main_analysis.R` has two switches. `RESUME <- TRUE` skips the data assembly and the imputation and starts from the `df_after_imputation.rds` and `mice_result.rds` saved by an earlier run of the same window (the imputation is the slow step; the rest of a window takes about five minutes). `NO_LEAK_IMPUTATION <- TRUE` is a sensitivity check for the validation windows in which the death indicator used as an imputation predictor counts only deaths up to the end of the training period. `02_final_results.R` has `CLUSTER_RULE`: `"block"` (as reported: ten consecutive cross-wave identifiers) or `"household"` (the Wave 24 household, read from the wave file).

The results of the paper were first produced in three rounds of scripts (June, September and October 2026). This code puts them into one pipeline. It was checked in two ways. On simulated HILDA-shaped files, the original scripts and this code gave identical completed panels, imputations, fitted models and individual predictions, and about 10,000 output numbers agreed to within 1e-9. On the HILDA data, the code run from the saved imputation reproduced the June 2026 predictions of every window to 1e-7 or better and the fitted models to 1e-15 before the corrections below were applied. The numbers of the 20261106 version of the paper were the output of the 6 November version of this code run on the HILDA data on 6 November 2026 (`01_main_analysis.R` for the six windows from the saved imputations, then `02_final_results.R` and `03_validation.R`). The numbers of the paper as updated on 27 November 2026 were the output of the 27 November version, run the same way (the deaths of the final window from the Release 24 master file, everything else as on 6 November). The numbers of the paper as updated on 28 November 2026 are the output of this version, run in full on 28 November 2026: the six windows from the Release 24 files, each with its own imputation, then `02_final_results.R` and `03_validation.R`.

Putting the code together found four errors in the earlier scripts, which this code corrects; the 20261106 version of the paper carries the corrected numbers.

1. The lookup of the published utility norms (the standard cross-sectional comparator of Table 2, Table S5.1 and Figure 1) matched on the wrong quintile. Corrected, the ranking of the approaches is unchanged, and the published norms predict little within-quintile variation, like the other cross-sectional profiles.
2. In the Waves 12-24 run the residuals that define the utility-trajectory types were written back to the panel out of alignment for the respondents who joined in 2023-2024, so 789 of the 15,424 people in the analysis set (5.1%) had the wrong type. The Wave 24 QALE results changed slightly; LE and the validation results did not.
3. Imputed values of the categorical variables were kept as factor level codes; this mattered only for remoteness (42 Wave 24 respondents).
4. In the mobility check of the history-dependent income model, the count behind each person's running mean was the row number of the whole file, so the simulated running mean hardly moved (Table S6.7).

**One data release for everything (28 November 2026).** Until 6 November every window read Waves 12-23 and the master file from Release 23.0c and Wave 24 from Release 24.0c. On 27 November the deaths of the final window were taken from the Release 24 master file, and the panel, the imputation and the validation windows were left as they were. This version reads every wave file and the master file from Release 24.0c (`HILDA_DIR` and `MASTER_FILE` in `01_main_analysis.R`). The year of birth, the death indicator used as a predictor in the imputation and the year of death therefore come from one release in every window, and the validation windows count only the deaths up to the end of their own training period (section 4.2). The estimation file of the final window has 220,907 person-waves from 28,960 people (27 November: 220,552 and 28,627) and 1,478 deaths (834 men and 644 women, against 1,478 on 27 November), of which 1,467 enter the Gompertz fit (start-stop interval of five years or less). The analysis set is all 15,800 Wave 24 respondents with a positive weight (27 November: 15,424 of 15,797). The Wave 24 file now counts 17,402 adults aged 20 and over (17,069 before): the 333 added are people in responding households who were not interviewed and had no year of birth in the Release 23 master file. The covariates of the age-varying Gompertz model (`02_final_results.R`, section 7) are now taken from the Schoenfeld tests of the same window (the single covariates with p < 0.05) instead of a fixed list. On the Release 24 panel obesity among men no longer rejects (p = 0.91, against 0.045 before), so the model has shape effects for partnership and low life satisfaction among men and for low BMI and low and high life satisfaction among women. One record row is no longer meaningful: `September version in full` in `final_results_stress.csv` reproduces the September calibration with the weight as stored (negative codes included), and that calibration breaks down now that the Wave 24 file holds 1,357 people who were not interviewed and carry the weight code -10. The row is kept for the record and is not used in the paper. The imputation of every window is new (same settings and seed), so every result differs slightly from the 27 November values. Three outputs were added for numbers quoted in the text: `uval_horizons` (`03`, section 2, where the text pools the cells by their sum of weights), `one_vs_30_validation` (`03`, section 5) and the log-loss columns of `transition_sf6d` (`03`, section 4.5). `one_vs_30_overall` (`02`, section 6) gives the same paired comparison for the whole Wave 24 analysis set and is not quoted in the paper.

One quantity is not reproducible to the last digit across machines: the draw-based columns of Table S7.3 (SD, interval and mean over the 200 draws). `MASS::mvrnorm` maps the seeded normal draws through the eigenvectors of the covariance matrix, whose signs can flip when the matrix is reproduced to 1e-11 rather than exactly, so the same seeds can give a different, equally valid, sample of parameter draws and the draw summaries can differ at the second decimal. The point estimates in that table do not depend on the draws.

## 5. Data

The HILDA unit-record data cannot be shared by the authors. They are available to approved researchers from the Australian Data Archive Dataverse (https://dataverse.ada.edu.au) under the DSS Longitudinal Studies Data Access and Use Guidelines. The ABS life tables (DO004) and the supplementary file of Rodda et al. (2025) are public.
