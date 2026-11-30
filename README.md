# High-Dimensional Distributions of Quality-Adjusted Life Expectancy: A Panel Data Approach

Shan Jiang, Ali Furkan Kalay, Bonny Parkinson, Richard Cookson, Yuanyuan Gu

Code and manuscript for the coauthors.

`code/` holds the R code, version of 28 November 2026. This is the full rerun on HILDA Release 24.0c. `code/README.md` explains how to run the scripts and which script and saved object give each table and figure.

`manuscript/HILDA_manu_20261130.docx` is the manuscript, version of 30 November 2026.

The HILDA unit-record data are not in this repository and must not be added to it. They are available only to approved users under the DSS licence (see section 5 of `code/README.md`). `01_main_analysis.R` saves unit-record files under `results/window_12_<wave>/`. The `.gitignore` file blocks data files (`.dta`, `.rds`, `.RData`) and the `results/` folder, so they cannot be committed by mistake.
