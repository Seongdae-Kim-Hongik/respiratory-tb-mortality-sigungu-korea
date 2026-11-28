# Analysis code: district-level respiratory tuberculosis mortality and area characteristics in the Republic of Korea, 2011-2024

Code-only repository (version 1.0.0).

This repository contains the data-processing and analysis code for an ecological spatio-temporal analysis of sex- and age-standardised respiratory tuberculosis mortality in 229 districts of the Republic of Korea, 2011-2024. No data, results or manuscript files are included. All inputs are publicly released aggregate statistics.

## Software
Python 3.9 (pandas, numpy, geopandas, statsmodels, pymannkendall), R 4.6.0 with R-INLA 25.10.19, sf and spdep. Models were fitted by integrated nested Laplace approximation (INLA) with one thread; model comparison used the deviance information criterion (DIC) and the widely applicable information criterion (WAIC) reported by INLA.

## Conventions
No constant is added to counts, offsets, expected values or covariates (no +1 or +0.5), except in one diagnostic comparison of Moran's I with and without +0.5 (script 88X). Missing values are kept as missing; the only zero fill is for 5-year age groups above 85 years that are absent from some population tables (zero residents).

## Environment variables

- `ST_REF_DATASET`: path to the reference SQLite dataset of district-year indicators (public statistics compiled by district and year)
- `HW_SK`: folder holding `02_패널/` (district death counts by cause from Statistics Korea table DT_1B34E13, notification-based expected counts) and `00_원천/` (national deaths by cause, sex and age, table DT_1B34E01)
- `ST_FBDZIP`: folder with resident registration population by district, sex and 5-year age group, one CSV per year
- `ST_SHP`: district boundary shapefile (229 districts)
- `ST_GRAPH`: INLA graph file of the 593-edge contiguity graph
- `SK, L, SC, DB`: project root, analysis folder, script folder and reference dataset (set by ./env.sh)
- `ST_THREADS`: INLA threads (1 used)
- `SK_RSLOTS`: parallel R jobs (1 used)

## Order of execution

| Step | Script | Purpose |
|---|---|---|
| 1 | `01_스크립트/99L_build_Estd_tbd.py` | Respiratory tuberculosis (ICD-10 A15-A16) death counts by district, reconciliation with national totals, and indirectly sex- and age-standardised expected counts (national rates by sex and 18 age bands applied to the district resident population); age-only, sex-only and crude versions |
| 2 | `04_분석/TBD/build_pool_from_sqlite_tbd.py` | District-year covariate pool from the reference dataset |
| 3 | `04_분석/TBD/gate/code/10_tbd_cell_gate.py, 04_분석/TBD/gate/code/12_tbd_cases_jump_poisson.py` | Cell-level checks (year jumps, boundary changes, unit breaks) and outcome-jump verdict |
| 4 | `04_분석/TBD/make_pool_sets_tbd.py` | Model settings sets_TBD_<version>.json and hypothesis table, hashed before fitting |
| 5 | `ST_VER=<version> python3 01_스크립트/80_build_disease_panel_v.py TBD` | Analytic panels (main and sensitivity versions) |
| 6 | `04_분석/TBD/make_nco_perio.py` | Negative-control outcome panel used by 88g |
| 7 | `bash 04_분석/TBD/run_tbd_chain.sh` | Main model, sensitivity versions, likelihoods, period models and maps, emerging hot spots, extra analyses, Knorr-Held models, multiverse, sensitivity suite, posterior predictive checks |
| 8 | `python3 04_분석/TBD/90_tbd_summary_numbers.py` | Robustness verdicts, E-values, false discovery rates and the numbers file used for all reported values |
| 9 | `05_figures/figs_tbd.py` | Figures from the results and numbers files |

## Data sources
Statistics Korea cause-of-death statistics on KOSIS (district table DT_1B34E13, national table DT_1B34E01), resident registration population (Statistics Korea, KOSIS), Korea Disease Control and Prevention Agency tuberculosis notifications, Korea Community Health Survey district estimates and other national district indicators.

## Korean identifiers
Folder names (`01_스크립트/` scripts, `02_패널/` panels created by the code, `04_분석/` analysis), some column and region names, variable labels and console messages are in Korean because the source tables and the shared pipeline are Korean; they are left unchanged so that the code runs on the original files. Comments are in English or were removed.

## Licence
MIT (see LICENSE).

## Citation
See CITATION.cff.
