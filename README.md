# Analysis code: district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024

Code-only repository (version 1.0.1). Archived version: https://doi.org/10.5281/zenodo.24768822

Changes in 1.0.1: figure script layout only (quintile classes, north arrow and scale bar on maps; value labels and legend on the rate-ratio plot). Model code, inputs and fitted results are unchanged from version 1.0.0.

This repository holds the code for an ecological spatio-temporal analysis of respiratory tuberculosis deaths (ICD-10 A15-A16) in 229 districts of the Republic of Korea, 2011-2024. It contains no data, results or manuscript files. All inputs are publicly released aggregate statistics.

## Software
Python 3.9 (pandas, numpy, geopandas, statsmodels, matplotlib), R 4.x with INLA, sf, spdep and jsonlite. INLA runs with one thread (`num.threads = "1:1"`).

## Folder layout expected by the code
`ST_ROOT` is the folder that contains this repository's `01_스크립트/` plus the following input folders, which are not distributed:

| Folder or file | Content | Source |
|---|---|---|
| `00_shp/final.shp` | District boundaries (229 districts, 2024 boundaries) | Statistical Geographic Information Service |
| `02_패널/TBD_Estd3.csv` | District-year deaths and expected deaths by indirect sex-and-age standardisation | Built by `00_upstream_expected/` from KOSIS tables DT_1B34E13 (district deaths by underlying cause), DT_1B34E01 (national deaths by cause, sex and age) and resident registration population |
| `04_분석/TBD/graph_593.graph` | INLA adjacency graph of the 229 districts (593 edges; island districts linked to the nearest district) | Derived from the boundary file |
| `R3_INPUT/공용공변량_v2.csv` | District-year covariates (one row per district-year, 2011-2024) | Public statistics listed below |
| `R3_INPUT/공용공변량_v2_칸상태.csv` | Cell status of each covariate value (observed, summed, interpolated, assigned) | Same |

Set `R3_INPUT` to the folder that holds the two covariate files.

Main-model covariates and sources: medical aid type 1 treated patients per 100,000 (National Health Insurance Service medical aid statistics); suspected diabetes and past pulmonary tuberculosis shares at national health screening (National Health Insurance Service screening statistics); current smoking and high-risk drinking (Korea Community Health Survey); general hospitals per 100,000 and long-term care hospitals per 100,000 aged 65 years or older (health care institution statistics); urban-zone population share, physicians per 1,000, sex ratio and fiscal autonomy (KOSIS local indicators); share aged 80 years or older (resident registration population). Sensitivity covariates: university graduate share (Population and Housing Census 2015 and 2020), older single-person households, livelihood-security recipients and public health facility use.

## Order of execution
1. `00_upstream_expected/`: `extract_tbd_source.py`, `build_pool_tbd.py`, `40_region_crosswalk.py`, `99L_build_Estd_tbd.py`, `99L2_build_Estd3_tbd.py` build the deaths and expected deaths. These are the same scripts used to build `TBD_Estd3.csv`; they read the paths described in their environment variables (`ST_TBD_RAW`, `ST_TBD_SOURCE`, `ST_TBD_NATIONAL`, `ST_FBDZIP`, `ST_KOSIS_POP2025`, `ST_PROJECT`). The expected-death file also holds 2025 rows, which the analysis does not use.
2. `ST_ROOT=<folder> R3_INPUT=<folder> bash 01_스크립트/run_chain.sh` runs, in order: analytic panels for the main version and eight sensitivity versions (`80_R3_build_inputs.py`), the expected row and variable lists used by the pre-fit checks (`make_expected_rows_R3.py`), sensitivity inputs (`88g_R3_prep.py`), the main model, sensitivity versions, multiverse, likelihood comparison, period models and maps, spatial and space-time structures, the alternative analyses, posterior predictive checks, separately reported analyses, and the robustness summary (`90_R3_collect.py`).
3. `02_figures/fig_tbd.py <results_std3 folder> <boundary file> <output folder>` draws Figures 1 and 2 from the fitted outputs.

Every `inla()` call passes through `01_스크립트/_R3_prelude.R` and `01_스크립트/inla_guard_v1.R`, which compare the rows, years, fixed-effect variables and thread setting of each fit with lists made before fitting, and stop on any mismatch or failed fit. Fits require `R3_FIT_APPROVED=YES` and `R3_FIT_OK=1`, which the runner sets.

## Robustness rule
A hypothesis covariate is robust when it is credible in the main model, credible in at least 75% of multiverse specifications that include it with sign agreement of at least 95%, and credible with the same sign in at least 80% of the 63 alternative analyses (`90_R3_collect.py`). Separately reported analyses (education, livelihood-security recipients, older single-person households, public health facility use, without long-term care hospitals, 2011-2020) are not counted in the rule.

## Known failure
In the reported run, the beta-binomial model fitted only for likelihood comparison in `81R_tbd_refit_lik.R` failed with an INLA program error (segmentation fault, also on INLA's automatic retry). The run stopped at that point and was resumed with that single failure recorded; the five other comparison models were refitted once with their original settings, and no other fit failed. The resume logic in `_R3_prelude.R`, `81R_tbd_refit_lik.R` and `90_R3_collect.py` accepts only that one recorded failure.

## Differences from the code as run
Comments were removed where they were in Korean or referred to internal records. In `_R3_prelude.R`, a check of the hash of an internal decision record was removed, the value required in `R3_FIT_APPROVED` was renamed, a guard that blocked test runs inside the working folder now uses `R3_PROTECT_DIR`, and the expected hash of the renamed check file `inla_guard_v1.R` was updated (d0e58e43fcafc556). Input paths for the covariate table can be set with `R3_INPUT`. The internal runner was replaced by `run_chain.sh`, which runs the same steps in the same order without internal approval files. Model formulas, likelihoods, priors, variable lists and decision rules are unchanged.

## Korean identifiers
Some file names, folder names, column names, region names and console messages are in Korean because they match the source tables or the reported run (for example the folders `01_스크립트`, `02_패널` and `04_분석`). They are identifiers and messages only; the full list of Korean strings by file and line is kept with the release record.

## Licence
MIT. See LICENSE.

## Citation
See CITATION.cff.
