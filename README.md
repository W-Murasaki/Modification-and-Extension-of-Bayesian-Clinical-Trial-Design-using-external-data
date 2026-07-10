# Repository for "Modification and Extension of Bayesian Clinical Trial Design using external data"

This repository contains R scripts for the paper: **"Modification and extension of the Bayesian clinical trial design using external data for single-arm and hybrid-controlled trials"**.

## Code Directory & Description

### 1. Single-Arm Sample Size Determination (SSD)
Scripts to compute Sample Size Determination (SSD) under robust MAP priors.
* **Simulation Study**:
  - [existing_method.R](single_arm/SSD/simulation_study/existing_method.R): Runs SSD simulation using the existing sampling and analytic priors method (Psioda & Ibrahim, 2019).
  - [modified_method.R](single_arm/SSD/simulation_study/modified_method.R): Runs SSD simulation using the proposed modified sampling and analytic priors method.
* **Application (Real Data)**:
  - [existing_method.r](single_arm/SSD/application/existing_method.r): Computes SSD for the application data using the existing sampling and analytic priors method.
  - [modified_method.r](single_arm/SSD/application/modified_method.r): Computes SSD for the application data using the proposed modified sampling and analytic priors method.

### 2. Single-Arm Inference & Estimation
Scripts evaluating estimation performance (bias, posterior mean, HPD intervals, and power) when varying $\theta$ under specific design parameters $(N_C, w)$.
* **Simulation Study**:
  - [inference.R](single_arm/inference/simulation_study/inference.R): Simulates and calculates bias, coverage probability, and power.
  - [plot_inference.r](single_arm/inference/simulation_study/plot_inference.r): Plots bias and power curves.
* **Application (Real Data)**:
  - [inference.R](single_arm/inference/application/inference.R): Computes estimation and inference metrics for the application data.
  - [plot_inference.r](single_arm/inference/application/plot_inference.r): Plots bias and power curves.

### 3. Two-Arm Design Extension
* [calc_sample_size.r](two_arms/calc_sample_size.r): Calculates the required sample size for a two-arm trial (treatment vs. control ratio of 2) borrowing historical control data.

## Requirements & Environment
Developed under R version 4.5.2.

session info
```
R version 4.5.2 (2025-10-31 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 11 x64 (build 26200)

Matrix products: default
  LAPACK version 3.12.1

Random number generation:
 RNG:     L'Ecuyer-CMRG
 Normal:  Inversion
 Sample:  Rejection

locale:
[1] LC_COLLATE=Japanese_Japan.utf8  LC_CTYPE=Japanese_Japan.utf8    LC_MONETARY=Japanese_Japan.utf8 LC_NUMERIC=C                    LC_TIME=Japanese_Japan.utf8

time zone: Asia/Tokyo
tzcode source: internal

attached base packages:
[1] grid      parallel  stats     graphics  grDevices utils     datasets  methods   base

other attached packages:
 [1] RBesT_1.8-2       matrixStats_1.3.0 doRNG_1.8.6.3     rngtools_1.5.2    doParallel_1.0.17 iterators_1.0.14  foreach_1.5.2     gridExtra_2.3     lubridate_1.9.3   forcats_1.0.0     stringr_1.5.1
[12] dplyr_1.1.4       purrr_1.0.2       readr_2.1.5       tidyr_1.3.1       tibble_3.2.1      ggplot2_3.5.1     tidyverse_2.0.0   glue_1.7.0        EnvStats_2.8.1

loaded via a namespace (and not attached):
 [1] utf8_1.2.4          generics_0.1.3      stringi_1.8.4       hms_1.1.3           digest_0.6.35       magrittr_2.0.3      timechange_0.3.0    mvtnorm_1.3-3       jsonlite_1.8.8      pkgbuild_1.4.5
[11] backports_1.5.0     Formula_1.2-5       fansi_1.0.6         QuickJSR_1.4.0      scales_1.3.0        codetools_0.2-20    abind_1.4-5         cli_3.6.2           crayon_1.5.2        rlang_1.1.3
[21] munsell_0.5.1       withr_3.0.0         StanHeaders_2.32.10 inline_0.3.20       rstan_2.32.6        tools_4.5.2         tzdb_0.4.0          rstantools_2.4.0    checkmate_2.3.2     colorspace_2.1-0
[31] assertthat_0.2.1    vctrs_0.6.5         R6_2.5.1            stats4_4.5.2        lifecycle_1.0.4     pkgconfig_2.0.3     RcppParallel_5.1.9  pillar_1.9.0        gtable_0.3.5        loo_2.8.0
[41] Rcpp_1.0.13         tidyselect_1.2.1    rstudioapi_0.16.0   compiler_4.5.2

```
