# Alternative prior specifications and extension to hybrid-controlled trials in Bayesian designs using external data

This repository contains the R code for the paper:

> Murasaki W, Ohigashi T, Ishii R, Maruo K, Gosho M.
> **"Alternative prior specifications and extension to hybrid-controlled trials in Bayesian designs using external data."**
> (submitted; preprint available on arXiv [doi:10.48550/arXiv.2607.12521])

The code implements the simulation-based Bayesian sample size determination (SSD) framework of Psioda and Ibrahim (2019), the proposed alternative specifications of the null sampling prior and the robust mixture analysis prior, and the extension to hybrid-controlled trials.

In the file names below, `existing_method` refers to the specification of Psioda and Ibrahim (2019), and `modified_method` refers to the **proposed** specification in the paper.

## Code directory and description

### 1. Single-arm trials: sample size determination

Determine the required sample size $N_\mathrm{C}$ and the weight $w$ of the robust mixture prior that satisfy the Bayesian type I error rate ($\alpha \le 0.025$) and power ($1-\beta \ge 0.80$) constraints.

- **Simulation study** (Section 5.1, Table 1)
  - [existing_method.R](single_arm/SSD/simulation_study/existing_method.R): SSD using the sampling and analysis priors of Psioda and Ibrahim (2019).
  - [modified_method.R](single_arm/SSD/simulation_study/modified_method.R): SSD using the proposed sampling and analysis priors.
- **Case study: pediatric cutaneous lupus erythematosus** (Section 6)
  - [existing_method.r](single_arm/SSD/application/existing_method.r): SSD for the case study using the existing specification.
  - [modified_method.r](single_arm/SSD/application/modified_method.r): SSD for the case study using the proposed specification.

### 2. Single-arm trials: operating characteristics and estimation performance

Evaluate the rejection rate of the null hypothesis, posterior mean, bias, and 95% HPD credible interval over a range of true $\theta$ for the designs $(N_\mathrm{C}, w)$ determined above.

- **Simulation study** (Section 5.1, Figures 2–3, Supplemental Material)
  - [inference.R](single_arm/inference/simulation_study/inference.R): Computes rejection rates, posterior means, biases, and HPD intervals.
  - [plot_inference.r](single_arm/inference/simulation_study/plot_inference.r): Plots rejection rates, posterior means with 95% CIs, and biases.
- **Case study** (Section 6, Supplemental Material)
  - [inference.R](single_arm/inference/application/inference.R): Same evaluation for the case study.
  - [plot_inference.r](single_arm/inference/application/plot_inference.r): Plots the results for the case study.

### 3. Hybrid-controlled trials

- [calc_sample_size.r](two_arms/calc_sample_size.r) (Section 5.2, Table 2): Calculates the required sample sizes for a two-arm trial (allocation ratio control : treatment = 1 : 2) borrowing external control data. The weight $w$ is specified using the effective sample size (ELIR method, `RBesT`).

### 4. Figures and appendix

- [plot/plot_sampling_prior.r](plot/plot_sampling_prior.r) (Figure 1): Sampling priors of the existing and proposed specifications.
- [plot/plot_w.r](plot/plot_w.r) (Figure 4): Updated weight $w'$ against the prior weight $w$.
- [supplement_comparison_with_non_info/](supplement_comparison_with_non_info/) (Appendix C): Comparison of $w'$ and $\alpha$ between a non-informative and a unit-information second component.

## Requirements and environment

All analyses were performed using R version 4.5.2.
The main packages used are `RBesT`, `EnvStats`, `foreach`, `doParallel`, `doRNG`, `matrixStats`, `tidyverse`, `glue`, and, for plotting, `ggplot2`, `gridExtra`, `patchwork`, `ggtext`, and `showtext`.
Monte Carlo simulations use parallel computation with reproducible random number streams (`doRNG`, L'Ecuyer-CMRG).

Note: The plotting scripts use the CMU Serif font via `showtext`; change the font path in the scripts according to your environment.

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
