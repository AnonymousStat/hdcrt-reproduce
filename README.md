# Reproducibility Materials

This repository contains the reproducibility materials for the paper

**Hypothesis testing in high-dimensional censored-transformation models**

The materials include R scripts for simulation studies, real data analysis, summary tables, and figures. The proposed testing procedures are implemented in the R package `hdcrt`.

## Software requirements

This reproducibility package uses R.

The code requires:

- R version 4.3.1 or later;
- the R packages used in the scripts, including `hdcrt`, `hdcrtRepro`, `RidgeVar`, `Matrix`, `mnormt`, `ggplot2`, `latex2exp`, `xtable`, `msigdbr` and `hdtest`.

The script `setup_packages.R` checks whether the required R packages are installed and installs any missing packages automatically. It installs CRAN dependencies such as `Matrix`, `mnormt`, `ggplot2`, `latex2exp`, `xtable` and `msigdbr`, as well as the GitHub packages , `RidgeVar`, `hdtest`, `hdcrt` and `hdcrtRepro`. Before running the simulation or real data analysis scripts, users can run:

```r
source("setup_packages.R")
```


## File structure

The reproducibility materials are organized as follows.

### `README.md`

This file gives a short description of the reproducibility package, the software environment, and the organization of the submitted materials.

### `manuscript/`

This directory contains manuscript-related files, such as LaTeX source files and files directly related to the generation of the manuscript.

### `data/`

This directory contains the data used for the real data analysis.

See `data/README.md` for more details.

### `code/`

This directory contains the source code used to reproduce the simulation studies and real data analysis.

It includes:

- utility functions;
- simulation scripts for global and partial tests;
- summary scripts for simulation results;
- real data analysis scripts;
- C source code for benchmark methods.

See `code/README.md` for more details.

### `output/`

This directory contains intermediate and summarized outputs derived from computations, including covariance matrices, summarized simulation results, and real data analysis outputs.

See `output/README.md` for more details.

## Reproducing the simulation studies

To reproduce a simulation study, run the corresponding script in the `code/` directory. For example, to reproduce the global test simulation under right censoring:

```r
source("code/Simulation_global_right_censoring.r")
```

After the simulation results are generated, run the corresponding summary script:

```r
source("code/Summary_global_right_censoring.r")
```

The summary scripts compute empirical Type-I error rates and empirical powers, and generate tables or figures used in the paper.

## Reproducing the real data analysis

To reproduce the real data analysis, run:

```r
source("code/RealData_SKCM.r")
```

This script preprocesses the TCGA SKCM data, applies the proposed global and partial tests, summarizes repeated sample-splitting results, and performs pathway-level analysis.

## Output files

Simulation scripts save p-value matrices and intermediate objects to the output folders. Summary scripts read these saved files and generate empirical rejection rates, tables, and figures.

The `output/` directory also contains precomputed objects, such as covariance matrices and summarized simulation results, to avoid unnecessary recomputation.

## References

Cui, H., Guo, W. and Zhong, W. (2018). Test for high-dimensional regression coefficients using refitted cross-validation variance estimation. The Annals of Statistics, 46, 958-988.

Chen, J., Li, Q. & Chen, H. Y. (2023), ‘Testing generalized linear models with high dimensional nuisance parameters’, Biometrika 110(1), 83–99.

Feng, L., Zou, C., Wang, Z., and Chen, B. (2013). Rank-based score tests for high dimensional regression coefficients. Electronic Journal of Statistics, 7:2131–2149.

Guo, B.and Chen, S. X. (2016). Tests for high dimensional generalized linear models. Journal of the Royal Statistical Society, Series B, 78, 1079-1102.

Liu, C., Zhao, X. & Huang, J. (2023). New tests for high-dimensional linear regression based on random projection. Statistical. Sinica, 33, 475-498.

Liu X (2026). _hdtest: High-dimensional testing_. R package version 1.0.1, <https://github.com/xliusufe/hdtest>.

Yang, W., Guo, X. & Zhu, L. (2024), ‘Score function-based tests for ultrahigh-dimensional linear models’, Electronic Journal of Statistics 18(2), 4407–4458.

Zhong, P. and Chen, S. (2011). Tests for high-dimensional regression coefficients with factorial designs. Journal of the American Statistical Association, 106(493), 260-274.

Zhang, X., Tan, X., Li, R., and Liu, X.
Hypothesis testing in high-dimensional censored-transformation models. Manuscript.
















