# Data Folder

This folder contains the data used for the real data analysis in the reproduce package.

The real data analysis is based on the skin cutaneous melanoma (SKCM) dataset from The Cancer Genome Atlas (TCGA). The outcome of interest is patients' overall survival time, which is subject to right censoring. The covariates include clinical variables and high-dimensional gene expression measurements. According to the manuscript, after excluding samples with missing survival times and genes with minimal expression variations, the dataset contains 17,944 gene expression measurements across 253 patients. For the analysis in the paper, the top 2,500 genes are selected and standardized. The survival response is right-censored and heavy-tailed, which motivates the use of the proposed rank-based censored testing procedures. :contentReference[oaicite:0]{index=0}

## Files

### `melanoma.rda`

This is the original processed TCGA SKCM data file used as the starting point for the real data analysis.

After loading this file, the object `Dat` will be available in the R environment. The main components used in the analysis are:

- `Dat$y`  
  Observed overall survival times.

- `Dat$status`  
  Censoring indicators for the survival outcome. A value of 1 indicates that the event was observed, and a value of 0 indicates right censoring.

- `Dat$new_clinical_2_Imputation`  
  Clinical variables after preprocessing and imputation. In the analysis script, `ajcc_staging_edition` is removed before standardization.

- `Dat$expression`  
  Gene expression matrix used in the SKCM analysis. Rows correspond to patients, and columns correspond to genes.

The file is used by the preprocessing part of `code/RealData_SKCM.r`, which extracts the survival outcome, clinical variables, and gene expression matrix, standardizes the covariates, and saves the processed data as `RealData_SKCM.rda`.

### `RealData_SKCM.rda`

This is the processed data file used directly in the empirical analysis.

After loading this file, the following objects will be available in the R environment:

- `y`  
  A numeric vector of observed overall survival times.

- `status`  
  A numeric vector of censoring indicators. A value of 1 indicates that the event was observed, and a value of 0 indicates right censoring.

- `Es`  
  A standardized matrix of clinical variables. Each row corresponds to one patient, and each column corresponds to one clinical covariate.

- `Xs`  
  A standardized matrix of gene expression variables. Each row corresponds to one patient, and each column corresponds to one gene.

The rows of `y`, `status`, `Es`, and `Xs` are aligned. That is, the same row index corresponds to the same patient across all objects.

## Clinical variables

The empirical analysis includes 15 clinical variables, including gender, age at diagnosis, tumor status, Breslow thickness at diagnosis, Clark level at diagnosis, primary melanoma tumor ulceration, AJCC tumor pathological stage, AJCC nodes pathological stage, new tumor event indicators, lymphocyte infiltration percentage, monocyte infiltration percentage, necrosis percentage, stromal cell percentage, tumor cell percentage, and tumor nuclei percentage. :contentReference[oaicite:1]{index=1}

## Data format

The data are stored in R `.rda` format and can be loaded using `load()`.

To load the original data:

```r
load("melanoma.rda")
```

To load the processed data:

```r
load("RealData_SKCM.rda")
```

After loading `RealData_SKCM.rda`, users can check the data dimensions by:

```r
length(y)
length(status)
dim(Es)
dim(Xs)
```

The variable names can be checked by:

```r
colnames(Es)
colnames(Xs)
```

## Usage

The processed data can be used directly with the testing functions in the `hdcrt` package. For example, the proposed global test can be applied to clinical variables by:

```r
hdcrt::hdcrt(Es, y, status)
```

It can be applied to gene expression variables by:

```r
hdcrt::hdcrt(Xs, y, status)
```

It can also be applied to clinical and gene expression variables jointly by:

```r
hdcrt::hdcrt(cbind(Es, Xs), y, status)
```

## Use in the reproduce package

The processed data are used by the real data analysis script in the code folder. The script applies the proposed global and partial testing procedures to evaluate the effects of clinical variables, gene expression variables, and pathway-level gene sets on the censored survival outcome.

In particular, the data are used for:

- global testing of clinical variables;
- global testing of gene expression variables;
- global testing of clinical and gene expression variables jointly;
- repeated sample-splitting analysis;
- frequency-threshold-based partial testing;
- pathway-level partial testing.

## Notes

The matrices `Es` and `Xs` have already been standardized in the preprocessing step. Users can directly use these objects in the provided analysis scripts without additional scaling.

The file `melanoma.rda` is the starting data file, while `RealData_SKCM.rda` is the processed data file used by the real data analysis scripts.
