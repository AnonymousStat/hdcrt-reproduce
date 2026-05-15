# Code Folder

This folder contains the R and C source files used to reproduce the simulation studies and real data analysis in the paper.

## Main files

### Simulation files

- `Simulation_global_right_censoring.r`  
  Runs the simulation study for the global test under right censoring.

- `Simulation_global_dependent_censoring.r`  
  Runs the simulation study for the global test under covariate-dependent right censoring.

- `Simulation_global_double_censoring.r`  
  Runs the simulation study for the global test under double censoring.

- `Simulation_global_uncensored.r`  
  Runs the simulation study for the global test with uncensored data.

- `Simulation_partial_right_censoring.r`  
  Runs the simulation study for the partial test under right censoring with high-dimensional control factors.

### Summary files

- `Summary_global_right_censoring.r`  
  Summarizes the simulation results for the global test under right censoring.

- `Summary_global_dependent_censoring.r`  
  Summarizes the simulation results for the global test under covariate-dependent right censoring.

- `Summary_global_double_censoring.r`  
  Summarizes the simulation results for the global test under double censoring.

- `Summary_global_uncensored.r`  
  Summarizes the simulation results for the global test with uncensored data.

- `Summary_partial_right_censoring.r`  
  Summarizes the simulation results for the partial test under right censoring.

### Real data analysis

- `RealData_SKCM.r`  
  Preprocesses the TCGA SKCM data and reproduces the real data analysis, including global tests, sample-splitting summaries, and pathway-level analysis.

## Usage

To reproduce a simulation study, run the corresponding `Simulation_*.r` file first. For example:

```r
source("Simulation_global_right_censoring.r")
```

Then run the corresponding `Summary_*.r` file to summarize the saved results:

```r
source("Summary_global_right_censoring.r")
```

To reproduce the real data analysis, run:

```r
source("RealData_SKCM.r")
```

## Output

The simulation scripts save p-value matrices for each setting. The summary scripts read these saved results and generate empirical Type-I error rates, empirical powers, tables, and figures.

The real data script saves processed data objects and generates the results and figures used in the real data analysis.

## Notes

The proposed testing procedures are implemented in the `hdcrt` package. The auxiliary functions and benchmark methods used for reproducibility are provided in the `hdcrtRepro` package.





