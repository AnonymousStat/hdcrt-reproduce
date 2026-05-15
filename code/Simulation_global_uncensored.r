############################################################
# Simulation for the global test with uncensored data
#
# This script reproduces the simulation study for the proposed
# global test under the nonparametric transformation model with
# uncensored data, corresponding to Example S.VI in Supplementary
# Material D.3.
#
# The simulated data are generated from
#
#   T(Y_i) = X_i^T beta + epsilon_i,
#
# where Y_i is the observed response, X_i is the high-dimensional
# covariate vector, beta is the regression coefficient, and
# epsilon_i is the random error.
#
# The goal is to test
#
#   H0: beta = 0  versus  H1: beta != 0.
#
# For each simulation setting, this script:
#
#   1. Generates the covariate matrix X, the regression coefficient
#      beta, and the random error epsilon;
#   2. Constructs the observed response Y;
#   3. Applies the proposed global test for uncensored data;
#   4. Records whether the null hypothesis is rejected;
#   5. Repeats the above procedure over 1000 replications;
#   6. Summarizes the empirical Type-I error rate and empirical power.
#
# Under the null hypothesis, beta is set to zero, and the empirical
# rejection rate estimates the empirical size. Under the alternative
# hypothesis, beta is generated according to the specified signal
# strength, and the empirical rejection rate estimates the empirical
# power.
#
# Main outputs:
#
#   - Empirical Type-I error rates under H0;
#   - Empirical powers under H1;
#   - Results under different sample sizes, dimensions, covariance
#     structures, error distributions, transformation functions, and
#     coefficient sparsity settings.
#
# The empirical size and power are computed as:
#
#   empirical size  = mean(reject under H0),
#   empirical power = mean(reject under H1).
#
# This file focuses on the uncensored global test in the absence of
# high-dimensional control factors.
############################################################

library(mnormt)
library(Matrix)
# install.packages("glmnet")
library(RidgeVar)
library(hdtest)
# Load the package implementing the proposed method.
library(hdcrt)
# Load the reproducibility support package, including utility functions
# and benchmark methods used in the simulation and real data analyses.
library(hdcrtRepro)

# Apply all competing methods for uncensored data.
#
# This function takes one simulated dataset as input and returns
# the p-values of the proposed test and competing global tests.
uncensored_methods <- function(dat) {
    x      <- dat$x
    y      <- dat$y
    status <- dat$status

    # Proposed CR test
    cr_pval <- hdcrt::hdcrt(
        x, y, status,
        covariate_dependence = FALSE
    )$pvals

    # FZW test: Feng et al. (2013)
    fzw_pval <- fzwtest(x, y)$pvals

    # ZC test: Zhong and Chen (2011)
    zc_pval <- zctest(x, y)$pvals

    # CGZ test: Cui et al. (2018)
    cgz_pval <- cgztest(x, y)$pvals

    # RP test: Liu et al. (2023)
    rp_pval <- hdtest::pvalrp(
        list(Y = y, X = x),
        rho = 0.4
    )$pvals

    # GC test: Guo and Chen (2016)
    gc_pval <- hdtest::pvalgc(
        list(
            Y = y - mean(y),
            X = t(t(x) - colMeans(x)),
            Z = NULL
        ),
        family = "gaussian"
    )$pvals

    pvals <- c(
        CR  = cr_pval,
        FZW = fzw_pval,
        ZC  = zc_pval,
        CGZ = cgz_pval,
        LZH = rp_pval,
        GC  = gc_pval
    )

    return(pvals)
}

# Simulation settings for the uncensored global test.
# Each job corresponds to one combination of the following settings.
setting <- list(
    SNR    = seq(0,2,0.2),
    n      = c(60, 80, 100),
    tran   = c("lm", "log", "boxcox"),
    sparse = c("sparse", "dense"),
    xdis   = c("AR", "MA"),
    error  = c("norm", "t3", "lnorm", "mixnorm"),
    method = c("CR", "FZW", "ZC", "CGZ", "LZH", "GC")
)

main_uncensored <- function(
    number, setting, save = FALSE, result_dir = "results_global_uncensored") {
    number = as.numeric(number)

    # Assign the job index to a specific simulation setting.
    n_args = sapply(setting[-length(setting)], length)
    jobs   = assig(n_args)
    setting_p <- set_p(setting$n*1.5)

    id       = jobs[, number]
    SNR      = setting$SNR[id[1]]
    n        = setting$n[id[2]]
    p        = setting_p[id[2]]
    tran     = setting$tran[id[3]]
    sparse   = setting$sparse[id[4]]
    xdis     = setting$xdis[id[5]]
    error    = setting$error[id[6]]
    censor   = "non"

    message(
        "Current setting: ",
        "job=", number,
        ", SNR=", SNR,
        ", n=", n,
        ", p=", p,
        ", tran=", tran,
        ", sparse=", sparse,
        ", xdis=", xdis,
        ", error=", error
    )

    mu.x = rep(0, p)
    set.seed(013041)
    # Load the covariance matrix from the `output` folder if available;
    # otherwise, generate it according to the specified structure.
    if (xdis == "MA") {
        sigma_file = paste0("../output/MA_Sigma_", p, ".rda")
        if (file.exists(sigma_file)) {
            load(sigma_file)
        } else {
            rho     <- runif(10)
            Sigma.x <- build_ma_sigma(rho, p)
            Gamma.x <- t(chol(Sigma.x))
        }
    } else if (xdis == "AR") {
        sigma_file = paste0("../output/AR_Sigma_", p, ".rda")
        if (file.exists(sigma_file)) {
            load(sigma_file)
        } else {
            rho     <- 0.5
            Sigma.x <- build_ar_sigma(rho, p)
            Gamma.x <- t(chol(Sigma.x))
        }
    }


    # Generate beta under sparse or dense alternatives.
    beta_seed <- id[6]
    if (sparse == "sparse") {
        s <- 5
        beta <- generate_beta(
            p = p, s = 5, snr = SNR, Sigma = Sigma.x, loc = "fix",
            value = "one", normalize_by_snr = TRUE, seed = beta_seed
        )
    } else {
        s <- as.integer(p / 2)
        beta <- generate_beta(
            p = p, s = s, snr = SNR, Sigma = Sigma.x, loc = "fix",
            value = "one", normalize_by_snr = TRUE, seed = beta_seed
        )
    }
    c_cersor = 0.0


    pval = matrix(NA, 1000, length(setting$method))
    colnames(pval) = setting$method

    tic = proc.time()
    for (loops in 1:1000) {
        set.seed(loops+number*1000)
        
        # Generate uncensored data.
        dat <- generator(
            n = n, beta = beta, censor = censor, tran = tran, error = error,
            mu.x = mu.x, Sigma.x = Sigma.x, design_distribution = "norm",
            normalize_error = TRUE, c_cersor = c_cersor,
            cenRate = 0.0, Gamma.x = Gamma.x, lambda_boxcox = 0.5)

        pval[loops,] = uncensored_methods(dat)
        if (loops %% 50 == 0) cat(paste0(loops,", "))
    }
    toc = proc.time()
    cputime = toc[3] - tic[3]

    message("Simulation ", number, " finished; elapsed time is ", cputime)

    # Print empirical rejection rates at the default 0.05 level.
    cat("Empirical size/power at alpha = 0.05:\n")
    print(colMeans(pval < 0.05, na.rm = TRUE))

    # Save or return the p-value matrix.
    if (save) {
        filename <- paste(SNR, n, tran, sparse, xdis, error, ".rds", sep = "-")
        filename <- paste0(result_dir, "/", filename)
        saveRDS(pval, file = filename)
    } else {
        return(pval)
    }
}

# Run simulation jobs and save the results.
#
# This wrapper function creates the result folder if it does not exist,
# runs the specified number of simulation settings, and saves the p-value
# matrix from each setting to the result folder.
run_simulations <- function(number = count_settings(setting)) {
    result_dir <- "Results_simulation_global_uncensored"

    if (!dir.exists(result_dir)) {
        dir.create(result_dir)
    }

    for (i in 1:number) {
        main_uncensored(i, setting, TRUE, result_dir)
        message("Job ", i, " / ", number, " finished.")
    }
}

# Run all simulations when this script is executed directly.
run_simulations()

