############################################################
# Simulation for the global test under double censoring
#
# This script reproduces the simulation study for the proposed
# global test under the censored nonparametric transformation
# model with double-censored data, corresponding to Example 4.2
# in the main text and Example S.V in Supplementary Material D.2.
#
# The simulated data are generated from
#
#   T(V_i) = max{min(X_i^T beta + epsilon_i, C_{ri}), C_{li}},
#   delta_{ri} = I(X_i^T beta + epsilon_i <= C_{ri}),
#   delta_{li} = I(X_i^T beta + epsilon_i >= C_{li}),
#
# where V_i is the observed response, delta_{ri} and delta_{li}
# are the right- and left-censoring indicators, X_i is the
# high-dimensional covariate vector, beta is the regression
# coefficient, and epsilon_i is the random error.
#
# The left-censoring time C_{li} and right-censoring time C_{ri}
# are generated from chi-square random variables plus constants
# c_l0 and c_r0, respectively. The constants are chosen to achieve
# the desired censoring rates. The censoring times are independent
# of X_i.
#
# The goal is to test
#
#   H0: beta = 0  versus  H1: beta != 0.
#
# For each simulation setting, this script:
#
#   1. Generates the covariate matrix X, the regression coefficient
#      beta, the random error epsilon, and the censoring times
#      C_l and C_r;
#   2. Constructs the observed response V and the censoring
#      indicators delta_l and delta_r;
#   3. Applies the proposed global test for double-censored data;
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
#     structures, error distributions, transformation functions,
#     coefficient sparsity settings, and censoring rates.
#
# The empirical size and power are computed as:
#
#   empirical size  = mean(reject under H0),
#   empirical power = mean(reject under H1).
#
# This file focuses on the double-censored global test in the absence
# of high-dimensional control factors.
############################################################

library(mnormt)
library(Matrix)
# Load the package implementing the proposed method.
library(hdcrt)
# Load the reproducibility support package, including utility functions
# and benchmark methods used in the simulation and real data analyses.
library(hdcrtRepro)

# Simulation settings for the double-censored global test.
# Each job corresponds to one combination of the following settings.
setting <- list(
    SNR     = seq(0,2,0.2),
    n       = c(90, 120, 150),
    cenRate = c(0.2, 0.4),
    tran   = c("lm", "log", "boxcox"),
    sparse  = c("sparse", "dense"),
    xdis    = c("AR", "MA"),
    error   = c("norm", "t3", "lnorm", "mixnorm"),
    method  = c("CR")
)

main_double_censoring <- function(
    number, setting, save = FALSE, result_dir = "results") {
    number = as.numeric(number)

    # Assign the job index to a specific simulation setting.
    n_args = sapply(setting[-length(setting)], length)
    jobs   = assig(n_args)
    setting_p <- set_p(setting$n)

    id       = jobs[, number]
    SNR      = setting$SNR[id[1]]
    n        = setting$n[id[2]]
    p        = setting_p[id[2]]
    cenRate  = setting$cenRate[id[3]]
    tran     = setting$tran[id[4]]
    sparse   = setting$sparse[id[5]]
    xdis     = setting$xdis[id[6]]
    error    = setting$error[id[7]]
    censor   = "random"

    message(
        "Current setting: ",
        "job=", number,
        ", SNR=", SNR,
        ", n=", n,
        ", p=", p,
        ", cenRate=", cenRate,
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

    # Choose the censoring constant to achieve the target censoring rate.
    c_cersor <- control_c_double_censoring(
        n = 50000, beta = beta, error = error, mu.x = mu.x,
        Sigma.x = Sigma.x, design_distribution = "norm",
        normalize_error = TRUE, cenRate = cenRate, Gamma.x = Gamma.x)

    # Store p-values from Monte Carlo replications.
    pval = matrix(NA, 1000, 1)
    colnames(pval) = setting$method

    tic = proc.time()
    for (loops in 1:1000) {
        set.seed(loops+number*1000)
        
        # Generate double-censored data.
        dat <- generator_double_censoring(
            n = n, beta = beta, censor = censor, tran = tran, error = error,
            mu.x = mu.x, Sigma.x = Sigma.x, design_distribution = "norm",
            normalize_error = TRUE, c_cersor = c_cersor,
            cenRate = cenRate, Gamma.x = Gamma.x, lambda_boxcox = 0.5)

        # Apply the proposed double-censored global test.
        pval[loops,] = hdcrt::hdcrt_dc(
            dat$x, dat$y, dat$status_left, dat$status_right
        )$pvals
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
        filename <- paste(SNR, n, cenRate, tran, sparse, xdis, error, ".rds", sep = "-")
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
    result_dir <- "Results_simulation_global_double_censoring"

    if (!dir.exists(result_dir)) {
        dir.create(result_dir)
    }

    for (i in 1:number) {
        main_double_censoring(i, setting, TRUE, result_dir)
        message("Job ", i, " / ", number, " finished.")
    }
}

# Run all simulations when this script is executed directly.
run_simulations()










