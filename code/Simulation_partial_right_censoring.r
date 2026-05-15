############################################################
# Simulation for the partial test under right censoring
#
# This script reproduces the simulation study for the proposed
# partial test under the censored nonparametric transformation
# model with right-censored data, corresponding to Example 4.3
# in the main text and Example S.VIII in Supplementary Material E.1.
#
# The simulated data are generated from
#
#   T(V_i) = min(U_i^T alpha + X_i^T beta + epsilon_i, C_i),
#   delta_i = I(U_i^T alpha + X_i^T beta + epsilon_i <= C_i),
#
# where V_i is the observed response, delta_i is the censoring
# indicator, X_i is the high-dimensional covariate vector of interest,
# beta is the corresponding regression coefficient, U_i is the
# high-dimensional control covariate vector, alpha is the nuisance
# coefficient, epsilon_i is the random error, and C_i is the censoring
# time.
#
# The censoring time C_i is generated as a chi-square random variable
# plus c_0, where c_0 is chosen to achieve the desired censoring rate.
# It is independent of the covariates.
#
# The goal is to test
#
#   H0: beta = 0  versus  H1: beta != 0,
#
# in the presence of high-dimensional control factors U_i.
#
# For each simulation setting, this script:
#
#   1. Generates the covariate matrices X and U, the regression
#      coefficients beta and alpha, the random error epsilon, and
#      the censoring time C;
#   2. Constructs the observed response V and the censoring
#      indicator delta;
#   3. Applies the proposed partial test for right-censored data;
#   4. Records whether the null hypothesis is rejected;
#   5. Repeats the above procedure over 1000 replications;
#   6. Summarizes the empirical Type-I error rate and empirical power.
#
# Under the null hypothesis, beta is set to zero, and the empirical
# rejection rate estimates the empirical size. Under the alternative
# hypothesis, beta is generated according to the specified signal
# strength, and the empirical rejection rate estimates the empirical
# power. The high-dimensional control effect alpha is included in
# both cases.
#
# Main outputs:
#
#   - Empirical Type-I error rates under H0;
#   - Empirical powers under H1;
#   - Results under different sample sizes, dimensions, covariance
#     structures, error distributions, transformation functions,
#     coefficient sparsity settings, control settings, and censoring
#     rates.
#
# The empirical size and power are computed as:
#
#   empirical size  = mean(reject under H0),
#   empirical power = mean(reject under H1).
#
# This file focuses on the right-censored partial test in the presence
# of high-dimensional control factors.
############################################################

library(mnormt)
library(Matrix)
library(hdtest)
# Load the package implementing the proposed method.
library(hdcrt)
# Load the reproducibility support package, including utility functions
# and benchmark methods used in the simulation and real data analyses.
library(hdcrtRepro)

# Simulation settings for the right-censored partial test.
# Each job corresponds to one combination of the following settings.
setting <- list(
    SNR    = seq(0, 2.0, 0.2),
    n      = c(90, 120, 150),
    censor = c("non", "random"),
    sparse = c("sparse", "dense"),
    xsigma = c("AR", "MA"),
    error  = c("norm", "t3", "lnorm", "mixnorm"),
    method = c("CRs", "CRg", "CLC", "YGZ")
)


partial_test_simulation <- function(dat, q)
{
    x      <- dat$x[, -c(1:q)]
    u      <- dat$x[, 1:q]
    y      <- dat$y
    status <- dat$status

    ygz <- ygztest(y, u, x)

    clc <- hdtest::pvalclc(list(X = x, Y = y, Z = u))

    alphahat <- sprest(y, u, status)
    zhat <- c(u%*%alphahat)

    cr_sigmoid <- hdcrt::hdcrpt(
        x, y, status, zhat, "sigmoid", covariate_dependence = FALSE
    )
    cr_gaussian <- hdcrt::hdcrpt(
        x, y, status, zhat, "gaussian", covariate_dependence = FALSE
    )

    pvals <- c(cr_sigmoid$pvals, cr_gaussian$pvals, clc$pvals, ygz$pvals)
    return(pvals)
}


main_partial <- function(
    number, setting, save = FALSE, result_dir = "results") {
    number = as.numeric(number)

    # Assign the job index to a specific simulation setting.
    n_args = sapply(setting[-length(setting)], length)
    jobs   = assig(n_args)
    setting_p <- set_p(setting$n)

    id       <- jobs[, number]
    SNR      <- setting$SNR[id[1]]
    n        <- setting$n[id[2]]
    p        <- setting_p[id[2]]
    s_q      <- c(5, 8, 13)[id[2]]
    censor   <- setting$censor[id[3]]
    tran     <- c("lm")
    sparse   <- setting$sparse[id[4]]
    zdis     <- c("norm")
    xsigma   <- setting$xsigma[id[5]]
    error    <- setting$error[id[6]]
    q        <- p
    d        <- p + q
    alpha    <- c(rep(1, s_q), rep(0, q - s_q))

    message(
        "Current setting: ",
        "job=", number,
        ", SNR=", SNR,
        ", n=", n,
        ", p=", p,
        ", censor=", censor,
        ", sparse=", sparse,
        ", xsigma=", xsigma,
        ", error=", error
    )

    mu.x = rep(0, p)
    set.seed(013041)
    # Load the covariance matrix from the `output` folder if available;
    # otherwise, generate it according to the specified structure.
    if (xsigma == "MA") {
        sigma_file = paste0("../output/partial_MA_Sigma_", d, ".rda")
        if (file.exists(sigma_file)) {
            load(sigma_file)
        } else {
            rho     <- runif(10)
            Sigma.x <- build_ma_sigma(rho, d)
            Gamma.x <- t(chol(Sigma.x))
        }
    } else if (xsigma == "AR") {
        sigma_file = paste0("../output/partial_AR_Sigma_", d, ".rda")
        if (file.exists(sigma_file)) {
            load(sigma_file)
        } else {
            rho     <- 0.5
            Sigma.x <- build_ar_sigma(rho, d)
            Gamma.x <- t(chol(Sigma.x))
        }
    }

    # Generate beta under sparse or dense alternatives.
    beta_seed <- id[6]
    if (sparse == "sparse") {
        s <- 5
        bloc <- c((q + 1):d)
        beta <- generate_beta(
            p = p, s = s, snr = SNR, Sigma = Sigma.x[bloc, bloc], loc = "fix",
            value = "one", normalize_by_snr = TRUE, seed = beta_seed
        )
        beta <- c(alpha, beta)
    } else {
        s <- as.integer(p / 2)
        bloc <- c((q + 1):d)
        beta <- generate_beta(
            p = p, s = s, snr = SNR, Sigma = Sigma.x[bloc, bloc], loc = "fix",
            value = "one", normalize_by_snr = TRUE, seed = beta_seed
        )
        beta <- c(alpha, beta)
    }

    # Choose the censoring constant to achieve the target censoring rate.
    if (censor == "non") {
        c_cersor <- 0
    } else {
        c_cersor <- control_c_right_cersor_partial(
            n = 50000, beta = beta, q = q, error = error, mu.x = mu.x,
            Sigma.x = Sigma.x, design_distribution = zdis,
            normalize_error = TRUE, cenRate = 0.2, Gamma.x = Gamma.x)
    }

    # Store p-values from Monte Carlo replications.
    pval = matrix(NA, 1000, length(setting$method))
    colnames(pval) = setting$method

    tic = proc.time()
    for (loops in 1:1000) {
        set.seed(loops + number * 1000 + 231015)
        
        # Generate right-censored data.
        dat <- generator(
            n = n, beta = beta, censor = censor, tran = tran, error = error,
            mu.x = mu.x, Sigma.x = Sigma.x, design_distribution = zdis,
            normalize_error = TRUE, c_cersor = c_cersor,
            cenRate = 0.2, Gamma.x = Gamma.x)

        # Apply the proposed right-censored partial test.
        pval[loops,] = partial_test_simulation(dat, q)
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
        filename <- paste(SNR, n, censor, sparse, xsigma, error, ".rds", sep = "-")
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
    result_dir <- "Results_simulation_partial_right_censoring"

    if (!dir.exists(result_dir)) {
        dir.create(result_dir)
    }

    for (i in 1:number) {
        main_partial(i, setting, TRUE, result_dir)
        message("Job ", i, " / ", number, " finished.")
    }
}

# Run all simulations when this script is executed directly.
run_simulations()










