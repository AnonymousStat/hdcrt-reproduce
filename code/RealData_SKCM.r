# ==============================================================================
# 1. Clean and preprocess the TCGA melanoma data
# ==============================================================================
#
# This script loads the original TCGA melanoma data, extracts the survival
# outcome, clinical covariates, and gene expression matrix, and standardizes
# the covariates for the real data analysis.

load("../data/melanoma.rda")
library(Matrix)
library(hdcrt)
library(hdcrtRepro)

# Survival outcome and censoring indicator.
y      <- Dat$y
status <- Dat$status

# Clinical covariates.
E <- Dat$new_clinical_2_Imputation
E$ajcc_staging_edition <- NULL
Es <- scale(E)

# Gene expression covariates.
X  <- Dat$expression
Xs <- scale(X)

# Save the processed data for real data analysis.
save(y, status, Es, Xs, file = "../data/RealData_SKCM.rda")

# ==============================================================================
# 2. Global test for the TCGA melanoma data
# ==============================================================================
#
# This section applies the proposed global test to the processed TCGA melanoma
# data. We test the overall effects of clinical variables, gene expression
# variables, and their combination on the censored survival outcome.

load("../data/RealData_SKCM.rda")
library(hdcrt)
library(ggplot2)

# Global test for clinical variables.
res_environment <- hdcrt::hdcrt(Es, y, status)

message(
    "For clinical variables, test statistic is ",
    res_environment$ts,
    ", p-value is ",
    res_environment$pvals
)

# Global test for gene expression variables.
res_gene <- hdcrt::hdcrt(Xs, y, status)

message(
    "For gene expression variables, test statistic is ",
    res_gene$ts,
    ", p-value is ",
    res_gene$pvals
)

# Global test for all variables.
res_all <- hdcrt::hdcrt(cbind(Es, Xs), y, status)

message(
    "For all variables, test statistic is ",
    res_all$ts,
    ", p-value is ",
    res_all$pvals
)

# ==============================================================================
# 3. Histogram of survival times
# ==============================================================================
#
# Plot the distribution of observed survival times in months.

hist_plot <- ggplot(data.frame(survival_time = y / 30), aes(x = survival_time)) +
    geom_histogram(binwidth = 10, fill = "lightgrey", color = "black") +
    theme_minimal() +
    theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.text.x = element_text(size = rel(1), angle = 45, hjust = 1),
        axis.text.y = element_text(size = rel(1)),
        axis.title.x = element_text(size = rel(1.5)),
        axis.title.y = element_text(size = rel(1.5)),
        axis.ticks.x = element_line(),
        axis.ticks.y = element_line(),
        axis.line = element_line(colour = "black")
    ) +
    labs(
        x = "Survival Time (m)",
        y = "Frequency"
    )

ggsave(
    filename = "Figure4a_histogram_survival_time.pdf",
    plot = hist_plot,
    width = 5,
    height = 6
)


# ==============================================================================
# 4. Summary of sample-splitting results
# ==============================================================================
#
# This section summarizes the variable selection stability and the
# out-of-sample partial test results based on repeated random splits
# of the TCGA melanoma data.
#
# In each repetition, 75% of the observations are used as the training
# set to estimate the coefficients, and the remaining 25% are used as
# the test set to evaluate the remaining signal through the proposed
# partial test.

library(hdcrt)
library(Matrix)

load("../data/RealData_SKCM.rda")

N <- 100
d <- ncol(Es) + ncol(Xs)
n <- length(y)

coefMat <- matrix(NA, d, N)
rownames(coefMat) <- c(colnames(Es), colnames(Xs))

pval_cv_sigmoid <- rep(NA, N)
pval_cv_normal  <- rep(NA, N)

for (i in 1:N) {
    set.seed(i)

    # Randomly split the data into training and test sets.
    train_sample <- sample(1:n, 0.75 * n)
    test_sample  <- setdiff(1:n, train_sample)

    Y_train      <- y[train_sample]
    X_train      <- cbind(Es, Xs)[train_sample, ]
    status_train <- status[train_sample]

    Y_test      <- y[test_sample]
    X_test      <- cbind(Es, Xs)[test_sample, ]
    status_test <- status[test_sample]

    # Estimate coefficients on the training set.
    res <- sprest_realdata(Y_train, X_train, status_train)

    betahat <- res$betahat
    fit     <- res$fit

    coefMat[, i] <- betahat

    # Construct the fitted linear predictor on the test set.
    zhat <- X_test %*% as.vector(betahat)

    # Keep variables that are not selected in the training set.
    X_test0 <- X_test[, which(fit$opttheta == 0), drop = FALSE]

    # Apply the proposed partial test on the test set.
    pval_cv_normal[i] <- hdcrt::hdcrpt(
        X_test0, Y_test, status_test, zhat,
        smooth = "gaussian",
        covariate_dependence = TRUE
    )$pvals

    pval_cv_sigmoid[i] <- hdcrt::hdcrpt(
        X_test0, Y_test, status_test, zhat,
        smooth = "sigmoid",
        covariate_dependence = TRUE
    )$pvals
}

# Calculate the selection frequency of each clinical or gene expression variable.
frequency <- rowMeans(coefMat != 0)
frequency <- sort(frequency, decreasing = TRUE)

save(
    frequency,
    pval_cv_sigmoid,
    pval_cv_normal,
    file = "../output/frequency_pval_ss.rda"
)

# Print the top 10 most frequently selected variables.
cat("Top 10 selected variables by frequency:\n")
print(frequency[1:10])

# Summarize the rejection rates of the out-of-sample partial tests.
cat("Rejection rates for the sigmoid kernel:\n")
print(sapply(c(0.05, 0.1), function(level) mean(pval_cv_sigmoid < level)))

cat("Rejection rates for the Gaussian kernel:\n")
print(sapply(c(0.05, 0.1), function(level) mean(pval_cv_normal < level)))



# ==============================================================================
# 5. Summary of frequency-based partial test results
# ==============================================================================
#
# This section evaluates whether variables not selected by the frequency-based
# screening rule still contain remaining signals. For each frequency threshold,
# variables with selection frequency above the threshold are treated as selected
# variables, and the proposed partial test is applied to the remaining variables.

library(hdcrt)
library(Matrix)
library(ggplot2)

load("../output/frequency_pval_ss.rda")
load("../data/RealData_SKCM.rda")
library(hdcrtRepro)

N <- 100
X_all <- cbind(Es, Xs)

# Frequency thresholds used to define selected variables.
thresholds <- seq(N - 1, 10, -1) / N

pval_cv_freq_sigmoid <- rep(NA, length(thresholds))
pval_cv_freq_normal  <- rep(NA, length(thresholds))

for (i in seq_along(thresholds)) {
    thre <- thresholds[i]

    features <- names(frequency[frequency >= thre])
    p <- length(features)

    betahat <- sprest_realdata(y, X_all[, features], status, gamma = NULL, nmax = p+1)$betahat

    zhat <- X_all[, features] %*% as.vector(betahat)
    X_0 <- X_all[, setdiff(colnames(X_all), features), drop = FALSE]

    pval_cv_freq_normal[i] <- hdcrt::hdcrpt(
        X_0, y, status, zhat, "gaussian", covariate_dependence = TRUE
    )$pvals

    pval_cv_freq_sigmoid[i] <- hdcrt::hdcrpt(
        X_0, y, status, zhat, "sigmoid", covariate_dependence = TRUE
    )$pvals
}

# Save the p-values from the frequency-based analysis.
save(
    thresholds,
    pval_cv_freq_normal,
    pval_cv_freq_sigmoid,
    file = "../output/pval_ss_frequency_thresholds.rda"
)

# Plot p-values against frequency thresholds.
plot_frequency_pval <- function(thresholds, pvals, output_file) {
    df <- data.frame(
        threshold = thresholds,
        pval = pvals
    )

    p <- ggplot(df, aes(x = threshold, y = pval)) +
        geom_point() +
        scale_x_continuous(
            breaks = seq(0, 1, by = 0.1),
            labels = paste0(seq(0, 100, by = 10), "%")
        ) +
        ylim(0, 1) +
        theme_minimal() +
        theme(
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.background = element_blank(),
            axis.text.x = element_text(size = rel(1), angle = 45, hjust = 1),
            axis.text.y = element_text(size = rel(1)),
            axis.title.x = element_text(size = rel(1.5)),
            axis.title.y = element_text(size = rel(1.5)),
            axis.ticks.x = element_line(),
            axis.ticks.y = element_line(),
            axis.line = element_line(colour = "black")
        ) +
        labs(
            y = "p-value",
            x = "frequency"
        )

    ggsave(output_file, p, width = 5, height = 6)

    return(p)
}

p_normal <- plot_frequency_pval(
    thresholds,
    pval_cv_freq_normal,
    "pval_ss_freq_normal.pdf"
)

p_sigmoid <- plot_frequency_pval(
    thresholds,
    pval_cv_freq_sigmoid,
    "Figure4b_pval_ss_freq_sigmoid.pdf"
)



# ==============================================================================
# 6. pathway analysis
# ==============================================================================
#
# This section constructs KEGG pathway gene sets using the MSigDB database and
# applies the proposed partial test to evaluate whether genes in each pathway
# contain additional signals after adjusting for clinical variables and genes
# outside the pathway.

# ------------------------------------------------------------------------------
# 5.1 Construct KEGG pathway gene sets
# ------------------------------------------------------------------------------

library(msigdbr)

load("../data/RealData_SKCM.rda")

genes <- colnames(Xs)

# Retrieve KEGG pathway gene sets for Homo sapiens from MSigDB.
mdb_KEGG <- msigdbr(
    species = "Homo sapiens",
    category = "C2",
    subcategory = "CP:KEGG"
)

# Keep only genes that appear in the SKCM expression matrix.
gene_set_list <- list()

for (gene_set_name in unique(mdb_KEGG$gs_name)) {
    pathway_genes <- mdb_KEGG[mdb_KEGG$gs_name == gene_set_name, ]$gene_symbol
    pathway_genes <- intersect(pathway_genes, genes)
    if (length(pathway_genes) == 0) next
    gene_set_list[[gene_set_name]] <- pathway_genes
}

save(gene_set_list, file = "../output/gene_set_list.rda")


# ------------------------------------------------------------------------------
# 5.2 Pathway-level partial test
# ------------------------------------------------------------------------------

library(Matrix)
library(hdcrtRepro)

load("../data/RealData_SKCM.rda")
load("../output/gene_set_list.rda")

pathway_names <- names(gene_set_list)
n_gene <- sapply(gene_set_list, length)

# Apply the proposed partial test to each pathway.
#
# For each pathway, genes in the pathway are treated as the variables of interest,
# while clinical variables and genes outside the pathway are treated as adjustment
# variables.
pathway_pvals_sigmoid <- sapply(seq_along(pathway_names), function(i_pathway) {
    pathway <- pathway_names[i_pathway]
    pathway_genes <- gene_set_list[[pathway]]
    
    print(i_pathway)

    hdcrpt_pathway(
        pathway_genes,
        y = y,
        x = cbind(Es, Xs),
        status = status
    )$pvals
})
names(pathway_pvals_sigmoid) <- pathway_names

pathway_pvals_sigmoid <- pathway_pvals_sigmoid[order(pathway_pvals_sigmoid)]

# Display the top pathway-level results.
cat("Top 20 pathway-level partial test results:\n")
print(head(pathway_pvals_sigmoid, 20))

save(pathway_pvals_sigmoid, file = "../output/pathway_pvals_sigmoid.rda")





