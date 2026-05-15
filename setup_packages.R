# Check and install required packages for the reproducibility scripts.

cran_packages <- c(
    "RidgeVar",
    "Matrix",
    "mnormt",
    "ggplot2",
    "latex2exp",
    "xtable",
    "msigdbr"
)

github_packages <- list(
    hdcrt      = "AnonymousStat/hdcrt",
    hdcrtRepro = "AnonymousStat/hdcrtRepro",
    RidgeVar = "xliusufe/RidgeVar",
    hdtest = "xliusufe/hdtest"
)

# Install devtools if needed.
if (!requireNamespace("devtools", quietly = TRUE)) {
    install.packages("devtools")
}

# Install CRAN packages if needed.
for (pkg in cran_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        message("Installing CRAN package: ", pkg)
        install.packages(pkg)
    } else {
        message("Package already installed: ", pkg)
    }
}

# Install GitHub packages if needed.
for (pkg in names(github_packages)) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        message("Installing GitHub package: ", pkg)
        devtools::install_github(github_packages[[pkg]])
    } else {
        message("Package already installed: ", pkg)
    }
}

message("Package checking and installation completed.")