# Package Installation in R


# Install helper managers
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

# Define the package list (duplicates and base packages removed)
packages <- c(
  "ggplot2", "readxl", "dplyr", "DT", "shinyWidgets", "ggbeeswarm", "cowplot", "purrr",
  "pheatmap", "reshape2", "ggpubr", "matrixStats", "RColorBrewer", "caret", "ggraph",
  "igraph", "corrr", "tidyr", "stringr", "tidyverse", "ggsci", "patchwork", "scales",
  "rstatix", "writexl", "viridis", "vip", "extrafont", "circlize", "gridExtra",
  "Hmisc", "DMwR2", "shinycssloaders", "remotes","shinythemes", "bslib"
)
# Bioconductor packages
Bioconductor_pkgs <- c("ropls", "GeneNet", "ComplexHeatmap")

# CRAN-only packages
cran_pkgs <- setdiff(packages, Bioconductor_pkgs)

# Install CRAN packages
cran_missing <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(cran_missing)) install.packages(cran_missing)

# Install Bioconductor packages
for (pkg in Bioconductor_pkgs) {
  if (!pkg %in% rownames(installed.packages())) BiocManager::install(pkg)
}

library(remotes)
remotes::install_version("shiny", version = "1.10.0", repos = "http://cran.us.r-project.org")

# Option:Install DMwR2 from github:
remotes::install_github("pmartinezarbizu/DMwR2")

# Optional: Load all packages after install
all_packages <- c("shiny","ggplot2", "readxl", "dplyr", "DT", "shinyWidgets", "ggbeeswarm", 
                  "cowplot", "purrr",  "pheatmap", "reshape2", "ggpubr", "matrixStats", 
                  "RColorBrewer", "caret", "ggraph",  "igraph", "corrr", "tidyr", "stringr", 
                  "tidyverse", "ggsci", "patchwork", "scales",  "rstatix", "writexl", 
                  "viridis", "vip", "extrafont", "circlize", "gridExtra",  "Hmisc", "DMwR2", 
                  "shinycssloaders", "remotes", "ropls", "GeneNet", "ComplexHeatmap","shinythemes", "bslib")
cran_missing_final <- setdiff(all_packages, rownames(installed.packages()))
print(cran_missing_final)



