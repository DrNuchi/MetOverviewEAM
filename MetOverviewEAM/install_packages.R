## ============================================================
##  install_packages.R — one-off installation of dependencies
## ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("remotes",     quietly = TRUE)) install.packages("remotes")

cran <- c("tidyverse", "Seurat", "dplyr", "tibble", "tidyr", "ggplot2", "ggrepel",
          "patchwork", "pheatmap", "viridis", "RColorBrewer", "scales",
          "Matrix", "msigdbr", "Polychrome", "reticulate")
bioc <- c("DESeq2", "clusterProfiler", "org.Mm.eg.db", "enrichplot",
          "fgsea", "ComplexHeatmap")

install.packages(setdiff(cran, rownames(installed.packages())))
BiocManager::install(setdiff(bioc, rownames(installed.packages())), update = FALSE)

## CellChat (v2) from GitHub
if (!requireNamespace("CellChat", quietly = TRUE))
  remotes::install_github("jinworks/CellChat")

## CellChat's circle/network plots were run with igraph 1.6.0;
## newer igraph versions can break netVisual_diffInteraction().
remotes::install_version("igraph", version = "1.6.0",
                         repos = "https://cloud.r-project.org")
