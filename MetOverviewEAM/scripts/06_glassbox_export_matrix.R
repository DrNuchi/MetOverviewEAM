## ============================================================
##  06_glassbox_export_matrix.R
##  Glass Box UMAP, step 1 of 3: export the HVG expression matrix
## ------------------------------------------------------------
##  Writes to results/glassbox/:
##    expr_hvg.npy     cells x genes, dense (log-normalised "data" layer)
##    hvg_names.rds    gene order of the matrix columns
##    cell_names.rds   cell order of the matrix rows (checked in step 3)
##
##  Next: python python/run_gbumap.py   (in the glassumap conda env)
##
##  Only the HVGs are densified: the full ~22,500-gene matrix needs
##  ~8 GB and crashes R. Python is run outside R because fitting the
##  PyTorch model through reticulate on ~47,000 cells repeatedly
##  terminated the R session on a 16 GB machine.
## ============================================================

source("config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(reticulate)
})

if (!exists("ifnb")) ifnb <- load_seurat()

## HVGs (default assay), then subset while still sparse and densify
ifnb_hvg <- FindVariableFeatures(ifnb, nfeatures = GB_NFEATURES)
hvg      <- VariableFeatures(ifnb_hvg)
rm(ifnb_hvg)

sparse_sub <- GetAssayData(ifnb, assay = "RNA", layer = "data")[hvg, ]
expr_hvg   <- t(as.matrix(sparse_sub))                 # cells x genes
cat("Matrix:", dim(expr_hvg), "\n")

saveRDS(hvg,           file.path(GLASSBOX_DIR, "hvg_names.rds"))
saveRDS(colnames(ifnb), file.path(GLASSBOX_DIR, "cell_names.rds"))

## numpy from reticulate's default Python is enough here;
## do NOT call use_condaenv() for this step
np <- reticulate::import("numpy")
np$save(normalizePath(file.path(GLASSBOX_DIR, "expr_hvg.npy"), mustWork = FALSE), expr_hvg)

cat("\nExported to", GLASSBOX_DIR,
    "\nNext, in a terminal from the repository root:",
    "\n  conda activate glassumap",
    "\n  python python/run_gbumap.py\n")
