## ============================================================
##  run_all.R — run the full pipeline from the repository root
##    Rscript run_all.R
##  Set RUN_SNRNA / RUN_METAB to FALSE to run only one part.
## ============================================================

RUN_SNRNA <- TRUE    # scripts 01–04 (needs the Seurat object)
RUN_METAB <- TRUE    # script 05 (needs the Metabolon heart files)

source("config.R")

if (RUN_SNRNA) {
  ifnb <- load_seurat()   # loaded once, shared by scripts 01–04
  source("scripts/01_cellchat_differential.R")
  source("scripts/02_pseudobulk_DEG_pathways.R")
  source("scripts/03_cellchat_SELL_followup.R")
  source("scripts/04_umap_and_cmap_plot.R")
}

if (RUN_METAB) {
  source("scripts/05_metabolomics_heart_energetics.R")
}

writeLines(capture.output(sessionInfo()),
           file.path(RESULTS_DIR, "sessionInfo.txt"))
cat("\nAll analyses complete. Outputs in", RESULTS_DIR, "\n")
