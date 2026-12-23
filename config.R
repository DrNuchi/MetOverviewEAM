## ============================================================
##  config.R — the only file you should need to edit
## ------------------------------------------------------------
##  All scripts are run from the repository root and source this file.
## ============================================================

## ── Input ────────────────────────────────────────────────────
## Annotated Seurat object (snRNA-seq, all three groups).
## Either place it at the default path below or set the environment
## variable EAM_SEURAT_RDS to its location, e.g.
##   Sys.setenv(EAM_SEURAT_RDS = "~/Desktop/Metformin/met/ifnb_annotatated01122025.RDs")
SEURAT_RDS <- Sys.getenv("EAM_SEURAT_RDS",
                         unset = "data/ifnb_annotatated01122025.RDs")

## ── Metadata columns in the Seurat object ────────────────────
SAMPLE_COL    <- "Subgroup"   # experimental group (condition)
REPLICATE_COL <- "Sample"     # one value per mouse (pseudo-bulk replicate)
CELLTYPE_COL  <- "celltype"   # cell-type annotation (filled from Idents() if absent)

## ── Group labels ─────────────────────────────────────────────
DAY0_LABEL <- "Day0_Control"      # healthy baseline
SICK_LABEL <- "Day40_Control"     # untreated EAM
MET_LABEL  <- "Day40_Metformin"   # metformin-treated EAM
COND_LEVELS <- c(DAY0_LABEL, SICK_LABEL, MET_LABEL)

## ── Analysis parameters ──────────────────────────────────────
SEED       <- 42
MIN_CELLS  <- 10     # CellChat: min cells per type per group for balancing
LFC_THRESH <- 1      # DESeq2: |log2FC| > 1
FDR_THRESH <- 0.05   # DESeq2: adjusted p < 0.05

## ── Output folders ───────────────────────────────────────────
RESULTS_DIR  <- "results"
CELLCHAT_DIR <- file.path(RESULTS_DIR, "cellchat")
DEG_DIR      <- file.path(RESULTS_DIR, "DEG")
PATHWAY_DIR  <- file.path(RESULTS_DIR, "pathway")
PB_DIR       <- file.path(RESULTS_DIR, "pseudobulk")
PLOT_DIR     <- file.path(RESULTS_DIR, "plots")

## ── Metabolomics (Metabolon global discovery panel) ──────────
## Folder holding the Metabolon heart export files:
##   metadataH.csv, logtransformedH.csv, chemicalannotationH.csv
## logtransformedH.csv must be NATURAL-log, samples in rows.
METAB_DIR <- Sys.getenv("EAM_METABOLOMICS_DIR", unset = "data/metabolomics")
METAB_OUT <- file.path(RESULTS_DIR, "metabolomics")

## GROUP_NAME values in the Metabolon metadata -> analysis labels
METAB_GROUPS <- c("day 0"            = "Healthy",
                  "day 40"           = "EAM",
                  "day 40 metformin" = "Metformin")

## ── Glass Box UMAP (scripts 06–07 + python/run_gbumap.py) ────
GLASSBOX_DIR  <- file.path(RESULTS_DIR, "glassbox")   # .npy hand-off files + outputs
GB_NFEATURES  <- 500                                   # number of HVGs fed to the model

for (d in c(CELLCHAT_DIR, DEG_DIR, PATHWAY_DIR, PB_DIR, PLOT_DIR, METAB_OUT, GLASSBOX_DIR))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ── Helper: load the Seurat object once per session ──────────
load_seurat <- function() {
  if (!file.exists(SEURAT_RDS))
    stop("Seurat object not found at '", SEURAT_RDS, "'. ",
         "Edit SEURAT_RDS in config.R or set EAM_SEURAT_RDS.")
  message("Loading Seurat object: ", SEURAT_RDS)
  obj <- readRDS(SEURAT_RDS)
  if (!CELLTYPE_COL %in% colnames(obj@meta.data))
    obj[[CELLTYPE_COL]] <- Seurat::Idents(obj)
  stopifnot(SAMPLE_COL    %in% colnames(obj@meta.data))
  stopifnot(REPLICATE_COL %in% colnames(obj@meta.data))
  stopifnot(all(COND_LEVELS %in% obj@meta.data[[SAMPLE_COL]]))
  obj
}
