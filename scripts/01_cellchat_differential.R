## ============================================================
##  01_cellchat_differential.R
##  CellChat differential-network analysis on balanced groups
## ------------------------------------------------------------
##  Groups: Day0_Control | Day40_Control (EAM) | Day40_Metformin
##  Outputs: results/cellchat/
## ============================================================

source("config.R")
source("R/compat.R")

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(patchwork)
  library(pheatmap)
  library(ggplot2)
  library(ComplexHeatmap)
})

set.seed(SEED)

## ── Load ─────────────────────────────────────────────────────
if (!exists("ifnb")) ifnb <- load_seurat()

## ============================================================
## 1  STRATIFIED DOWNSAMPLING
##    Equal numbers of cells per cell type in every group, so that
##    differences in inferred communication are not driven by
##    differences in cell numbers.
## ============================================================
stratified_downsample <- function(seurat_obj,
                                  condition_col,
                                  celltype_col,
                                  conditions,
                                  min_cells = 10,
                                  seed = 42) {
  set.seed(seed)
  meta <- seurat_obj@meta.data
  meta$.cell <- rownames(meta)
  meta <- meta[meta[[condition_col]] %in% conditions, ]

  ct_tab <- table(meta[[celltype_col]], meta[[condition_col]])
  ct_tab <- ct_tab[, conditions, drop = FALSE]

  ## keep only cell types present with >= min_cells in EVERY group
  keep_types <- rownames(ct_tab)[apply(ct_tab, 1,
                                       function(x) all(x >= min_cells))]
  if (length(keep_types) == 0)
    stop("No cell type has >= ", min_cells, " cells in every group.")

  ## per-type target = minimum count of that type across groups
  targets <- apply(ct_tab[keep_types, , drop = FALSE], 1, min)

  keep_cells <- character(0)
  for (ct in keep_types) {
    for (cond in conditions) {
      pool <- meta$.cell[meta[[celltype_col]] == ct &
                           meta[[condition_col]] == cond]
      idx  <- sample.int(length(pool), targets[[ct]])
      keep_cells <- c(keep_cells, pool[idx])
    }
  }

  message("Retained cell types (", length(keep_types), "): ",
          paste(keep_types, collapse = ", "))
  message("Cells kept per type PER GROUP:")
  print(targets)

  subset(seurat_obj, cells = keep_cells)
}

ifnb_bal <- stratified_downsample(
  ifnb,
  condition_col = SAMPLE_COL,
  celltype_col  = CELLTYPE_COL,
  conditions    = COND_LEVELS,
  min_cells     = MIN_CELLS,
  seed          = SEED
)

## ============================================================
## 2  QC TABLES (cells per type, before / after balancing)
## ============================================================
counts_before <- as.data.frame.matrix(
  table(ifnb@meta.data[[CELLTYPE_COL]], ifnb@meta.data[[SAMPLE_COL]]))
counts_after  <- as.data.frame.matrix(
  table(ifnb_bal@meta.data[[CELLTYPE_COL]], ifnb_bal@meta.data[[SAMPLE_COL]]))

write.csv(counts_before, file.path(CELLCHAT_DIR, "QC_cells_per_type_BEFORE.csv"))
write.csv(counts_after,  file.path(CELLCHAT_DIR, "QC_cells_per_type_AFTER.csv"))

cat("\n=== Cells per group BEFORE balancing ===\n"); print(colSums(counts_before))
cat("\n=== Cells per group AFTER stratified balancing ===\n"); print(colSums(counts_after))

## ============================================================
## 3  ONE CellChat OBJECT PER CONDITION
## ============================================================
build_cellchat <- function(seurat_obj, condition_label) {

  data.input <- GetAssayData(seurat_obj, layer = "data")
  stopifnot(ncol(data.input) > 0)

  meta_input  <- seurat_obj@meta.data
  cell_labels <- droplevels(factor(meta_input[[CELLTYPE_COL]]))
  names(cell_labels) <- rownames(meta_input)
  stopifnot(all(names(cell_labels) %in% colnames(data.input)))

  cc <- createCellChat(
    object   = data.input,
    meta     = data.frame(labels = cell_labels,
                          row.names = names(cell_labels)),
    group.by = "labels")

  cc@idents <- droplevels(factor(cc@idents))
  cc@DB     <- CellChatDB.mouse

  cc <- subsetData(cc)
  stopifnot(nrow(cc@data.signaling) > 0)

  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  stopifnot(length(cc@var.features) > 0)

  cc <- computeCommunProb(cc, type = "triMean", population.size = TRUE)
  if (is.null(cc@net$prob))
    stop("computeCommunProb FAILED for ", condition_label)

  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc)

  stopifnot(!is.null(cc@net$weight))
  cc
}

cc_objects <- list()
for (cond in COND_LEVELS) {
  cells <- rownames(ifnb_bal@meta.data)[ifnb_bal@meta.data[[SAMPLE_COL]] == cond]
  message("Processing: ", cond, " | cells: ", length(cells))
  cc_objects[[cond]] <- build_cellchat(subset(ifnb_bal, cells = cells), cond)
}

## ============================================================
## 4  MERGE
## ============================================================
object.list <- cc_objects[COND_LEVELS]
cellchat    <- mergeCellChat(object.list, add.names = names(object.list))

## ============================================================
## 5  INTERACTION NUMBER AND STRENGTH PER GROUP
## ============================================================
gg1 <- compareInteractions(cellchat, show.legend = FALSE,
                           group = seq_along(object.list), measure = "count")
gg2 <- compareInteractions(cellchat, show.legend = FALSE,
                           group = seq_along(object.list), measure = "weight")

pdf(file.path(CELLCHAT_DIR, "CC_01_interactions_balanced.pdf"), width = 8, height = 4)
print(gg1 + gg2)
dev.off()

## ============================================================
## 6  DIFFERENTIAL INTERACTION NETWORKS
## ------------------------------------------------------------
##  Red  = increased in the 2nd group of the pair
##  Blue = decreased in the 2nd group of the pair
##   (1,2) = disease onset      (Day0 -> Day40 control)
##   (2,3) = metformin effect   (Day40 control -> Day40 metformin)
## ============================================================
pdf(file.path(CELLCHAT_DIR, "CC_02_diffInteraction_networks.pdf"), width = 11, height = 10)
par(mfrow = c(1, 1), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "count",
                          comparison = c(2, 3), vertex.label.cex = 1.4,
                          title.name = "Diff. interactions (count): Met vs Control")
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight",
                          comparison = c(2, 3), vertex.label.cex = 1.4,
                          title.name = "Diff. strength: Met vs Control")
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "count",
                          comparison = c(1, 2), vertex.label.cex = 1.4,
                          title.name = "Diff. interactions (count): Day40 vs Day0")
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight",
                          comparison = c(1, 2), vertex.label.cex = 1.4,
                          title.name = "Diff. strength: Day40 vs Day0")
dev.off()

## Per-condition circle plots of interaction count
for (cond_name in names(cc_objects)) {
  pdf(file.path(CELLCHAT_DIR, paste0("CC_circle_", cond_name, ".pdf")),
      width = 10, height = 10)
  netVisual_circle(
    cc_objects[[cond_name]]@net$count,
    weight.scale = TRUE,
    label.edge   = FALSE,
    title.name   = paste("Interaction count —", cond_name)
  )
  dev.off()
}

## Heatmap view of the same differential (per cell-type pair)
pdf(file.path(CELLCHAT_DIR, "CC_03_diff_heatmaps.pdf"), width = 11, height = 5)
h1 <- netVisual_heatmap(cellchat, measure = "count",  comparison = c(2, 3))
h2 <- netVisual_heatmap(cellchat, measure = "weight", comparison = c(2, 3))
ComplexHeatmap::draw(h1 + h2, ht_gap = unit(1, "cm"))
dev.off()

## ============================================================
## 7  STATISTICAL TESTING OF SIGNALLING CHANGES (rankNet, Wilcoxon)
## ============================================================
pdf(file.path(CELLCHAT_DIR, "CC_04_rankNet_stats.pdf"), width = 10, height = 8)
print(rankNet(cellchat, mode = "comparison", comparison = c(2, 3),
              stacked = TRUE, do.stat = TRUE) +
        ggtitle("Metformin vs Day40 Control (Wilcoxon)"))
print(rankNet(cellchat, mode = "comparison", comparison = c(1, 2),
              stacked = TRUE, do.stat = TRUE) +
        ggtitle("Day40 Control vs Day0 (Wilcoxon)"))
dev.off()

rank_out <- rankNet(cellchat, mode = "comparison", comparison = c(2, 3),
                    stacked = TRUE, do.stat = TRUE, return.data = TRUE)
write.csv(rank_out$signaling.contribution,
          file.path(CELLCHAT_DIR, "CC_rankNet_Met_vs_Control.csv"), row.names = FALSE)

## ============================================================
## 8  SIGNALLING-ROLE HEATMAPS (outgoing / incoming per group)
## ============================================================
pathway.union <- Reduce(union, lapply(object.list, function(x) x@netP$pathways))
n_paths <- length(pathway.union)

pdf(file.path(CELLCHAT_DIR, "CC_05_signalingRole_heatmaps.pdf"),
    width = 16, height = max(11, n_paths * 0.28))
for (i in seq_along(object.list)) {
  ComplexHeatmap::draw(
    netAnalysis_signalingRole_heatmap(
      object.list[[i]], pattern = "all",
      signaling = pathway.union,
      title  = names(object.list)[i],
      height = max(10, n_paths * 0.22),
      width  = 6,
      font.size = 8))
}
dev.off()

## ============================================================
## 9  PATHWAY-STRENGTH MATRIX ACROSS GROUPS
## ============================================================
pathway_strength <- function(cc) {
  prob <- cc@netP$prob                 # array: [source, target, pathway]
  if (is.null(prob) || length(dim(prob)) < 3)
    return(setNames(numeric(0), character(0)))
  s <- apply(prob, 3, sum)
  s[dimnames(prob)[[3]]]
}

strength_list <- lapply(object.list, pathway_strength)
all_paths <- Reduce(union, lapply(strength_list, names))

mat_raw <- sapply(strength_list, function(s) {
  v <- setNames(rep(0, length(all_paths)), all_paths)
  v[names(s)] <- s
  v
})
colnames(mat_raw) <- names(object.list)
mat_raw <- mat_raw[rowSums(mat_raw) > 0, , drop = FALSE]
write.csv(mat_raw, file.path(CELLCHAT_DIR, "CC_pathway_strength_matrix.csv"))

## Row z-scored
pdf(file.path(CELLCHAT_DIR, "CC_06_pathway_strength_heatmap.pdf"), width = 7, height = 10)
pheatmap(mat_raw, cluster_rows = TRUE, cluster_cols = FALSE, scale = "row",
         main = "Pathway signalling strength (balanced groups, row z-score)")
dev.off()

## Raw absolute strength (no row scaling)
pdf(file.path(CELLCHAT_DIR, "CC_06_pathway_strength_heatmap_RAW.pdf"), width = 7, height = 11)
pheatmap(mat_raw,
         scale        = "none",
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         color        = colorRampPalette(c("white", "#fee0d2", "#de2d26"))(100),
         main         = "Pathway signalling strength (balanced groups, absolute)")
dev.off()

## Metformin − Day40 control difference
mat_diff <- matrix(mat_raw[, MET_LABEL] - mat_raw[, SICK_LABEL], ncol = 1,
                   dimnames = list(rownames(mat_raw), "Metformin - Control"))
mat_diff <- mat_diff[order(mat_diff[, 1]), , drop = FALSE]

pdf(file.path(CELLCHAT_DIR, "CC_07_metformin_vs_control_diff.pdf"), width = 5, height = 10)
pheatmap(mat_diff, cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
         main = "Metformin - Control (pathway strength)")
dev.off()

## ============================================================
## 10  SAVE OBJECTS
## ============================================================
saveRDS(object.list, file.path(CELLCHAT_DIR, "cellchat_object_list_balanced.rds"))
saveRDS(cellchat,    file.path(CELLCHAT_DIR, "cellchat_merged_balanced.rds"))

cat("\n01_cellchat_differential.R complete. Outputs in", CELLCHAT_DIR, "\n")
