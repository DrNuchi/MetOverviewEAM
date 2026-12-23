## ============================================================
##  07_glassbox_import_and_plot.R
##  Glass Box UMAP, step 3 of 3: load the embedding and gene
##  contributions, plot, and summarise contributions per cell type
## ------------------------------------------------------------
##  Needs the outputs of scripts/06 and python/run_gbumap.py in
##  results/glassbox/. Uses the same Seurat object, so cell order
##  matches the embedding rows (checked below).
##
##  Contributions sum exactly to each cell's embedding coordinates,
##  so their per-cell-type means show which genes drive where a cell
##  type sits in the embedding. This is distinct from differential
##  expression.
## ============================================================

source("config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(reticulate)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(pheatmap)
  library(Polychrome)
})

set.seed(SEED)
if (!exists("ifnb")) ifnb <- load_seurat()

gb <- function(f) normalizePath(file.path(GLASSBOX_DIR, f), mustWork = TRUE)
np <- import("numpy")

hvg   <- readRDS(gb("hvg_names.rds"))
cells <- readRDS(gb("cell_names.rds"))
stopifnot(identical(cells, colnames(ifnb)))   # same object, same cell order

## ─── 1. Embedding as a Seurat reduction ───────────────────────
embedding <- np$load(gb("gbumap_embedding.npy"))
colnames(embedding) <- c("GBU_1", "GBU_2")
rownames(embedding) <- colnames(ifnb)
ifnb[["gbumap"]] <- CreateDimReducObject(embeddings = embedding, key = "GBU_", assay = "RNA")

## contributions: (cells, 2, genes)
contributions <- np$load(gb("gbumap_contributions.npy"))
stopifnot(dim(contributions)[1] == ncol(ifnb), dim(contributions)[3] == length(hvg))

## ─── 2. Plots ─────────────────────────────────────────────────
n_types <- length(unique(ifnb@meta.data[[CELLTYPE_COL]]))
my_cols <- as.vector(Polychrome::palette36.colors(n_types))

p1 <- DimPlot(ifnb, reduction = "gbumap", group.by = CELLTYPE_COL,
              label = TRUE, label.size = 5, repel = TRUE, pt.size = 0.5, cols = my_cols) +
  ggtitle("Glass Box UMAP - Cell types") + theme_bw() +
  theme(legend.text  = element_text(size = 14),
        legend.title = element_text(size = 16, face = "bold"),
        plot.title   = element_text(size = 16, face = "bold"))

## Split by condition; facet labels without underscores (object untouched)
p2 <- DimPlot(ifnb, reduction = "gbumap", group.by = CELLTYPE_COL, split.by = SAMPLE_COL,
              label = TRUE, label.size = 4, repel = TRUE, pt.size = 0.5, cols = my_cols) +
  ggtitle("Glass Box UMAP - Cell types by condition") + theme_bw() +
  theme(strip.text = element_text(size = 13, face = "bold"))
p2$data[[SAMPLE_COL]] <- gsub("_", " ", p2$data[[SAMPLE_COL]])

ggsave(file.path(GLASSBOX_DIR, "GlassBox_UMAP_celltypes.pdf"), p1, width = 10, height = 8)
ggsave(file.path(GLASSBOX_DIR, "GlassBox_UMAP_celltypes_by_condition.pdf"), p2, width = 16, height = 6)

## ─── 3. Mean |contribution| per gene, per cell type ───────────
contrib_dim1 <- contributions[, 1, ]       # cells x genes, dimension 1
contrib_dim2 <- contributions[, 2, ]       # cells x genes, dimension 2
contrib_mean <- (abs(contrib_dim1) + abs(contrib_dim2)) / 2
colnames(contrib_mean) <- hvg
rownames(contrib_mean) <- colnames(ifnb)

contrib_df <- as.data.frame(contrib_mean) %>%
  mutate(celltype = as.character(ifnb@meta.data[[CELLTYPE_COL]])) %>%
  group_by(celltype) %>%
  summarise(across(everything(), mean), .groups = "drop")

top_genes_per_ct <- lapply(unique(contrib_df$celltype), function(ct) {
  row   <- contrib_df[contrib_df$celltype == ct, -1]
  genes <- colnames(row)[order(unlist(row), decreasing = TRUE)[1:10]]
  data.frame(celltype = ct, rank = 1:10, gene = genes)
}) %>% bind_rows()
write.csv(top_genes_per_ct, file.path(GLASSBOX_DIR, "GlassBox_UMAP_top10_genes_per_celltype.csv"),
          row.names = FALSE)

top5 <- top_genes_per_ct %>% filter(rank <= 5) %>% pull(gene) %>% unique()
heat_mat <- contrib_df %>% column_to_rownames("celltype") %>%
  dplyr::select(all_of(top5)) %>% as.matrix()

pheatmap(heat_mat, scale = "column",
         color    = colorRampPalette(c("white", "navy"))(100),
         main     = "Glass Box UMAP - Mean gene contributions per cell type",
         filename = file.path(GLASSBOX_DIR, "GlassBox_UMAP_contribution_heatmap.pdf"),
         width = 12, height = 8)

## ─── 4. Per cell type AND condition ───────────────────────────
contrib_df_cond <- as.data.frame(contrib_mean) %>%
  mutate(celltype  = as.character(ifnb@meta.data[[CELLTYPE_COL]]),
         condition = as.character(ifnb@meta.data[[SAMPLE_COL]])) %>%
  group_by(celltype, condition) %>%
  summarise(across(everything(), mean), .groups = "drop") %>%
  mutate(celltype_condition = paste(celltype, gsub("_", " ", condition), sep = " | "))
write.csv(contrib_df_cond, file.path(GLASSBOX_DIR, "GlassBox_UMAP_mean_contributions_celltype_condition.csv"),
          row.names = FALSE)

## ─── 5. Cosine distance between condition profiles ────────────
## rescue_index = dist(D0, D40 control) - dist(D0, D40 metformin);
## positive = metformin profile closer to the healthy baseline.
## Descriptive only: no replicate-level statistics.
cosine_dist <- function(a, b) 1 - sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))

dist_results <- lapply(unique(contrib_df_cond$celltype), function(ct) {
  sub <- contrib_df_cond %>% filter(celltype == ct)
  if (!all(COND_LEVELS %in% sub$condition)) return(NULL)   # cell type missing in a group
  prof <- function(cond) as.numeric(sub[sub$condition == cond,
                                        !colnames(sub) %in% c("celltype", "condition", "celltype_condition")])
  d0 <- prof(DAY0_LABEL); d40 <- prof(SICK_LABEL); met <- prof(MET_LABEL)
  data.frame(celltype = ct,
             dist_D0_vs_D40Control           = cosine_dist(d0, d40),
             dist_D0_vs_D40Metformin         = cosine_dist(d0, met),
             dist_D40Control_vs_D40Metformin = cosine_dist(d40, met),
             rescue_index                    = cosine_dist(d0, d40) - cosine_dist(d0, met))
}) %>% bind_rows()
print(dist_results)
write.csv(dist_results, file.path(GLASSBOX_DIR, "GlassBox_UMAP_condition_cosine_distances.csv"),
          row.names = FALSE)

cat("\n07_glassbox_import_and_plot.R complete. Outputs in", GLASSBOX_DIR, "\n")
