## ============================================================
##  04_umap_and_cmap_plot.R
##  UMAP of annotated cell types by group, and the LINCS L1000
##  connectivity bar chart
## ------------------------------------------------------------
##  Outputs: results/plots/
## ============================================================

source("config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

if (!exists("ifnb")) ifnb <- load_seurat()

## ── UMAP split by condition ──────────────────────────────────
p_umap <- DimPlot(ifnb,
                  reduction  = "umap",
                  group.by   = CELLTYPE_COL,
                  split.by   = SAMPLE_COL,
                  label      = TRUE,
                  label.size = 6,
                  repel      = TRUE,
                  pt.size    = 0.6) +
  ggtitle("Cell types by condition") +
  theme_bw() +
  theme(legend.text     = element_text(size = 14),
        legend.title    = element_text(size = 16, face = "bold"),
        legend.key.size = unit(1.2, "lines"),
        strip.text      = element_text(size = 14, face = "bold"),
        plot.title      = element_text(size = 16, face = "bold"))

ggsave(file.path(PLOT_DIR, "UMAP_celltypes_by_condition.pdf"), p_umap,
       width = 16, height = 6)

## ── LINCS L1000 connectivity ─────────────────────────────────
## The connectivity score below was obtained from an external query of
## the LINCS L1000 / CMap resource (A549 cells, 24 h, metformin 0.01 µM)
## against the NAALADL2-high / fibrosis-low signature; it is entered here
## by hand for plotting, not computed by this script.
plot_data <- data.frame(
  Condition          = c("Metformin (0.01 uM)", "Control / Vehicle"),
  Connectivity_Score = c(12.262, 0.000)
)

p_cmap <- ggplot(plot_data, aes(x = reorder(Condition, Connectivity_Score),
                                y = Connectivity_Score, fill = Condition)) +
  geom_bar(stat = "identity", width = 0.4, color = "black") +
  scale_fill_manual(values = c("#999999", "#1f77b4")) +
  theme_minimal() +
  labs(title    = "Metformin Connectivity to NAALADL2-High / Fibrosis-Low Signature",
       subtitle = "Dataset: LINCS L1000 (A549 Cells, 24 Hours)",
       x = "Perturbagen Treatment", y = "Connectivity Score") +
  theme(plot.title = element_text(face = "bold", size = 12),
        legend.position = "none",
        axis.text = element_text(size = 10))

ggsave(file.path(PLOT_DIR, "Metformin_CMap_Connectivity_Plot.pdf"), p_cmap,
       width = 5, height = 5, units = "in", dpi = 300)

cat("\n04_umap_and_cmap_plot.R complete.\n")
