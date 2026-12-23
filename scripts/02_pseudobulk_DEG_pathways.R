## ============================================================
##  02_pseudobulk_DEG_pathways.R
##  Pseudo-bulk differential expression (DESeq2) and pathway analysis
## ------------------------------------------------------------
##  One pseudo-bulk profile per mouse (Sample) x cell type.
##  Contrasts:
##    sick_vs_healthy      Day40_Control   vs Day0_Control
##    metformin_vs_sick    Day40_Metformin vs Day40_Control
##    metformin_vs_healthy Day40_Metformin vs Day0_Control
##  Pathways: GO-BP ORA, KEGG ORA, GSEA on MSigDB Hallmarks
##  Outputs: results/pseudobulk, results/DEG, results/pathway, results/plots
## ============================================================

source("config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(pheatmap)
  library(viridis)
  library(RColorBrewer)
  library(scales)
  library(Matrix)
  library(DESeq2)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(enrichplot)
  library(msigdbr)
  library(fgsea)
})

set.seed(SEED)

## ─── 1. LOAD DATA ────────────────────────────────────────────
if (!exists("ifnb")) ifnb <- load_seurat()

cat("Subgroup values:\n"); print(table(ifnb@meta.data[[SAMPLE_COL]]))
cat("celltype values:\n"); print(table(ifnb@meta.data[[CELLTYPE_COL]]))
cat("Cross-tab (celltype x Subgroup):\n")
print(table(ifnb@meta.data[[CELLTYPE_COL]], ifnb@meta.data[[SAMPLE_COL]]))

groups_of_interest <- COND_LEVELS

cell_type_counts <- table(ifnb@meta.data[[CELLTYPE_COL]][
  ifnb@meta.data[[SAMPLE_COL]] %in% groups_of_interest])
cell_types <- names(cell_type_counts[cell_type_counts > 0])
cat("Cell types to analyse (", length(cell_types), "):\n"); print(cell_types)

## ─── 2. BUILD PSEUDO-BULK ────────────────────────────────────
## Aggregates raw counts per (Sample x celltype). Each Sample is one
## pseudo-replicate. Returns a list per cell type with $counts and $col_data.
build_pseudobulk <- function(seurat_obj,
                             cell_type_col = CELLTYPE_COL,
                             sample_col    = REPLICATE_COL,
                             group_col     = SAMPLE_COL) {

  pseudobulk_list <- list()

  for (ct in cell_types) {
    cat("\nBuilding pseudobulk for:", ct, "\n")

    cells_use <- rownames(seurat_obj@meta.data)[
      seurat_obj@meta.data[[cell_type_col]] == ct &
        seurat_obj@meta.data[[group_col]] %in% groups_of_interest
    ]
    cat("  Cells found:", length(cells_use), "\n")

    ## Low threshold so rare cell types are kept; DESeq2 fails gracefully
    ## (caught below) if a group has no replicate.
    if (length(cells_use) < 3) {
      warning("Too few cells for ", ct, " (n=", length(cells_use), ") - skipping")
      next
    }

    sub_obj <- subset(seurat_obj, cells = cells_use)

    ## Seurat v4 / v5 compatible
    counts_mat <- tryCatch(
      GetAssayData(sub_obj, assay = "RNA", layer = "counts"),
      error = function(e)
        GetAssayData(sub_obj, assay = "RNA", slot  = "counts")
    )

    meta <- sub_obj@meta.data[, c(sample_col, group_col), drop = FALSE]

    samples   <- unique(meta[[sample_col]])
    pb_counts <- sapply(samples, function(s) {
      idx <- which(meta[[sample_col]] == s)
      if (length(idx) == 1) counts_mat[, idx, drop = FALSE][, 1]
      else Matrix::rowSums(counts_mat[, idx])
    })

    col_data <- meta[!duplicated(meta[[sample_col]]), , drop = FALSE]
    rownames(col_data) <- col_data[[sample_col]]
    col_data <- col_data[colnames(pb_counts), , drop = FALSE]
    col_data$group <- factor(col_data[[group_col]], levels = COND_LEVELS)

    cat("  Samples per group:\n"); print(table(col_data$group))

    pseudobulk_list[[ct]] <- list(counts = pb_counts, col_data = col_data)

    out_csv <- file.path(PB_DIR, paste0("pseudobulk_", gsub(" ", "_", ct), "_counts.csv"))
    write.csv(as.data.frame(as.matrix(pb_counts)), out_csv)
    cat("  Saved:", out_csv, "\n")
  }

  pseudobulk_list
}

pb_list <- build_pseudobulk(ifnb)
cat("\nPseudo-bulk built for", length(pb_list), "cell types.\n")

## ─── 3. DESeq2 WRAPPER ───────────────────────────────────────
## counts / col_data are pre-subset to the two groups compared.
## contrast_vec = c("group", numerator, denominator)
run_DESeq2 <- function(counts, col_data, contrast_vec,
                       lfc_thresh = LFC_THRESH,
                       fdr_thresh = FDR_THRESH) {

  col_data$group <- droplevels(factor(col_data$group, levels = COND_LEVELS))

  ## Gene filter: >= 1 count in at least 2 samples
  keep        <- rowSums(counts >= 1) >= 2
  counts_filt <- counts[keep, , drop = FALSE]
  if (nrow(counts_filt) == 0) stop("No genes pass count filter.")

  fit_type <- ifelse(ncol(counts_filt) >= 6, "parametric", "local")

  dds <- DESeqDataSetFromMatrix(countData = round(counts_filt),
                                colData   = col_data,
                                design    = ~ group)
  dds <- DESeq(dds, fitType = fit_type, quiet = TRUE)

  if (!all(contrast_vec[2:3] %in% levels(col_data$group)))
    stop("Contrast levels not in data: ", paste(contrast_vec[2:3], collapse = " vs "))

  res <- results(dds, contrast = contrast_vec, alpha = fdr_thresh)

  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    mutate(
      significant = !is.na(padj) & padj < fdr_thresh &
        abs(log2FoldChange) > lfc_thresh,
      direction   = case_when(
        significant & log2FoldChange >  lfc_thresh ~ "Up",
        significant & log2FoldChange < -lfc_thresh ~ "Down",
        TRUE ~ "NS"
      )
    )

  list(dds = dds, results = res_df)
}

## ─── 4. RUN DEG: ALL CELL TYPES x ALL CONTRASTS ──────────────
contrasts_list <- list(
  sick_vs_healthy      = c("group", SICK_LABEL, DAY0_LABEL),
  metformin_vs_sick    = c("group", MET_LABEL,  SICK_LABEL),
  metformin_vs_healthy = c("group", MET_LABEL,  DAY0_LABEL)
)

deg_results <- list()

for (ct in names(pb_list)) {
  cat("\n== DEG for:", ct, "==\n")
  deg_results[[ct]] <- list()

  counts   <- pb_list[[ct]]$counts
  col_data <- pb_list[[ct]]$col_data
  col_data$group <- factor(col_data$group, levels = COND_LEVELS)
  present_levels <- levels(droplevels(col_data$group))
  cat("  Groups present:", paste(present_levels, collapse = ", "), "\n")

  for (contrast_name in names(contrasts_list)) {
    cat("  Contrast:", contrast_name, "\n")
    grps_needed <- contrasts_list[[contrast_name]][2:3]

    if (!all(grps_needed %in% present_levels)) {
      cat("    Skipping - needed:", paste(grps_needed, collapse = " vs "), "\n")
      next
    }

    col_data_sub       <- col_data[col_data$group %in% grps_needed, , drop = FALSE]
    col_data_sub$group <- droplevels(col_data_sub$group)
    counts_sub         <- counts[, rownames(col_data_sub), drop = FALSE]

    tryCatch({
      res <- run_DESeq2(counts_sub, col_data_sub, contrasts_list[[contrast_name]])
      deg_results[[ct]][[contrast_name]] <- res

      out_file <- file.path(DEG_DIR, paste0("DEG_", gsub(" ", "_", ct), "_",
                                            contrast_name, ".csv"))
      write.csv(res$results, out_file, row.names = FALSE)
      cat("    Saved:", out_file, "\n")
      cat("    Sig DEGs:", sum(res$results$significant, na.rm = TRUE),
          "( Up:",   sum(res$results$direction == "Up",   na.rm = TRUE),
          "/ Down:", sum(res$results$direction == "Down", na.rm = TRUE), ")\n")
    }, error = function(e) {
      cat("    ERROR:", conditionMessage(e), "\n")
    })
  }
}

## ─── 5. DEG SUMMARY TABLE ────────────────────────────────────
summary_rows <- lapply(names(deg_results), function(ct) {
  lapply(names(deg_results[[ct]]), function(cn) {
    r <- deg_results[[ct]][[cn]]$results
    data.frame(celltype    = ct,
               contrast    = cn,
               n_up        = sum(r$direction == "Up",   na.rm = TRUE),
               n_down      = sum(r$direction == "Down", na.rm = TRUE),
               n_sig_total = sum(r$significant,         na.rm = TRUE))
  }) %>% bind_rows()
}) %>% bind_rows()

print(summary_rows)
write.csv(summary_rows, file.path(DEG_DIR, "DEG_summary.csv"), row.names = FALSE)

## ─── 6. VOLCANO PLOTS ────────────────────────────────────────
plot_volcano <- function(res_df, title, top_n = 20,
                         lfc_thresh = LFC_THRESH, fdr_thresh = FDR_THRESH) {

  top_genes <- res_df %>%
    filter(!is.na(padj), significant) %>%
    arrange(padj) %>%
    slice_head(n = top_n)

  plot_df <- res_df %>% filter(!is.na(padj), padj > 0, padj <= 1)

  n_up    <- sum(res_df$direction == "Up",   na.rm = TRUE)
  n_down  <- sum(res_df$direction == "Down", na.rm = TRUE)
  has_sig <- nrow(top_genes) > 0

  ggplot(plot_df, aes(x = log2FoldChange, y = -log10(padj), color = direction)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "grey70"),
                       drop = FALSE) +
    geom_hline(yintercept = -log10(fdr_thresh), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed", color = "grey40") +
    { if (has_sig)
      geom_text_repel(data = top_genes, aes(label = gene),
                      size = 4, max.overlaps = 15, show.legend = FALSE) } +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(title    = title,
         subtitle = paste0("Up: ", n_up, "  |  Down: ", n_down,
                           "  |  FDR < ", fdr_thresh, ", |log2FC| > ", lfc_thresh),
         x = "log2 Fold Change", y = "-log10(adjusted p-value)", color = "Direction") +
    { if (!has_sig)
      annotate("text", x = 0,
               y = max(-log10(plot_df$padj), na.rm = TRUE) * 0.5,
               label = "No significant DEGs",
               color = "grey50", size = 5, fontface = "italic") } +
    theme_bw(base_size = 12) +
    theme(plot.title    = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(color = "grey40", size = 9))
}

pdf(file.path(PLOT_DIR, "Volcano_all_celltypes_contrasts.pdf"), width = 10, height = 8)
for (ct in names(deg_results)) {
  for (contrast_name in names(deg_results[[ct]])) {
    print(plot_volcano(deg_results[[ct]][[contrast_name]]$results,
                       title = paste0(ct, "  |  ", contrast_name)))
  }
}
dev.off()

## ─── 7. PATHWAY ANALYSIS ─────────────────────────────────────
hallmarks <- msigdbr(species = "Mus musculus", collection = "H") %>%
  dplyr::select(gs_name, gene_symbol)

## GO-BP over-representation
run_ora <- function(gene_list, background, ont = "BP", org_db = org.Mm.eg.db) {
  if (length(gene_list) == 0) return(NULL)
  eg <- bitr(gene_list,  fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)
  bg <- bitr(background, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)
  if (nrow(eg) == 0) return(NULL)
  enrichGO(gene = eg$ENTREZID, universe = bg$ENTREZID, OrgDb = org_db,
           ont = ont, pAdjustMethod = "BH",
           pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
}

## KEGG over-representation
run_kegg <- function(gene_list, background, organism = "mmu", org_db = org.Mm.eg.db) {
  if (length(gene_list) == 0) return(NULL)
  eg <- bitr(gene_list,  fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)
  bg <- bitr(background, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)
  if (nrow(eg) == 0) return(NULL)
  enrichKEGG(gene = eg$ENTREZID, universe = bg$ENTREZID, organism = organism,
             pAdjustMethod = "BH", pvalueCutoff = 0.05)
}

## GSEA on Hallmarks, genes ranked by DESeq2 Wald statistic
run_gsea_hallmark <- function(res_df, gene_sets = hallmarks,
                              min_size = 10, max_size = 500) {
  ranked_df <- res_df %>% filter(!is.na(stat)) %>% arrange(desc(stat))
  if (nrow(ranked_df) == 0) return(NULL)
  ranked   <- setNames(ranked_df$stat, ranked_df$gene)
  pathways <- split(gene_sets$gene_symbol, gene_sets$gs_name)
  fgsea(pathways = pathways, stats = ranked,
        minSize = min_size, maxSize = max_size, nPermSimple = 10000)
}

save_if <- function(obj, fname) {
  if (!is.null(obj) && nrow(as.data.frame(obj)) > 0)
    write.csv(as.data.frame(obj), fname, row.names = FALSE)
}
## fgsea's leadingEdge is a list-column; collapse it before writing
save_gsea <- function(obj, fname) {
  if (!is.null(obj) && nrow(obj) > 0) {
    df <- as.data.frame(obj)
    if ("leadingEdge" %in% colnames(df))
      df$leadingEdge <- sapply(df$leadingEdge, paste, collapse = ";")
    write.csv(df, fname, row.names = FALSE)
  }
}

pathway_results <- list()

for (ct in names(deg_results)) {
  cat("\n-- Pathway analysis:", ct, "--\n")
  pathway_results[[ct]] <- list()

  for (contrast_name in names(deg_results[[ct]])) {
    cat("  Contrast:", contrast_name, "\n")

    res_df     <- deg_results[[ct]][[contrast_name]]$results
    background <- res_df$gene
    up_genes   <- filter(res_df, direction == "Up")   %>% pull(gene)
    down_genes <- filter(res_df, direction == "Down") %>% pull(gene)

    ora_up  <- tryCatch(run_ora(up_genes,    background), error = function(e) NULL)
    ora_dn  <- tryCatch(run_ora(down_genes,  background), error = function(e) NULL)
    kegg_up <- tryCatch(run_kegg(up_genes,   background), error = function(e) NULL)
    kegg_dn <- tryCatch(run_kegg(down_genes, background), error = function(e) NULL)
    gsea_h  <- tryCatch(run_gsea_hallmark(res_df),        error = function(e) NULL)

    pathway_results[[ct]][[contrast_name]] <- list(
      ora_up = ora_up, ora_dn = ora_dn,
      kegg_up = kegg_up, kegg_dn = kegg_dn,
      gsea_h = gsea_h)

    prefix <- file.path(PATHWAY_DIR, paste0(gsub(" ", "_", ct), "_", contrast_name))
    save_if(ora_up,  paste0(prefix, "_GO_BP_up.csv"))
    save_if(ora_dn,  paste0(prefix, "_GO_BP_down.csv"))
    save_if(kegg_up, paste0(prefix, "_KEGG_up.csv"))
    save_if(kegg_dn, paste0(prefix, "_KEGG_down.csv"))
    save_gsea(gsea_h, paste0(prefix, "_GSEA_hallmark.csv"))

    cat("    Up:", length(up_genes), "| Down:", length(down_genes), "\n")
  }
}

## ─── 8. PATHWAY PLOTS ────────────────────────────────────────
plot_ora_dot <- function(enrich_obj, title, filename, show_n = 15) {
  if (is.null(enrich_obj) || nrow(as.data.frame(enrich_obj)) == 0) return(invisible(NULL))
  p <- dotplot(enrich_obj, showCategory = show_n, font.size = 8) +
    ggtitle(title) + theme(plot.title = element_text(face = "bold", size = 9))
  ggsave(filename, p, width = 8, height = 6)
}

plot_gsea_curves <- function(gsea_res, res_df, gene_sets, title, filename, top_n = 5) {
  if (is.null(gsea_res) || nrow(gsea_res) == 0) return(invisible(NULL))
  ranked_df <- res_df %>% filter(!is.na(stat)) %>% arrange(desc(stat))
  rnk       <- setNames(ranked_df$stat, ranked_df$gene)
  pathways  <- split(gene_sets$gene_symbol, gene_sets$gs_name)
  top_paths <- as.data.frame(gsea_res) %>% arrange(padj) %>%
    slice_head(n = top_n) %>% pull(pathway)
  if (length(top_paths) == 0) return(invisible(NULL))

  pdf(filename, width = 8, height = 4)
  for (pw in top_paths) {
    if (pw %in% names(pathways))
      print(plotEnrichment(pathways[[pw]], rnk) +
              ggtitle(paste0(title, "\n", pw)) +
              theme(plot.title = element_text(size = 8)))
  }
  dev.off()
}

for (ct in names(pathway_results)) {
  for (contrast_name in names(pathway_results[[ct]])) {
    pw     <- pathway_results[[ct]][[contrast_name]]
    pfx    <- file.path(PLOT_DIR, paste0(gsub(" ", "_", ct), "_", contrast_name))
    res_df <- deg_results[[ct]][[contrast_name]]$results

    plot_ora_dot(pw$ora_up,  paste("GO-BP Up |",   ct, "|", contrast_name), paste0(pfx, "_GO_BP_up.pdf"))
    plot_ora_dot(pw$ora_dn,  paste("GO-BP Down |", ct, "|", contrast_name), paste0(pfx, "_GO_BP_down.pdf"))
    plot_ora_dot(pw$kegg_up, paste("KEGG Up |",    ct, "|", contrast_name), paste0(pfx, "_KEGG_up.pdf"))
    plot_ora_dot(pw$kegg_dn, paste("KEGG Down |",  ct, "|", contrast_name), paste0(pfx, "_KEGG_down.pdf"))
    plot_gsea_curves(pw$gsea_h, res_df, hallmarks,
                     paste("GSEA Hallmarks |", ct, "|", contrast_name),
                     paste0(pfx, "_GSEA_hallmark.pdf"))
  }
}

## ─── 9a. CROSS-CELL-TYPE GO-BP BUBBLE PLOTS ──────────────────
make_bubble <- function(pathway_results, contrast_name, direction = "up", top_n = 5) {
  slot_name <- paste0("ora_", direction)

  df <- lapply(names(pathway_results), function(ct) {
    obj <- pathway_results[[ct]][[contrast_name]][[slot_name]]
    if (is.null(obj)) return(NULL)
    res <- as.data.frame(obj)
    if (nrow(res) == 0) return(NULL)
    res %>% arrange(p.adjust) %>% slice_head(n = top_n) %>% mutate(celltype = ct)
  }) %>% bind_rows()

  if (nrow(df) == 0) {
    cat("  No terms for bubble:", contrast_name, direction, "\n")
    return(invisible(NULL))
  }

  p <- ggplot(df, aes(x = celltype, y = Description,
                      size = Count, color = -log10(p.adjust))) +
    geom_point(alpha = 0.8) +
    scale_color_viridis_c(option = "C", name = "-log10(FDR)") +
    scale_size_continuous(range = c(2, 8), name = "Gene count") +
    labs(title = paste("GO-BP", toupper(direction), "-", contrast_name), x = NULL, y = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 11),
          plot.title  = element_text(face = "bold"))

  ggsave(file.path(PLOT_DIR, paste0("bubble_", contrast_name, "_", direction, ".pdf")),
         p, width = 10, height = max(5, nrow(df) * 0.25))
}

for (contrast_name in names(contrasts_list))
  for (d in c("up", "dn"))
    make_bubble(pathway_results, contrast_name, direction = d)

## ─── 9b. CROSS-CELL-TYPE GSEA HALLMARK BUBBLE PLOTS ──────────
## Uses GSEA results, so cell types without significant DEGs still appear.
make_gsea_bubble <- function(pathway_results, contrast_name,
                             direction = "up",   # "up" = NES > 0, "down" = NES < 0
                             top_n = 5, fdr_cut = 0.25) {

  df <- lapply(names(pathway_results), function(ct) {
    obj <- pathway_results[[ct]][[contrast_name]][["gsea_h"]]
    if (is.null(obj)) return(NULL)
    res <- as.data.frame(obj) %>% filter(!is.na(padj), padj < fdr_cut)
    if (direction == "up")   res <- filter(res, NES > 0)
    if (direction == "down") res <- filter(res, NES < 0)
    if (nrow(res) == 0) return(NULL)
    res %>% arrange(padj) %>% slice_head(n = top_n) %>%
      mutate(celltype = ct,
             pathway  = gsub("_", " ", gsub("HALLMARK_", "", pathway)),
             abs_NES  = abs(NES))
  }) %>% bind_rows()

  if (nrow(df) == 0) {
    cat("  No GSEA terms for bubble:", contrast_name, direction, "\n")
    return(invisible(NULL))
  }

  dir_label <- ifelse(direction == "up", "Activated (NES > 0)", "Suppressed (NES < 0)")

  p <- ggplot(df, aes(x = celltype, y = pathway, size = abs_NES, color = -log10(padj))) +
    geom_point(alpha = 0.85) +
    scale_color_viridis_c(option = "C", name = "-log10(FDR)") +
    scale_size_continuous(range = c(2, 8), name = "| NES |") +
    labs(title = paste("GSEA Hallmarks —", dir_label),
         subtitle = paste("Contrast:", gsub("_", " ", contrast_name)),
         x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(axis.text.x   = element_text(angle = 45, hjust = 1, size = 9),
          axis.text.y   = element_text(size = 9),
          plot.title    = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(color = "grey40", size = 9),
          legend.position = "right")

  ggsave(file.path(PLOT_DIR, paste0("GSEA_bubble_", contrast_name, "_", direction, ".pdf")),
         p,
         width  = max(8, length(unique(df$celltype)) * 0.8),
         height = max(5, length(unique(df$pathway))  * 0.35))
}

for (contrast_name in names(contrasts_list))
  for (d in c("up", "down"))
    make_gsea_bubble(pathway_results, contrast_name, direction = d)

cat("\n02_pseudobulk_DEG_pathways.R complete.\n")
