## ============================================================
##  03_cellchat_SELL_followup.R
##  Disease-specific pathways and SELL (L-selectin) signalling
## ------------------------------------------------------------
##  Requires the per-condition CellChat objects from script 01.
##  Outputs: results/cellchat/
## ============================================================

source("config.R")
source("R/compat.R")

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
})

if (!exists("cc_objects"))
  cc_objects <- readRDS(file.path(CELLCHAT_DIR, "cellchat_object_list_balanced.rds"))
if (!exists("ifnb")) ifnb <- load_seurat()

## ── 1. Pathways present per condition ────────────────────────
p_day0 <- cc_objects[[DAY0_LABEL]]@netP$pathways
p_ctrl <- cc_objects[[SICK_LABEL]]@netP$pathways
p_met  <- cc_objects[[MET_LABEL]]@netP$pathways

## Disease-specific: inferred in Day40 control but not Day0,
## and whether each is still inferred under metformin
disease_specific <- setdiff(p_ctrl, p_day0)
ds_table <- data.frame(pathway = disease_specific,
                       in_metformin = disease_specific %in% p_met)
print(ds_table)
write.csv(ds_table, file.path(CELLCHAT_DIR, "CC_disease_specific_pathways.csv"),
          row.names = FALSE)

## ── 2. Is SELL inferred in each condition? ───────────────────
for (nm in names(cc_objects))
  cat(nm, ": SELL present =", "SELL" %in% cc_objects[[nm]]@netP$pathways, "\n")

## ── 3. SELL sender–receiver bubble plot (Day40 control) ──────
pdf(file.path(CELLCHAT_DIR, "SELL_bubble_Day40_Control.pdf"), width = 7, height = 4.5)
print(netVisual_bubble(cc_objects[[SICK_LABEL]], signaling = "SELL",
                       remove.isolate = FALSE))
dev.off()

## ── 4. SELL aggregated network, circle layout ────────────────
pdf(file.path(CELLCHAT_DIR, "SELL_circle_Day40_Control.pdf"), width = 7, height = 7)
netVisual_aggregate(cc_objects[[SICK_LABEL]], signaling = "SELL", layout = "circle")
dev.off()

## ── 5. Maximum SELL communication probability ────────────────
prob <- cc_objects[[SICK_LABEL]]@netP$prob
idx  <- which(dimnames(prob)[[3]] == "SELL")
cat("Max SELL communication probability:", signif(max(prob[, , idx]), 3), "\n")

## ── 6. Sell expression in lymphocytes by group ───────────────
sell_expr <- FetchData(ifnb, vars = c("Sell", CELLTYPE_COL, SAMPLE_COL)) %>%
  filter(.data[[CELLTYPE_COL]] == "Lymphocytes") %>%
  group_by(.data[[SAMPLE_COL]]) %>%
  summarise(mean_Sell      = round(mean(Sell), 3),
            pct_expressing = round(mean(Sell > 0) * 100, 1),
            n_cells        = n())
print(sell_expr)
write.csv(sell_expr, file.path(CELLCHAT_DIR, "Sell_expression_lymphocytes.csv"),
          row.names = FALSE)

## Lymphocyte proportion (% of all nuclei) per group
lymph_pct <- round(prop.table(table(ifnb@meta.data[[CELLTYPE_COL]],
                                    ifnb@meta.data[[SAMPLE_COL]]),
                              margin = 2)["Lymphocytes", ] * 100, 2)
print(lymph_pct)

cat("\n03_cellchat_SELL_followup.R complete.\n")
