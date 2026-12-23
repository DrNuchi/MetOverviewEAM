###############################################################################
## 05_metabolomics_heart_energetics.R
## Cardiac phosphorylation-potential dissociation analysis (EAM + metformin)
##   Healthy (day 0) / EAM (day 40) / EAM + metformin (day 40), heart, n = 6/group

## For the DRUG contrast (Metformin vs EAM) the script reports:
##   (1) PRIMARY       : ATP/ADP ratio (one test) + ATP, ADP, AMP
##   (2) NEGATIVE ARM 1: TCA-cycle intermediates
##   (3) NEGATIVE ARM 2: NAD pool
##   (4) NEGATIVE ARM 3: glutathione redox couple (GSH/GSSG) + members
##   (5) a summary table (positive index vs each arm)
##
## logtransformedH.csv = NATURAL LOG; ratios are formed on linear values.
## Welch t-tests, nominal p. Metabolite-level inference only: NOT a direct
## ATP turnover, respiration or membrane-potential assay.
## Outputs: results/metabolomics/
###############################################################################

source("config.R")
suppressPackageStartupMessages(library(tidyverse))
source("R/metabolomics_utils.R")

## ─── load HEART data ──────────────────────────────────────────────────────
d   <- load_metabolon("H")
Mln <- d$Mln; grp <- d$grp; chem <- d$chem

## ─── 0. annotated names per pathway (to confirm exact Metabolon names) ────
sink(file.path(METAB_OUT, "Heart_annotated_names_by_pathway.txt"))
cat("=== TCA cycle ===\n")
print(list_names("citrate|aconitat|ketoglutar|oxoglutar|succinat|fumarat|malate|isocitrat|oxaloacet|pyruvat"))
cat("\n=== Energy charge / purine pool ===\n")
print(list_names("^ATP$|^ADP$|^AMP$|adenosine|inosine|hypoxanthine|xanthine|^IMP$|nicotinamide|^NAD|phosphocreatine|creatine"))
cat("\n=== Redox / NAD ===\n")
print(list_names("nicotinate|nicotinamide|NAD|NADH|NADP|glutathione|GSSG|GSH"))
sink()

## ─── three-group tester (effect size in log2 + nominal Welch p) ───────────
grp3 <- function(v, label, log2eff = TRUE) {
  gm  <- function(g) mean(v[grp == g], na.rm = TRUE)
  eff <- function(a, b) if (log2eff) log2(gm(a) / gm(b)) else (gm(a) - gm(b)) / log(2)
  tibble(readout = label, Healthy = gm("Healthy"), EAM = gm("EAM"),
         Metformin = gm("Metformin"),
         disease_log2 = eff("EAM", "Healthy"),
         disease_p    = t.test(v[grp == "EAM"], v[grp == "Healthy"])$p.value,
         drug_log2    = eff("Metformin", "EAM"),
         drug_p       = t.test(v[grp == "Metformin"], v[grp == "EAM"])$p.value)
}
## per-metabolite tester on the log scale (arm members)
mtest <- function(names_vec, arm) {
  map_dfr(names_vec, function(nm) {
    v <- ln_vals(nm); if (is.null(v)) return(NULL)
    grp3(v, nm, log2eff = FALSE) %>% mutate(arm = arm)
  })
}

## ─── (1) PRIMARY: ATP/ADP ratio ───────────────────────────────────────────
ATP <- lin_vals("adenosine 5'-triphosphate (ATP)")
ADP <- lin_vals("adenosine 5'-diphosphate (ADP)")
AMP <- lin_vals("adenosine 5'-monophosphate (AMP)")
stopifnot(!is.null(ATP), !is.null(ADP))
primary <- grp3(ATP / ADP, "ATP/ADP ratio")
pool    <- mtest(c("adenosine 5'-triphosphate (ATP)",
                   "adenosine 5'-diphosphate (ADP)",
                   "adenosine 5'-monophosphate (AMP)"), "Adenylate pool")

## ─── (2) NEGATIVE ARM 1: TCA-cycle intermediates ──────────────────────────
tca <- mtest(c("pyruvate", "citrate", "aconitate [cis or trans]", "isocitrate",
               "alpha-ketoglutarate", "succinate", "fumarate", "malate",
               "phosphoenolpyruvate (PEP)"), "TCA cycle")

## ─── (3) NEGATIVE ARM 2: NAD pool ─────────────────────────────────────────
nad <- mtest(c("nicotinamide adenine dinucleotide (NAD+)", "nicotinamide",
               "nicotinamide ribonucleotide (NMN)", "nicotinamide riboside"), "NAD pool")

## ─── (4) NEGATIVE ARM 3: glutathione redox ────────────────────────────────
GSH  <- lin_vals("glutathione, reduced (GSH)")
GSSG <- lin_vals("glutathione, oxidized (GSSG)")
redox_ratio <- if (!is.null(GSH) && !is.null(GSSG)) grp3(GSH / GSSG, "GSH/GSSG ratio") else NULL
redox_mem   <- mtest(c("glutathione, reduced (GSH)", "glutathione, oxidized (GSSG)"),
                     "Glutathione")

## ─── (5) SUMMARY: positive index vs each arm ──────────────────────────────
arm_summary <- function(tbl, arm) {
  tibble(arm = arm, n = nrow(tbl),
         n_drug_p_lt_0.05     = sum(tbl$drug_p < 0.05, na.rm = TRUE),
         max_abs_drug_log2    = max(abs(tbl$drug_log2), na.rm = TRUE),
         median_abs_drug_log2 = median(abs(tbl$drug_log2), na.rm = TRUE))
}
dissociation <- bind_rows(
  tibble(arm = "ATP/ADP ratio (PRIMARY)", n = 1,
         n_drug_p_lt_0.05     = as.integer(primary$drug_p < 0.05),
         max_abs_drug_log2    = abs(primary$drug_log2),
         median_abs_drug_log2 = abs(primary$drug_log2)),
  arm_summary(tca,       "TCA cycle"),
  arm_summary(nad,       "NAD pool"),
  arm_summary(redox_mem, "Glutathione redox")
)

## ─── write + report ───────────────────────────────────────────────────────
out <- function(f) file.path(METAB_OUT, f)
write.csv(primary, out("Dissoc_primary_ATPADP.csv"), row.names = FALSE)
write.csv(pool,    out("Dissoc_adenylate_pool.csv"), row.names = FALSE)
write.csv(bind_rows(tca, nad, redox_mem), out("Dissoc_negative_arms.csv"), row.names = FALSE)
if (!is.null(redox_ratio))
  write.csv(redox_ratio, out("Dissoc_GSHGSSG_ratio.csv"), row.names = FALSE)
write.csv(dissociation, out("Dissoc_summary.csv"), row.names = FALSE)

cat("\n=== (1) PRIMARY: ATP/ADP ratio ===\n");            print(as.data.frame(primary), digits = 3)
cat("\n--- adenylate pool members ---\n");                  print(as.data.frame(pool %>% select(readout, drug_log2, drug_p)), digits = 3)
cat("\n=== (2) TCA cycle (drug contrast) ===\n");           print(as.data.frame(tca %>% select(readout, drug_log2, drug_p)), digits = 3)
cat("\n=== (3) NAD pool (drug contrast) ===\n");            print(as.data.frame(nad %>% select(readout, drug_log2, drug_p)), digits = 3)
cat("\n=== (4) Glutathione redox (drug contrast) ===\n")
if (!is.null(redox_ratio)) print(as.data.frame(redox_ratio), digits = 3)
print(as.data.frame(redox_mem %>% select(readout, drug_log2, drug_p)), digits = 3)
cat("\n=== (5) SUMMARY ===\n");                             print(as.data.frame(dissociation), digits = 3)

## ─── figure: ATP/ADP panel + representative TCA, NAD, redox panels ────────
## Brackets: Healthy-EAM (disease), EAM-Metformin (drug). Stars come from the
## same tests as the tables: ATP/ADP and GSH/GSSG from the linear-ratio t-test,
## citrate and NAD+ from the log-scale t-test.
pz <- function(v, g1, g2) t.test(v[grp == g1], v[grp == g2])$p.value   # Welch p

NADv <- ln_vals("nicotinamide adenine dinucleotide (NAD+)")
CITv <- ln_vals("citrate")
panels <- list(
  list(lab = "ATP/ADP ratio", disp = ATP / ADP, test = ATP / ADP),
  list(lab = "TCA: citrate",  disp = exp(CITv) / mean(exp(CITv), na.rm = TRUE), test = CITv),
  list(lab = "NAD+",          disp = exp(NADv) / mean(exp(NADv), na.rm = TRUE), test = NADv),
  if (!is.null(GSH) && !is.null(GSSG))
    list(lab = "GSH/GSSG", disp = GSH / GSSG, test = GSH / GSSG)
)
panels <- panels[!sapply(panels, is.null)]
plev   <- sapply(panels, `[[`, "lab")

mk  <- function(v, l) tibble(panel = l, group = grp, value = v)
dfp <- bind_rows(lapply(panels, function(P) mk(P$disp, P$lab))) %>% filter(!is.na(group))
dfp$panel <- factor(dfp$panel, levels = plev)
dfp$group <- factor(dfp$group, levels = c("Healthy", "EAM", "Metformin"),
                    labels = c("Healthy", "EAM", "EAM +\nMetformin"))
mn <- dfp %>% group_by(panel, group) %>% summarise(m = mean(value), .groups = "drop")

rng <- dfp %>% group_by(panel) %>%
  summarise(ymax = max(value), ymin = min(value), .groups = "drop") %>% mutate(yr = ymax - ymin)
brk <- map_dfr(panels, function(P) {
  pr  <- rng[rng$panel == P$lab, ]
  dis <- pz(P$test, "EAM", "Healthy"); drg <- pz(P$test, "Metformin", "EAM")
  tibble(panel = factor(P$lab, levels = plev), x = c(1, 2), xend = c(2, 3),
         y = c(pr$ymax + 0.12 * pr$yr, pr$ymax + 0.30 * pr$yr),
         lab = c(star(dis), star(drg)), sig = c(dis < 0.05, drg < 0.05), yr = pr$yr)
}) %>% mutate(xmid = (x + xend) / 2, ylab = y + 0.05 * yr, tick = y - 0.03 * yr)
expand_df <- brk %>% group_by(panel) %>% summarise(y = max(ylab) + 0.06 * max(yr), .groups = "drop")

p <- ggplot(dfp, aes(group, value)) +
  geom_boxplot(aes(fill = group), width = 0.55, alpha = 0.4, outlier.shape = NA) +
  geom_line(data = mn, aes(group, m, group = 1), color = "grey40", linewidth = 0.6) +
  geom_point(data = mn, aes(group, m), shape = 18, size = 2.6, color = "grey20") +
  geom_jitter(aes(color = group), width = 0.11, size = 2.3, alpha = 0.9) +
  geom_segment(data = brk, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
               color = "grey25", linewidth = 0.5) +
  geom_segment(data = brk, aes(x = x, xend = x, y = y, yend = tick), inherit.aes = FALSE,
               color = "grey25", linewidth = 0.5) +
  geom_segment(data = brk, aes(x = xend, xend = xend, y = y, yend = tick), inherit.aes = FALSE,
               color = "grey25", linewidth = 0.5) +
  geom_text(data = brk, aes(x = xmid, y = ylab, label = lab), inherit.aes = FALSE,
            size = ifelse(brk$sig, 5, 3.2), fontface = ifelse(brk$sig, "bold", "plain"),
            color = ifelse(brk$sig, "black", "grey45")) +
  geom_blank(data = expand_df, aes(x = 1, y = y)) +
  facet_wrap(~panel, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = GROUP_COLS, guide = "none") +
  scale_color_manual(values = GROUP_COLS, guide = "none") +
  labs(title = "Dissociation: metformin raises ATP/ADP while TCA, NAD and redox stay flat",
       subtitle = paste("Positive phosphorylation-potential signal atop unchanged catabolic/redox arms.",
                        "Brackets: Healthy-EAM = disease, EAM-Metformin = drug.",
                        "*** p<0.001 ** p<0.01 * p<0.05 ns = not significant",
                        "(diamonds = means; points = animals, n=6/group; flat panels mean-scaled for display)",
                        sep = "\n"),
       x = NULL, y = "Relative value") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12), strip.text = element_text(face = "bold"),
        plot.subtitle = element_text(size = 7.8), panel.grid.major.x = element_blank())
ggsave(out("Dissociation_heart.pdf"), p, width = 11, height = 4.2)

cat("\n05_metabolomics_heart_energetics.R complete. Outputs in", METAB_OUT, "\n")
