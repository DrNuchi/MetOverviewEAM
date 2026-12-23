## ============================================================
##  metabolomics_utils.R — shared loader and helpers for the
##  Metabolon data (script 05)
## ============================================================

rd <- function(f) read.csv(file.path(METAB_DIR, f), check.names = FALSE,
                           na.strings = c("NA", "N/A", ""))

## Load one tissue. suffix = "H" for heart.
## Returns list(Mln = features x samples matrix (natural log),
##              grp = group factor aligned to columns, chem = annotation)
load_metabolon <- function(suffix = "") {
  meta   <- rd(paste0("metadata", suffix, ".csv"))
  logdat <- rd(paste0("logtransformed", suffix, ".csv"))
  chem   <- rd(paste0("chemicalannotation", suffix, ".csv")) %>%
    mutate(feature = as.character(CHEM_ID))

  meta$condition <- factor(unname(METAB_GROUPS[tolower(trimws(meta$GROUP_NAME))]),
                           levels = c("Healthy", "EAM", "Metformin"))

  fc  <- setdiff(colnames(logdat), c("PARENT_SAMPLE_NAME", "GROUP_NAME"))
  Mln <- t(matrix(as.numeric(as.matrix(logdat[, fc])), nrow = nrow(logdat),
                  dimnames = list(logdat$PARENT_SAMPLE_NAME, fc)))   # NATURAL LOG
  meta <- meta[match(colnames(Mln), meta$PARENT_SAMPLE_NAME), ]
  grp  <- meta$condition
  cat("Group sizes:\n"); print(table(grp, useNA = "always"))

  list(Mln = Mln, grp = grp, chem = chem)
}

## Name lookups (use the global Mln / chem set by each script)
name2id  <- function(nm) chem$feature[match(tolower(nm), tolower(chem$CHEMICAL_NAME))]
ln_vals  <- function(nm) {
  i <- name2id(nm)
  if (is.na(i) || !(i %in% rownames(Mln))) { message("MISSING: ", nm); return(NULL) }
  Mln[i, ]
}
lin_vals <- function(nm) { v <- ln_vals(nm); if (is.null(v)) NULL else exp(v) }

## List annotated names matching a regex (to check exact Metabolon names)
list_names <- function(pattern) {
  sort(chem$CHEMICAL_NAME[grepl(pattern, chem$CHEMICAL_NAME, ignore.case = TRUE) &
                            !is.na(chem$CHEMICAL_NAME)])
}

## Significance stars
star <- function(p) ifelse(is.na(p), "ns",
                           ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                                                           ifelse(p < 0.05, "*", "ns"))))

GROUP_COLS <- c("Healthy" = "#2BB5A0", "EAM" = "#8C84E8", "EAM +\nMetformin" = "#E8736A")
