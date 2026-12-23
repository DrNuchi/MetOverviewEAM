## ============================================================
##  compat.R — compatibility shim for archived CellChat on recent R
## ------------------------------------------------------------
##  Some CellChat plotting functions (e.g. netVisual_diffInteraction,
##  netVisual_aggregate) still call base::is.R(), which is defunct in
##  R >= 4.4. This replaces it with a function returning TRUE for the
##  current session only. It changes no results.
## ============================================================
local({
  ok <- tryCatch({
    utils::assignInNamespace("is.R", function(...) TRUE, ns = "base")
    TRUE
  }, error = function(e) FALSE)
  if (!ok) message("compat.R: could not patch base::is.R (probably not needed).")
})
is.R <- function(...) TRUE
