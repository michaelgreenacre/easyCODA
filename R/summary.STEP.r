#' Summary for Stepwise Ordination/Procrustes Selection
#' @noRd
summary.STEP <- function(object, ...) {
  # Build a data frame tracking cumulative R2 and Procrustes correlation changes
  history_table <- data.frame(
    `Cumulative R2` = object$R2max,
    `Procrustes Cor (t0)` = object$pro.cor,
    check.names = FALSE
  )
  rownames(history_table) <- paste("Step", seq_along(object$names))
  
  out <- list(
    names         = object$names,
    history       = history_table,
    totvar        = object$totvar
  )
  
  class(out) <- "summary.STEP"
  return(out)
}

