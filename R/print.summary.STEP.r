#' Print method for summary.STEP
#' @noRd
print.summary.STEP <- function(x, ...) {
  cat("\n==========================================\n")
  cat("FORWARD STEPWISE LOGRATIO SELECTION (STEP)\n")
  cat("==========================================\n\n")
  
  cat("Total Log-Ratio Target Variance (Inertia): ", round(x$totvar, 5), "\n\n")
  
  cat("Selected Log-Ratios in Order:\n")
  for(i in seq_along(x$names)) {
    cat(sprintf("  Step %d: %s\n", i, x$names[i]))
  }
  cat("\n")
  
  cat("Stepwise Variance Explanation History:\n")
  print(round(x$history, 4))
  cat("=========================================\n")
  invisible(x)
}
