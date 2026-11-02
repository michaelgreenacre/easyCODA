summary.STEPR <- function(object, ...) {
  cat("\n==================================================\n")
  cat("FORWARD STEPWISE GLM LOG-RATIO SELECTION (STEPR)\n")
  cat("==================================================\n\n")
  
  cat("Selected Predictor Log-Ratios in Order:\n")
  for(i in seq_along(object$names)) {
    cat(sprintf("  Step %d: %s\n", i, object$names[i]))
  }
  cat("\n")
  
  cat("Model Selection Fit History:\n")
  history_table <- data.frame(
    Deviance   = object$deviance,
    `-2LogLik` = object$logLik,
    AIC        = object$AIC,
    BIC        = object$BIC,
    Bonferroni = object$Bonferroni,
    check.names = FALSE
  )
  rownames(history_table) <- paste("Step", seq_along(object$names))
  print(round(history_table, 4))
  
  cat("\n--------------------------------------------------\n")
  cat(sprintf("Null Deviance: %8.4f  |  Final Deviance: %8.4f\n", 
              object$null.deviance, object$deviance[length(object$deviance)]))
  cat("==================================================\n")
  
  invisible(object) # Returns the data silently so it doesn't flood the screen twice
}
