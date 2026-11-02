summary.FINDALR <- function(object, top = 5, ...) {
  
  cat("\n======================================================\n")
  cat("OPTIMAL ALR DENOMINATOR CHOICE SUMMARY\n")
  cat("======================================================\n\n")
  
  # Print the original call context
  if (!is.null(object$call)) {
    cat("Call:\n")
    print(object$call)
    cat("\n")
  }
  
  cat(sprintf("Total Log-Ratio System Inertia: %8.5f\n\n", object$totvar))
  
  # 1. IDENTIFY EXPLICIT RECOMMENDATIONS
  # Extract names directly from the vector attributes to ensure floating-point immunity
  best_pro_name <- names(object$procrust.cor)[which.max(object$procrust.cor)]
  best_var_name <- names(object$var.log)[which.min(object$var.log)]
  
  cat("Optimal References:\n")
  cat(sprintf("  -> Best geometric fit (Max Procrustes):   %s (%6.4f)\n", 
              paste(best_pro_name, collapse = ", "), object$procrust.max))
  cat(sprintf("  -> Most stable reference (Min Log Var):    %s (%6.4f)\n\n", 
              paste(best_var_name, collapse = ", "), object$var.min))
  
  # Limit the print count if the number of parts is small
  n_parts <- length(object$part.names)
  display_count <- min(top, n_parts)
  
  # 2. RENDER THE TOP GEOMETRIC ALIGNMENTS Table
  cat(sprintf("Top %d Denominators by Geometric Fit (Max Procrustes):\n", display_count))
  cat("------------------------------------------------------\n")
  sorted_pro_idx <- order(object$procrust.cor, decreasing = TRUE)[1:display_count]
  
  pro_table <- data.frame(
    `Procrustes Cor (t0)` = object$procrust.cor[sorted_pro_idx],
    `Log-Variance Rank`   = match(sorted_pro_idx, order(object$var.log)),
    check.names = FALSE
  )
  rownames(pro_table) <- object$part.names[sorted_pro_idx]
  print(round(pro_table, 4))
  cat("\n")
  
  # 3. RENDER THE MOST STABLE REFERENCE CONFIGURATIONS Table
  cat(sprintf("Top %d Denominators by Stability (Min Log-Variance):\n", display_count))
  cat("------------------------------------------------------\n")
  sorted_var_idx <- order(object$var.log, decreasing = FALSE)[1:display_count]
  
  var_table <- data.frame(
    `Log-Variance`       = object$var.log[sorted_var_idx],
    `Procrustes Rank`    = match(sorted_var_idx, order(object$procrust.cor, decreasing = TRUE)),
    check.names = FALSE
  )
  rownames(var_table) <- object$part.names[sorted_var_idx]
  print(round(var_table, 4))
  
  cat("======================================================\n")
  invisible(object)
}
