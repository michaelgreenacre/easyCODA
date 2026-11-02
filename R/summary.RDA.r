summary.RDA <- function(object, nd = 2, head_rows = 6, ...) {
  
  # Ensure nd does not exceed the calculated max active dimensions
  nd <- min(nd, object$nd)
  
  # Extract inertia/variance components
  total_variance  <- object$tot.inertia
  constr_variance <- object$constr.inert
  unco_variance   <- object$unco.inert
  
  # Calculate cumulative variance explained by each constrained axis
  axis_eigenvalues <- object$sv[1:object$nd]^2
  axis_pct         <- (axis_eigenvalues / total_variance) * 100
  axis_cum_pct     <- cumsum(axis_pct)
  
  # Build a neat data frame for the individual axis summaries
  axis_summary <- data.frame(
    Eigenvalue = axis_eigenvalues[1:nd],
    `Proportion Explained (%)` = axis_pct[1:nd],
    `Cumulative (%)` = axis_cum_pct[1:nd],
    check.names = FALSE
  )
  rownames(axis_summary) <- paste("RDA", 1:nd)
  
  # Gather coordinate slices
  row_scores    <- object$rowcoord[, 1:nd, drop = FALSE]
  row_scores_wa <- if (!is.null(object$rowcoord_wa)) object$rowcoord_wa[, 1:nd, drop = FALSE] else NULL
  col_scores    <- object$colcoord[, 1:nd, drop = FALSE]
  cov_scores    <- object$covcoord[, 1:nd, drop = FALSE]
  
  # --- CONSOLE PRINTING BLOCKS ---
  cat("\n======================================================\n")
  cat("REDUNDANCY ANALYSIS (RDA) SUMMARY\n")
  cat("======================================================\n\n")
  
  # 1. Print Original Code Execution Context
  if (!is.null(object$call)) {
    cat("Call:\n")
    print(object$call)
    cat("\n")
  }
  
  # 2. Print Inertia / Variance Breakdown Partitioning
  cat("Inertia Partitioning:\n")
  cat(sprintf("  Total Variance:          %8.4f (100.00%%)\n", total_variance))
  cat(sprintf("  Constrained Variance:    %8.4f (%6.2f%%)\n", constr_variance, (constr_variance / total_variance) * 100))
  cat(sprintf("  Unconstrained Residuals: %8.4f (%6.2f%%)\n", unco_variance, (unco_variance / total_variance) * 100))
  cat("\n")
  
  # 3. Print R-squared Fit Statistics
  cat("Model Fit Statistics:\n")
  cat(sprintf("  R-squared:               %8.4f\n", object$r.squared))
  if (!is.na(object$adj.r.squared)) {
    cat(sprintf("  Adjusted R-squared:      %8.4f\n", object$adj.r.squared))
  } else {
    cat("  Adjusted R-squared:      Not computed\n")
  }
  cat("\n")
  
  # 4. Print Constrained Ordination Axis Table
  cat("Constrained Axes Decomposition:\n")
  print(round(axis_summary, 4))
  cat("\n")
  
  # Internal helper to print matrix data headers safely
  print_head <- function(mat, label) {
    cat(paste(label, "(First entries):\n"))
    nr <- nrow(mat)
    if (nr <= head_rows) {
      print(round(mat, 4))
    } else {
      print(round(mat[1:head_rows, , drop = FALSE], 4))
      cat(sprintf("... [%d rows omitted]\n", nr - head_rows))
    }
    cat("\n")
  }
  
  # 5. Print Coordinate Snapshots
  if (!is.null(cov_scores))    print_head(cov_scores, "Covariate Structural Directions")
  if (!is.null(col_scores))    print_head(col_scores, "Column Feature Coordinates")
  if (!is.null(row_scores))    print_head(row_scores, "Row Target Constrained Coordinates (LC Scores)")
  if (!is.null(row_scores_wa)) print_head(row_scores_wa, "Row True Sample Spread Coordinates (WA Scores)")
  
  cat("======================================================\n")
  
  invisible(object) # Returns data silently without double printing
}
