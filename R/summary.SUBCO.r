summary.SUBCO <- function(object, ...) {
  
  cat("\n=========================================\n")
  cat("SUBCOMPOSITION COHERENCE ANALYSIS SUMMARY\n")
  cat("=========================================\n\n")
  
  # Print the original call context
  if (!is.null(object$call)) {
    cat("Call:\n")
    print(object$call)
    cat("\n")
  }
  
  cat(sprintf("Number of tested subcompositions: %d\n", object$nsub))
  cat(sprintf("Proportion of parts sampled:      %s\n\n", format(object$propsub)))
  
  cat("Coherence Metrics (with 95% Reference Intervals):\n")
  cat("-------------------------------------------------------------------\n")
  cat(sprintf("%-30s | %6s | %6s | [%6s, %6s]\n", 
              "Metric Descriptor", "Mean", "Median", "2.5%", "97.5%"))
  cat("-------------------------------------------------------------------\n")
  
  # Helper function to compute statistics and print a formatted row
  print_metric_row <- function(vector, label) {
    if (is.null(vector) || all(is.na(vector))) return(invisible(NULL))
    
    m_val   <- mean(vector, na.rm = TRUE)
    med_val <- median(vector, na.rm = TRUE)
    quants  <- quantile(vector, probs = c(0.025, 0.975), na.rm = TRUE)
    
    cat(sprintf("%-30s | %6.4f | %6.4f | [%6.4f, %6.4f]\n", 
                label, m_val, med_val, quants[1], quants[2]))
  }
  
  # Execute the report rows sequentially for available metrics
  print_metric_row(object$procrustes.pro,   "Procrustes Correlation")
  print_metric_row(object$procrustes.chi,   "Procrustes Corr (Chi-scaled)")
  print_metric_row(object$concord.dist.pro, "Distance Concordance")
  print_metric_row(object$concord.dist.chi, "Distance Concordance (Chi)")
  print_metric_row(object$concord.cor,      "Correlation Concordance")
  print_metric_row(object$concord.cov.pro, "Covariance Concordance")
  print_metric_row(object$concord.cov.chi, "Covariance Concordance")
  
  cat("-------------------------------------------------------------------\n")
  cat("Note: Intervals contain exactly 95% of the sampled subcompositions.\n")
  cat("===================================================================\n")
  
  invisible(object) # Quiet return to prevent console flooding
}
