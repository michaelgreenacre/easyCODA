ALR <- function(data, denom = ncol(data), weight = FALSE, stats = FALSE) {
  # Computes additive logratios (ALRs)
  # denom  = reference part (default, last part)
  # weight = FALSE (default, unweighted analysis)
  #        = TRUE (weighted by part averages / column means)
  #        = (vector of prespecified positive weights)
  # stats  = TRUE (compute sample-weighted means, variances and total variance)
  #        = FALSE (no statistics output) 
  
  message("Note that the new version of easyCODA uses weight = FALSE as a default")
  
  # Ensure data structure is a matrix
  data_mat <- as.matrix(data)
  if (any(data_mat == 0, na.rm = TRUE)) stop("Error: some data values are zero")
  
  # Closure operation: Normalize rows to sum to 1
  data_closed <- data_mat / rowSums(data_mat)
  n_cols <- ncol(data_closed)

  # 1. VALIDATE AND ASSIGN PART WEIGHTS STRICTLY
  if (is.logical(weight) && length(weight) == 1) {
    if (weight == FALSE) {
      weights <- rep(1 / n_cols, n_cols)
    } else {
      weights <- colMeans(data_closed)
    }
  } else if (is.numeric(weight)) {
    if (length(weight) != n_cols) {
      stop("Error: Number of specified weights must equal the number of columns in the data")
    }
    if (any(weight <= 0)) {
      stop("Error: some weights zero or negative")
    }
    if (abs(sum(weight) - 1) > 1e-7) {
      warning("Sum of weights not exactly 1, but they have been rescaled.")
    }
    weights <- weight / sum(weight)
  } else {
    stop("Argument 'weight' must be FALSE (default), TRUE, or a numeric vector of positive values.")
  }

  # 2. COMPUTE ALR MATRIX TRANSFORMATION
  log_data <- log(data_closed)
  alr <- sweep(log_data[, -denom, drop = FALSE], 1, log_data[, denom], "-")
  
  # Handle Name Overlays safely
  if (is.null(rownames(data_closed))) {
    rownames(alr) <- 1:nrow(data_closed)
  } else {
    rownames(alr) <- rownames(data_closed)
  }
  colnames(alr) <- paste(colnames(data_closed)[-denom], colnames(data_closed)[denom], sep = "/")
  
  # 3. SET ALR LOGRATIO COLUMN WEIGHT VECTOR
  # FIXED: Removed re-normalization. Restored raw product definitions.
  if (is.logical(weight) && length(weight) == 1 && weight == FALSE) {
    alr.weights <- rep(1 / n_cols, n_cols)[-denom] * rep(1 / n_cols, n_cols)[denom]
  } else {
    alr.weights <- weights[-denom] * weights[denom]
  }
  names(alr.weights) <- colnames(alr)
  
  # 4. PACKAGE OUTPUT AND COMPUTE WEIGHT-STANDARDIZED STATS
  out <- list(
    LR         = alr, 
    LR.wt      = alr.weights, 
    denom      = denom, 
    part.names = colnames(data_closed), 
    part.wt    = weights
  )
  
  if (stats) {
    n_rows <- nrow(alr)
    row_wt <- rep(1 / n_rows, n_rows)
    
    # Compute row-weighted column means
    means <- colSums(sweep(alr, 1, row_wt, "*"))
    
    # Center around row-weighted means
    alr_centered <- sweep(alr, 2, means, "-")
    
    # Compute row-weighted variances
    vars <- colSums(sweep(alr_centered^2, 1, row_wt, "*"))
    
    # Compute total variance using the raw product weights
    totvar <- sum(vars * alr.weights)
    
    names(means) <- colnames(alr)
    names(vars)  <- colnames(alr)
    
    out$means  <- means
    out$vars   <- vars
    out$totvar <- totvar
  }
  
  return(out)
}
