CLR <- function(data, weight = FALSE, stats = FALSE) {
  # Computes centered logratios (CLRs) / weighted CLRs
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
  n_rows <- nrow(data_closed)
  n_cols <- ncol(data_closed)

  # 1. VALIDATE AND ASSIGN PART WEIGHTS STRICTLY (Prevents vector overwrite)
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

  # 2. COMPUTE WEIGHTED GEOMETRIC MEAN CENTERING
  log_data <- log(data_closed)
  
  # Replaced 'log(data) %*% diag(weights)' with a fast vector matrix multiplication
  # This calculates the weighted log-geometric mean for each row instantly
  row_geom_means <- as.vector(log_data %*% weights)
  
  # Centering step: Subtract the row geometric means from the log data
  clr <- sweep(log_data, 1, row_geom_means, "-")
  
  # Handle Name Overlays safely
  if (is.null(rownames(data_closed))) {
    rownames(clr) <- 1:n_rows
  } else {
    rownames(clr) <- rownames(data_closed)
  }
  colnames(clr) <- colnames(data_closed)
  
  # 3. SET CLR LOGRATIO COLUMN WEIGHT VECTOR
  # For CLR, the weights of each column are simply the part weights themselves
  clr.weights <- weights
  names(clr.weights) <- colnames(clr)
  
  # 4. PACKAGE BASELINE OUTPUT OBJECT LIST
  out <- list(
    LR         = clr, 
    LR.wt      = clr.weights, 
    part.names = colnames(data_closed), 
    part.wt    = weights
  )
  
  # 5. DYNAMIC WEIGHTED STATS COMPUTATION (Matches your LR.VAR architecture)
  if (stats) {
    # Default row weights are equal and sum to 1
    row_wt <- rep(1 / n_rows, n_rows)
    
    # Compute row-weighted column means
    means <- colSums(sweep(clr, 1, row_wt, "*"))
    
    # Center the CLR matrix around the row-weighted means
    clr_centered <- sweep(clr, 2, means, "-")
    
    # Compute row-weighted variances (squared deviations * row_wt)
    vars <- colSums(sweep(clr_centered^2, 1, row_wt, "*"))
    
    # Compute total variance incorporating the column part weights (clr.weights)
    totvar <- sum(vars * clr.weights)
    
    # Assign names for clean console printing
    names(means) <- colnames(clr)
    names(vars)  <- colnames(clr)
    
    out$means  <- means
    out$vars   <- vars
    out$totvar <- totvar
  }
  
  return(out)
}
