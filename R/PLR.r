PLR <- function(data, ordering = 1:ncol(data), weight = FALSE, stats = FALSE) {
  # Computes all pairwise logratios (PLRs)
  # ordering = a permutation of the columns, by default the original ordering
  # weight   = FALSE (default, unweighted analysis)
  #          = TRUE (weighted by part averages / column means)
  #          = (vector of prespecified positive weights)
  # stats    = TRUE (compute sample-weighted means, variances and total variance)
  #          = FALSE (no statistics output)
  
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

  # 2. FIXED: ROBUST PERMUTATION PERMISSION CHECK
  # Uses setequal() and length matching to safely validate permutations regardless of their layout order
  if (length(ordering) != n_cols || !setequal(1:n_cols, ordering)) {
     stop("ordering is not a permutation of the columns of data matrix")
  }
  
  # Re-order the closed data and part weights simultaneously based on the requested permutation
  data_closed <- data_closed[, ordering, drop = FALSE]
  weights     <- weights[ordering]

  # 3. HIGH-PERFORMANCE COMBINATORIAL MATRIX CONSTRUCTION
  # Get all pairwise column index combinations (rows represent numerator/denominator pairs)
  idx_matrix <- combn(n_cols, 2)
  n_pairs    <- ncol(idx_matrix)
  
  # Vectorized pair log-ratio evaluation bypasses slow for() loops entirely
  lr <- log(data_closed[, idx_matrix[1, ], drop = FALSE]) - log(data_closed[, idx_matrix[2, ], drop = FALSE])
  
  # Generate pairwise element names and product weights cleanly in a vectorized block
  pair_names <- paste(colnames(data_closed)[idx_matrix[1, ]], colnames(data_closed)[idx_matrix[2, ]], sep = "/")
  lr.weights <- weights[idx_matrix[1, ]] * weights[idx_matrix[2, ]]
  
  # Set properties simultaneously to maximize performance layout
  colnames(lr) <- pair_names
  names(lr.weights) <- pair_names
  
  if (is.null(rownames(data_closed))) {
    rownames(lr) <- 1:n_rows
  } else {
    rownames(lr) <- rownames(data_closed)
  }

  # 4. PACKAGE BASELINE OUTPUT OBJECT LIST
  out <- list(
    LR         = lr, 
    LR.wt      = lr.weights, 
    ordering   = ordering,
    part.names = colnames(data_closed), 
    part.wt    = weights
  )
  
  # 5. DYNAMIC WEIGHTED STATS COMPUTATION (Matches your LR.VAR architecture)
  if (stats) {
    # Default row weights are equal and sum to 1
    row_wt <- rep(1 / n_rows, n_rows)
    
    # Compute row-weighted column means
    means <- colSums(sweep(lr, 1, row_wt, "*"))
    
    # Center the pairwise log-ratio matrix around row-weighted means
    lr_centered <- sweep(lr, 2, means, "-")
    
    # Compute row-weighted column variances
    vars <- colSums(sweep(lr_centered^2, 1, row_wt, "*"))
    
    # Compute total variance incorporating the raw, un-normalized product weights
    totvar <- sum(vars * lr.weights)
    
    names(means) <- pair_names
    names(vars)  <- pair_names
    
    out$means  <- means
    out$vars   <- vars
    out$totvar <- totvar
  }
  
  return(out)
}
