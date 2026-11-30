FINDALR <- function(data, weight = FALSE) { 
  # Identifies the optimal ALR denominator that closest matches the full LRA geometry
  # data   = compositional data matrix or data frame
  # weight = FALSE (default, unweighted geometry analysis)
  #        = TRUE (weighted geometry using column means)
  
  # 1. PRELIMINARIES AND DEFENSIVE DEPENDENCY CHECKS
  if (!requireNamespace("vegan", quietly = TRUE)) {
    stop("The 'vegan' package must be installed and loaded to access the 'protest' function.")
  }
  
  # Ensure the data is a clean, matrix composition closed to sum to 1
  data_mat <- as.matrix(data)
  if (any(data_mat == 0, na.rm = TRUE)) stop("Zero values in matrix data are not allowed.")
  data_closed <- data_mat / rowSums(data_mat)
  
  n_rows <- nrow(data_closed)
  n_cols <- ncol(data_closed)

  # 2. COMPUTE THE BENCHMARK FULL LOG-RATIO GEOMETRY
  data.lra <- LRA(data_closed, nd = min(nrow(data_closed), ncol(data_closed))-1, weight = weight)
  data.lra.rpc <- data.lra$rowpcoord 
  totvar <- sum(data.lra$sv^2)
  
  # 3. CANONICAL SEARCH LOOP ACROSS ALL REF DENOMINATORS
  procrust.cor <- rep(0, n_cols)
  names(procrust.cor) <- colnames(data_closed)
  
  # Pre-calculate log data to save processing loop overhead
  log_data_all <- log(data_closed)
  
  for (j in 1:n_cols) {
    alr_obj <- suppressMessages(ALR(data_closed, denom = j, weight = weight, stats = FALSE))
    alr_mat <- alr_obj$LR
    
    # Center the ALR matrix columns efficiently using colMeans
    alr_centered <- sweep(alr_mat, 2, colMeans(alr_mat), "-")
    
    # Run high-performance SVD matching your standardized package geometry
    if (!weight) {
      # Unweighted case: Uniform row weight allocation (1/n) scaling
      Z <- sqrt(1 / n_rows) * alr_centered
      alr.svd <- svd(Z)
      
      # Derive Principal Coordinates safely
      alr.rpc <- sqrt(n_rows) * alr.svd$u %*% diag(alr.svd$d, nrow = length(alr.svd$d))
    } else {
      # Weighted case: Cross-multiply by part margins relative to denominator
      c_means <- colMeans(data_closed)
      cc <- c_means * c_means[j]
      cc_active <- cc[-j]
      
      # Perform weighted matrix scaling
      Z <- sqrt(1 / n_rows) * alr_centered %*% diag(sqrt(cc_active), nrow = length(cc_active))
      alr.svd <- svd(Z)
      alr.rpc <- sqrt(n_rows) * alr.svd$u %*% diag(alr.svd$d, nrow = length(alr.svd$d))
    }
    
    # Safe dimension boundary slicing for the Procrustes correlation
    max_dim <- min(ncol(alr.rpc), ncol(data.lra.rpc))
    
    # Mute vegan's internal console text generation chatter safely
    procrust.cor[j] <- suppressWarnings(suppressMessages(
      vegan::protest(alr.rpc[, 1:max_dim, drop = FALSE], 
                     data.lra.rpc[, 1:max_dim, drop = FALSE], 
                     permutations = 0)$t0
    ))
  }

  # 4. COMPUTE LOG-TRANSFORMED UNIVARIATE VARIANCE PROFILES
  # Uses population variance (divided by n) to stay consistent with your package geometry
  log_data_centered <- sweep(log_data_all, 2, colMeans(log_data_all), "-")
  var.log <- colSums(log_data_centered^2) / n_rows
  names(var.log) <- colnames(data_closed)

  # 5. ISOLATE CRITICAL BENCHMARK EXTRACTIONS
  procrust.max <- max(procrust.cor)
  procrust.ref <- which(procrust.cor == procrust.max)
 
  var.min <- min(var.log)
  var.ref <- which(var.log == var.min)
  
  # Package the output list payload
  out <- list(
    totvar       = totvar, 
    procrust.cor = procrust.cor, 
    procrust.max = procrust.max, 
    procrust.ref = procrust.ref,
    var.log      = var.log, 
    var.min      = var.min, 
    var.ref      = var.ref,
    part.names   = colnames(data_closed),
    call         = match.call()
  )
  
  class(out) <- "FINDALR"
  return(out)
}
