LRA <- function(data, nd = 2, weight = FALSE, suprow = NA, row.wt = NA, 
                amalg = NA, supamalg = FALSE) {

  message("Note that the default weight option for easyCODA is now weight = \"FALSE\"")
  message("For weights equal to part averages, use weight = \"TRUE\"")
  message("For user-provided weights, use weight = c(positive weights)") 

  if (!is.matrix(data)) {
    stop("For LRA function, data must be a matrix, not a list or data frame")
  } 

  # Insulate the parameter token to prevent function clashes
  weight_param <- weight

  # 1. HANDLE AMALGAMATIONS CLEANLY
  has_amalg <- !any(is.na(amalg))
  supcol <- NA
  
  if (has_amalg) {
    if (!is.list(amalg)) stop("amalg must be a list of column indices or names")
    
    foo <- data
    for (a in seq_along(amalg)) {
      if (length(amalg[[a]]) <= 1) stop("Amalgamations must have more than 1 part")
      amalg_sum <- rowSums(data[, amalg[[a]], drop = FALSE])
      foo <- cbind(foo, amalg_sum)
    }
    
    amalg_names <- names(amalg)
    if (is.null(amalg_names)) amalg_names <- paste0("Amalg", seq_along(amalg))
    colnames(foo)[(ncol(foo) - length(amalg) + 1):ncol(foo)] <- amalg_names
    
    subparts <- unlist(amalg)
    if (!supamalg) {
      supcol <- subparts 
    } else {
      supcol <- (ncol(foo) - length(amalg) + 1):ncol(foo)
    }
    data <- foo
  }

  # 2. VALIDATE MATRIX VALUES
  if (any(data == 0, na.rm = TRUE)) {
    stop("There are data zeros in the matrix -- replace with positive values")
  }
  if (any(data < 0, na.rm = TRUE)) {
    stop("There are negative values in the matrix -- this is not allowed for logratio analysis")
  }

  # 3. MATCH ORIGINAL PROPORTIONS AND ACTIVE MATRIX SLICING EXACTLY
  data <- as.matrix(data)
  P    <- data / sum(data)
  Psup <- P
  
  has_suprow <- !any(is.na(suprow))
  has_supcol <- !any(is.na(supcol))
  
  if (has_suprow) { Psup <- Psup[-suprow, , drop = FALSE] ; Psup <- Psup / sum(Psup) }
  if (has_supcol) { Psup <- Psup[, -supcol, drop = FALSE] ; Psup <- Psup / sum(Psup) }
  
  n_rows_active <- nrow(Psup)
  n_cols_active <- ncol(Psup)

  # Composition profile warning
  rowsums <- rowSums(Psup)
  if ((diff(range(rowsums)) / min(rowsums)) > 0.01) {
    message("Warning: The row sums of this matrix are not constant, so this may not be a compositional data matrix")
    message("         Nevertheless, the method is still valid and continues since all the data values are positive")
  }

  # 4. ROW AND COLUMN WEIGHT PROFILES (Fixed for non-clashing local tokens)
  rmact <- rowSums(Psup)
  cmact <- colSums(Psup)
  
  if (is.logical(weight_param) && length(weight_param) == 1 && weight_param == FALSE) {
    cmact <- rep(1 / n_cols_active, n_cols_active)
  } else if (is.numeric(weight_param)) {
    if (length(weight_param) != ncol(data)) stop("Number of specified column weights not equal to number of columns of data")
    if (sum(weight_param <= 0) > 1) stop("Column weights have to be all positive")
    cmact <- weight_param / sum(weight_param)
  } else if (is.logical(weight_param) && length(weight_param) == 1 && weight_param == TRUE) {
    cmact <- colSums(Psup)
  }
  
  if (!any(is.na(row.wt))) {
    if (length(row.wt) != n_rows_active) {
      stop("Number of specified row weights not equal to number of active rows of data")
    }
    if (sum(row.wt <= 0) > 0) stop("Row weights have to be all positive")
    rmact <- row.wt / sum(row.wt)
  }

  # 5. CORE LOG-RATIO TRANSFORM AND SEQUENTIAL DOUBLE-CENTERING
  Y <- as.matrix(log(Psup))
  
  # Step A: Column effect centering
  mc <- as.vector(t(Y) %*% as.vector(rmact))
  Y  <- sweep(Y, 2, mc, "-") 
  
  # Step B: Row effect centering from updated Y matrix
  mr <- as.vector(Y %*% as.vector(cmact))
  Y  <- sweep(Y, 1, mr, "-")
  
  # Perform weighted scaling using sweep
  Z <- sweep(Y, 1, sqrt(rmact), "*")
  Z <- sweep(Z, 2, sqrt(cmact), "*")
  
  svdZ <- svd(Z)
  
  # Compute rank constraints safely to prevent wide-matrix collapses
  tol <- 1e-9
  rank_Z <- sum(svdZ$d > tol)
  ndmax <- min(min(n_rows_active, n_cols_active), rank_Z)
  if(ndmax < 1) ndmax <- 1
  nd <- min(nd, ndmax)

  # Standard Coordinates (Using the strictly bounded rank dimensions)
  data.rsc <- sweep(svdZ$u[, 1:ndmax, drop = FALSE], 1, sqrt(rmact), "/")
  data.csc <- sweep(svdZ$v[, 1:ndmax, drop = FALSE], 1, sqrt(cmact), "/")

  # 6. ROBUST PROJECTIONS (FIXED: Replaced 'rm' and 'cm' with long local names)
  row_masses_all <- rep(0, nrow(data))
  col_masses_all <- rep(0, ncol(data))
  if (has_suprow) row_masses_all[-suprow] <- rmact else row_masses_all <- rmact
  if (has_supcol) col_masses_all[-supcol] <- cmact else col_masses_all <- cmact

  # Project Supplementary Rows
  if (has_suprow && !has_supcol) {
    Ysup <- as.matrix(log(P[suprow, , drop = FALSE]))
    Ysup <- sweep(Ysup, 2, mc, "-")
    mr_sup <- as.vector(Ysup %*% as.vector(cmact))
    Ysup <- sweep(Ysup, 1, mr_sup, "-")
    
    inv_d <- 1 / svdZ$d[1:ndmax]
    Ysup.rsc <- sweep(Ysup %*% sweep(svdZ$v[, 1:ndmax, drop = FALSE], 1, sqrt(cmact), "*"), 2, inv_d, "*")
    
    foo_rsc <- matrix(0, nrow = nrow(data), ncol = ndmax)
    foo_rsc[-suprow, ] <- data.rsc
    foo_rsc[suprow, ]  <- Ysup.rsc
    data.rsc <- foo_rsc
    
    row_masses_all[-suprow] <- rmact
    row_masses_all[suprow]  <- rowSums(P[suprow, , drop = FALSE]) / sum(P)
  }

  # Project Supplementary Columns
  if (!has_suprow && has_supcol) {
    Ysup <- t(as.matrix(log(P[, supcol, drop = FALSE])))
    Ysup <- sweep(Ysup, 2, mr, "-")
    mc_sup <- as.vector(Ysup %*% as.vector(rmact))
    Ysup <- sweep(Ysup, 1, mc_sup, "-")
    
    inv_d <- 1 / svdZ$d[1:ndmax]
    Ysup.csc <- sweep(Ysup %*% sweep(svdZ$u[, 1:ndmax, drop = FALSE], 1, sqrt(rmact), "*"), 2, inv_d, "*")
    
    foo_col <- matrix(0, nrow = ncol(data), ncol = ndmax)
    foo_col[-supcol, ] <- data.csc
    foo_col[supcol, ]  <- Ysup.csc
    data.csc <- foo_col
    
    col_masses_all[-supcol] <- cmact
    denom_sum <- if (has_amalg) sum(data[, -((ncol(data) - length(amalg) + 1):ncol(data)), drop = FALSE]) else sum(data)
    col_masses_all[supcol]  <- colSums(data[, supcol, drop = FALSE]) / denom_sum
  }

  # 7. FINAL COORDINATES AND QUALITY INERTIA METRICS
  data.rpc <- data.rsc %*% diag(svdZ$d[1:ndmax], nrow = ndmax)
  data.cpc <- data.csc %*% diag(svdZ$d[1:ndmax], nrow = ndmax)
  
  rowdist <- sqrt(rowSums(data.rpc^2))
  coldist <- sqrt(rowSums(data.cpc^2))
  rowinertia <- rowSums(sweep(data.rpc^2, 1, row_masses_all, "*"))
  colinertia <- rowSums(sweep(data.cpc^2, 1, col_masses_all, "*"))

  data.lra <- list(
    nd = nd,
    sv = svdZ$d[1:ndmax],
    rownames = rownames(data),
    colnames = colnames(data),
    rowmass = row_masses_all,
    colmass = col_masses_all,
    rowcoord = data.rsc[, 1:nd, drop = FALSE],
    colcoord = data.csc[, 1:nd, drop = FALSE],
    rowpcoord = data.rpc[, 1:nd, drop = FALSE],
    colpcoord = data.cpc[, 1:nd, drop = FALSE],
    rowdist = rowdist,
    coldist = coldist,
    rowinertia = rowinertia,
    colinertia = colinertia,
    rowsup = suprow,
    colsup = supcol,
    N = data,
    call = match.call()
  )
  
  class(data.lra) <- "LRA"
  return(data.lra)
}

