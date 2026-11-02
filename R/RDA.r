RDA <- function(data, cov=NA, nd = NA, weight = FALSE, suprow = NA,
                     row.wt = NA) {
  
  # 1. HANDLE POLYMORPHISM BEFORE COERCION
  if (is.list(data) && !is.data.frame(data)) {
    data.wt <- data$LR.wt
    X <- as.matrix(data$LR)
  } else {
    data.wt <- NULL
    X <- as.matrix(data)
  }
  
  # Validate covariate table presence
  if (all(is.na(cov))) {
    stop("A covariate matrix or data frame must be supplied for Redundancy Analysis (RDA).")
  }
  Z_raw <- as.matrix(cov)
  
  # 2. STRIP COVARIANTS ALONG WITH RESPONSE ROWS
  has_suprow <- !any(is.na(suprow))
  
  Xact <- X
  Zact <- Z_raw
  if (has_suprow) {
    Xact <- X[-suprow, , drop = FALSE]
    Zact <- Z_raw[-suprow, , drop = FALSE] # Crucial: Fixes row dimension mismatch
  }
  n_rows_active <- nrow(Xact)
  n_cols_active <- ncol(Xact)

  # 3. COLUMN WEIGHT VALIDATION (cm)
  if (is.logical(weight) && length(weight) == 1 && weight == FALSE) {
    cm <- rep(1 / n_cols_active, n_cols_active)
  } else if (is.logical(weight) && length(weight) == 1 && weight == TRUE) {
    if (is.null(data.wt)) stop("weight = TRUE but data is not a logratio list object containing weights")
    if (length(data.wt) != n_cols_active) stop("Length of list weights does not match matrix columns")
    if (any(data.wt <= 0)) stop("Weights in logratio object must all be positive")
    cm <- data.wt / sum(data.wt)
  } else if (is.numeric(weight)) {
    if (length(weight) != n_cols_active) stop("Number of specified column weights not equal to number of columns of active data")
    if (any(weight <= 0)) stop("Column weights have to be all positive") # Fixed loophole
    cm <- weight / sum(weight)
  } else {
    stop("Argument 'weight' must be FALSE, TRUE, or a numeric vector of positive values.")
  }

  # 4. ROW WEIGHT VALIDATION (rmact & rm_full)
  if (all(is.na(row.wt))) {
    rmact <- rep(1 / n_rows_active, n_rows_active)
  } else {
    if (length(row.wt) != nrow(X)) stop("Number of specified row weights not equal to number of total rows of data")
    if (any(row.wt <= 0)) stop("Row weights have to be all positive") # Fixed loophole
    
    active_row_wt <- if (has_suprow) row.wt[-suprow] else row.wt
    rmact <- active_row_wt / sum(active_row_wt)
  }
  
  # Track full length row weights mapping for final object architecture
  rm_full <- rep(0, nrow(X))
  if (has_suprow) rm_full[-suprow] <- rmact else rm_full <- rmact

  # 5. RESPONSE CENTERING & WEIGHTING
  Y <- Xact
  mc <- as.vector(t(Y) %*% as.vector(rmact))
  Y <- sweep(Y, 2, mc, "-")
  
  # Standardize metric matrix S
  S <- sweep(Y, 1, sqrt(rmact), "*")
  S <- sweep(S, 2, sqrt(cm), "*")

  # 6. STANDARDIZE COVARIATE MATRIX RELATIVE TO ROW WEIGHTS
  # Center Z using row weights
  Z_mean <- as.vector(t(Zact) %*% as.vector(rmact))
  Zact <- sweep(Zact, 2, Z_mean, "-")
  
  # Weighted variance scaling for Z
  # Avoids t(Z) %*% Dr %*% Z diag allocations
  wvar <- colSums(sweep(Zact^2, 1, rmact, "*"))
  if (any(wvar < 1e-12)) stop("One or more covariates have zero or near-zero variance.")
  Zact <- sweep(Zact, 2, sqrt(wvar), "/")

  # 7. INVERSE OF WEIGHTED CORRELATION MATRIX USING SVD
  R <- t(sweep(Zact, 1, rmact, "*")) %*% Zact
  R.svd <- svd(R)
  tol <- 1e-10
  k <- sum(R.svd$d > tol)
  if (k == 0) stop("The covariate matrix has no linear independent features.")
  
  invR <- R.svd$u[, 1:k, drop=FALSE] %*% sweep(t(R.svd$v[, 1:k, drop=FALSE]), 1, R.svd$d[1:k], "/")

  # 8. PROJECT RESPONSE MATRIX INTO CONSTRAINED SPACE
  # Projection Matrix component without sprawling large footprint allocations
  # Proj <- sqrt(Dr) %*% Z %*% invR %*% t(Z) %*% sqrt(Dr)
  sqrt_rm <- sqrt(rmact)
  Z_weighted <- sweep(Zact, 1, sqrt_rm, "*")
  A <- Z_weighted %*% invR %*% (t(Zact) %*% (sweep(S, 1, sqrt_rm, "*")))
  
  svdA <- svd(A)
  ndmax <- sum(svdA$d > tol)
  if (is.na(nd) || nd > ndmax) nd <- ndmax

  # 8b. CALCULATE INERTIA AND VARIANCE FRACTIONS (R2 & Adjusted R2)
  # Total inertia is the sum of squares of the centered, weighted matrix S
  tot_inertia <- sum(S^2)
  
  # Constrained inertia is the sum of squares of the projected matrix A 
  # (or equivalently, the sum of squared singular values of A)
  constrained_inertia <- sum(svdA$d^2)
  
  # Unconstrained residual inertia
  residual_inertia <- tot_inertia - constrained_inertia
  
  # Compute R-squared (variance percentage explained)
  r_squared <- constrained_inertia / tot_inertia
  
  # Apply Ezekiel's correction using active rows (n) and covariate rank (m = k)
  n <- n_rows_active
  m <- k
  
  if (n - m - 1 > 0) {
    adj_r_squared <- 1 - (1 - r_squared) * ((n - 1) / (n - m - 1))
  } else {
    adj_r_squared <- NA
    warning("Adjusted R-squared cannot be computed: degrees of freedom are zero or negative.")
  }
  
  # Proportions of variance
  pct_explained <- r_squared * 100
  pct_residual  <- (residual_inertia / tot_inertia) * 100

  # 9. COORDINATE PROFILING
  data.rsc <- sweep(svdA$u[, 1:ndmax, drop = FALSE], 1, sqrt_rm, "/")
  data.csc <- sweep(svdA$v[, 1:ndmax, drop = FALSE], 1, sqrt(cm), "/")
  data.rpc <- sweep(data.rsc, 2, svdA$d[1:ndmax], "*")
  data.cpc <- sweep(data.csc, 2, svdA$d[1:ndmax], "*")
  # Site scores as linear combinations of the response variables (WA Scores)
  # This scales your true observations against the optimized column loadings
  data.rsc_wa <- sweep(Y %*% sweep(svdA$v[, 1:nd, drop = FALSE], 1, sqrt(cm), "*"), 2, svdA$d[1:nd], "/")
  # Corresponding principal coordinates
  data.rpc_wa <- sweep(data.rsc_wa, 2, svdA$d[1:nd], "*")

  # 10. ROBUST SUPPLEMENTARY ROW PROJECTIONS
  if (has_suprow) {
    # Extract original raw passive rows cleanly
    Ysup <- X[suprow, , drop = FALSE]
    Ysup <- sweep(Ysup, 2, mc, "-")
    
    # Asymmetric centering project calculations
    mr_sup <- as.vector(Ysup %*% as.vector(cm))
    Ysup <- sweep(Ysup, 1, mr_sup, "-")
    
    inv_d <- 1 / svdA$d[1:ndmax]
    Ysup.rsc <- sweep(Ysup %*% sweep(svdA$v[, 1:ndmax, drop = FALSE], 1, sqrt(cm), "*"), 2, inv_d, "*")

    # Re-insert row configurations
    foo_rsc <- matrix(0, nrow = nrow(X), ncol = ndmax) 
    foo_rsc[-suprow, ] <- data.rsc
    foo_rsc[suprow, ]  <- Ysup.rsc 
    data.rsc <- foo_rsc
    
    # Track mass configurations allocation seamlessly
    rm_full[suprow] <- rowSums(X[suprow, , drop = FALSE]) / sum(X)
  }

  # 11. COVARIATE COORDINATES via Matrix Projection (Replaces slow lm loop)
  # Computes standard regression coefficients across the active data tracking space directly
  Z_scaled <- scale(Zact)
  cov.reg <- t(Z_scaled) %*% (sweep(data.rsc, 1, rmact, "*")) / (nrow(Zact) - 1)

  # 12. CLEAN OBJECT ASSEMBLY 
  data.rda <- list(
    nd            = nd,
    rowsup        = suprow,
    colsup        = NA,
    sv            = svdA$d[1:ndmax],
    rownames      = rownames(X),
    colnames      = colnames(X),
    rowmass       = rm_full,
    colmass       = cm,
    rowcoord      = data.rsc[, 1:nd, drop = FALSE],
    colcoord      = data.csc[, 1:nd, drop = FALSE],
    rowpcoord     = data.rpc[, 1:nd, drop = FALSE],
    colpcoord     = data.cpc[, 1:nd, drop = FALSE],
    rowcoord_wa   = data.rsc_wa,
    rowpcoord_wa  = data.rpc_wa,
    covcoord      = cov.reg[, 1:nd, drop = FALSE],
    covnames      = colnames(Z_raw),
    rowdist       = sqrt(rowSums(data.rpc^2)),
    coldist       = sqrt(rowSums(data.cpc^2)),
    rowinertia    = rowSums(sweep(data.rpc^2, 1, rm_full, "*")),
    colinertia    = rowSums(sweep(data.cpc^2, 1, cm, "*")),
    tot.inertia   = tot_inertia,
    con.inertia   = constrained_inertia,
    uncon.inertia = residual_inertia,
    r.squared     = r_squared,
    adj.r.squared = adj_r_squared,
    pct.explained = pct_explained,
    pct.residual  = pct_residual,
    N             = X,
    cov           = Z_raw,
    call          = match.call()
  ) 
  class(data.rda) <- "RDA"
  return(data.rda)
}
