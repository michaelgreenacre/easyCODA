PCA <- function (data, nd = 2, weight = FALSE, row.wt = NA, 
                 suprow = NA, msg=TRUE) {

  if(msg) {
    message("Note that the default weight option for easyCODA is now weight = \"FALSE\"")
    message("For weights equal to part averages, use weight = \"TRUE\"")
    message("For user-provided weights, use weight = c(positive weights)") 
  }

  # Preserve the input token cleanly to prevent base function clashes
  weight_param <- weight

  # 1. HANDLE INPUT TYPE POLYMORPHISM FIRST
  if (is.list(data) && !is.data.frame(data)) {
    data.wt <- data$LR.wt
    X <- as.matrix(data$LR)
  } else {
    data.wt <- NULL
    X <- as.matrix(data)
  }
  
  # 2. HANDLE SUPPLEMENTARY ROWS SLICING
  Xact <- X
  if (!any(is.na(suprow))) {
    Xact <- X[-suprow, , drop = FALSE]
  }
  n_cols <- ncol(Xact)

  # 3. VALIDATE AND ASSIGN COLUMN WEIGHTS (col_masses_all)
  if (is.character(weight_param) && length(weight_param) == 1) {
    if (toupper(weight_param) == "TRUE") weight_param <- TRUE
    if (toupper(weight_param) == "FALSE") weight_param <- FALSE
  }

  if (is.logical(weight_param) && length(weight_param) == 1 && weight_param == FALSE) {
    cmact <- rep(1 / n_cols, n_cols)
  } else if (is.logical(weight_param) && length(weight_param) == 1 && weight_param == TRUE) {
    if (is.null(data.wt)) {
      stop("weight = TRUE but data is not a logratio list object containing $LR.wt")
    }
    if (length(data.wt) != n_cols) {
      stop("Length of weights in logratio object does not match the number of columns")
    }
    if (any(data.wt <= 0, na.rm = TRUE)) {
      stop("Weights in logratio object must all be positive")
    }
    cmact <- data.wt / sum(data.wt)
  } else if (is.numeric(weight_param)) {
    if (length(weight_param) != n_cols) {
      stop("Number of specified column weights not equal to number of columns of active data")
    }
    if (any(weight_param <= 0, na.rm = TRUE)) {
      stop("Column weights have to be all positive")
    }
    cmact <- weight_param / sum(weight_param)
  } else {
    stop("Argument 'weight' must be FALSE (default), TRUE, or a numeric vector of positive values.")
  }

  # Initialize structural layout bounds
  has_suprow <- !any(is.na(suprow))
  has_row_wt <- !any(is.na(row.wt))
  
  n_rows_total  <- nrow(X)
  n_rows_active <- nrow(Xact)

  # 4. RESOLVE SAMPLE ROW WEIGHTS PROFILE (Using insulated variable names)
  if (!has_row_wt) {
    rmact <- rep(1 / n_rows_active, n_rows_active)
    row_masses_all <- rep(0, n_rows_total)
    if (has_suprow) row_masses_all[-suprow] <- rmact else row_masses_all <- rmact
  } else {
    if (length(row.wt) != n_rows_active) {
      stop("Number of specified row weights not equal to number of active rows of data")
    }
    if (any(row.wt < 0, na.rm = TRUE)) stop("Row weights have to be all nonnegative")
    if (sum(row.wt) == 0) stop("Sum of row weights cannot be zero")
    
    rmact <- row.wt / sum(row.wt)
    row_masses_all <- rep(0, n_rows_total)
    if (has_suprow) row_masses_all[-suprow] <- rmact else row_masses_all <- rmact
  }

  col_masses_all <- cmact

  # 5. ADAPTIVE DOUBLE-CENTERING LAYER
  Y <- Xact
  mc <- as.vector(t(Y) %*% as.vector(rmact))
  Y  <- sweep(Y, 2, mc, "-")

  # Detect if data is a row-centered log-ratio matrix (Row sums are 0 within tolerance)
  is_clr_data <- all(abs(rowSums(X)) < 1e-7)
  
  if (is_clr_data) {
    # Force secondary row-centering to match the unweighted LRA subspace geometry exactly
    mr <- as.vector(Y %*% as.vector(col_masses_all))
    Y  <- sweep(Y, 1, mr, "-")
  }

  # Perform high-performance matrix weighting
  Z <- sweep(Y, 1, sqrt(rmact), "*")
  Z <- sweep(Z, 2, sqrt(col_masses_all), "*")
  
  svdZ <- svd(Z)
  
  # Safe rank constraints boundary picking
  tol <- 1e-9
  rank_Z <- sum(svdZ$d > tol)
  ndmax <- min(min(nrow(Xact), ncol(Xact)), rank_Z)
  if(ndmax < 1) ndmax <- 1
  nd <- min(nd, ndmax)
  
  # Compute Standard Coordinates safely
  data.rsc <- sweep(svdZ$u[, 1:ndmax, drop = FALSE], 1, sqrt(rmact), "/")
  data.csc <- sweep(svdZ$v[, 1:ndmax, drop = FALSE], 1, sqrt(col_masses_all), "/")
  
  # 6. ROBUST SUPPLEMENTARY PROJECTIONS
  if (has_suprow) {
    Ysup <- X[suprow, , drop = FALSE]
    Ysup <- sweep(Ysup, 2, mc, "-")
    
    if (is_clr_data) {
      # Align supplementary rows with the double-centered log-ratio space
      mr_sup <- as.vector(Ysup %*% as.vector(col_masses_all))
      Ysup   <- sweep(Ysup, 1, mr_sup, "-")
    }
    
    inv_d <- 1 / svdZ$d[1:ndmax]
    Ysup.rsc <- sweep(Ysup %*% sweep(svdZ$v[, 1:ndmax, drop = FALSE], 1, sqrt(col_masses_all), "*"), 2, inv_d, "*")
    
    foo_rsc <- matrix(0, nrow = nrow(X), ncol = ndmax)
    foo_rsc[-suprow, ] <- data.rsc
    foo_rsc[suprow, ]  <- Ysup.rsc
    data.rsc <- foo_rsc
  }
  
  # 7. SCALE AND PACK COORDINATES OUTPUT ATTRIBUTES
  data.rpc <- sweep(data.rsc, 2, svdZ$d[1:ndmax], "*")
  data.cpc <- sweep(data.csc, 2, svdZ$d[1:ndmax], "*")
  
  rowdist <- sqrt(rowSums(data.rpc^2))
  coldist <- sqrt(rowSums(data.cpc^2))
  
  rowinertia <- rowSums(sweep(data.rpc^2, 1, row_masses_all, "*"))
  colinertia <- rowSums(sweep(data.cpc^2, 1, col_masses_all, "*"))
  
  data.pca <- list(
    nd = nd,
    sv = svdZ$d[1:ndmax],
    rownames = rownames(X),
    colnames = colnames(X),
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
    colsup = NA,
    N = X,
    call = match.call()
  ) 
  class(data.pca) <- "PCA"
  return(data.pca)
}

