LR.VAR <- function (LRdata, row.wt = NA, weight = FALSE, vars = FALSE) 
{   
  # 1. EXTRACT DATA AND INITIALIZE WEIGHTS FROM MATRIX/DF
  if (is.data.frame(LRdata) || is.matrix(LRdata)) {
    LRfoo <- as.matrix(LRdata)
    if (abs(sum(LRfoo) - nrow(LRfoo)) < 0.001 || abs(sum(LRfoo) - 100 * nrow(LRfoo)) < 0.1) {
      stop("This seems to be a compositional matrix, should be logratios")
    }
    weights <- rep(1 / ncol(LRfoo), ncol(LRfoo))
  }
  
  # 2. EXTRACT DATA AND INITIALIZE WEIGHTS FROM CODA LIST OBJECT
  if (is.list(LRdata) && !is.data.frame(LRdata)) {
    LRfoo <- LRdata$LR
    if (abs(sum(LRfoo) - nrow(LRfoo)) < 0.001 || abs(sum(LRfoo) - 100 * nrow(LRfoo)) < 0.1) {
      stop("This seems to be a compositional matrix, should be logratios")
    }
    
    # Always prioritize the embedded weights inside the log-ratio list object
    if (!is.null(LRdata$LR.wt)) {
      weights <- LRdata$LR.wt
    } else {
      weights <- rep(1 / ncol(LRfoo), ncol(LRfoo))
    }
    
    if (is.numeric(weight) && length(weight) == ncol(LRfoo)) {
      if (any(weight <= 0)) stop("Some weights zero or negative")
      weights <- weight / sum(weight)
    }
  }
  
  # 3. CONSTRUCT AND RE-SCALE SAMPLE ROW WEIGHTS (row.wt)
  n_rows <- nrow(LRfoo)
  if (all(is.na(row.wt))) {
    row.wt <- rep(1 / n_rows, n_rows)
  } else {
    if (length(row.wt) != n_rows) stop("Error: row weights not the same number as rows of data")
    row.wt = row.wt / sum(row.wt)
  }

  # 4. COMPUTE WEIGHT-STANDARDIZED VARIANCE
  if (ncol(LRfoo) == 1) {
    LRmean <- sum(LRfoo * row.wt)
    LRvars <- sum((LRfoo - LRmean)^2 * row.wt)
    LRtotvar <- LRvars * weights 
    
  } else {
    # Compute row-weighted column means
    LRmeans <- colSums(sweep(LRfoo, 1, row.wt, "*"))
    
    # Center the log-ratio matrix around row-weighted means
    LRfoo_centered <- sweep(LRfoo, 2, LRmeans, "-")
    
    # Calculate pure, un-penalized column variances relative to row.wt
    LRvars <- colSums(sweep(LRfoo_centered^2, 1, row.wt, "*"))
    names(LRvars) <- colnames(LRfoo)
    
    # Calculate total variance as the weighted sum of column variances
    # For both PLR and CLR matrices, this step yields the exact matching trace metric!
    LRtotvar <- sum(LRvars * weights)
  }

  if (!vars) {
    return(LRtotvar)
  } else {
    return(list(LRtotvar = LRtotvar, LRvars = LRvars))
  }
}