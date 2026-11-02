SLR <- function(data, numer = NA, denom = NA, weight = FALSE) {
  # Computes log-ratio of specified amalgamated/summated parts
  # numer  = vector of column indices or names for the numerator group
  # denom  = vector of column indices or names for the denominator group
  # weight = FALSE (default, unweighted analysis)
  #        = TRUE (weighted by part averages / column means)
  #        = (vector of prespecified positive part weights)
  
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
      warning("Sum of weights not exactly 1, but they have been rescalED.")
    }
    weights <- weight / sum(weight)
  } else {
    stop("Argument 'weight' must be FALSE (default), TRUE, or a numeric vector of positive values.")
  }

  # 2. RUN SPECIFIC PARAMETERS BOUNDARY CHECKS
  if (all(is.na(numer)) || all(is.na(denom))) {
    stop("Numerator and/or denominator not specified")
  }
  if (length(intersect(denom, numer)) > 0) {
    stop("Error: numerator and denominator parts intersect")
  }

  # 3. HIGH-PERFORMANCE AMALGAMATION (Replaces slow conditional loops)
  # rowSums handles single or multiple columns simultaneously when drop=FALSE is set
  num <- rowSums(data_closed[, numer, drop = FALSE])
  if (any(num == 0)) stop("Error: some numerators are zero")
  
  den <- rowSums(data_closed[, denom, drop = FALSE])
  if (any(den == 0)) stop("Error: some denominators are zero")

  # 4. COMPUTE WEIGHTS AND AMALGAMATED LOG-RATIO FEATURE
  num.wt <- sum(weights[numer])
  den.wt <- sum(weights[denom])
  
  amalglr <- as.matrix(log(num / den))
  
  # Structural layout mapping for text outputs names
  num_label <- paste(colnames(data_closed)[numer], collapse = "&")
  den_label <- paste(colnames(data_closed)[denom], collapse = "&")
  lr_name   <- paste(num_label, den_label, sep = "/")
  
  colnames(amalglr) <- lr_name
  if (is.null(rownames(data_closed))) {
    rownames(amalglr) <- 1:n_rows
  } else {
    rownames(amalglr) <- rownames(data_closed)
  }

  # Logratio weight calculation follows your pure un-normalized product rule
  amalglr.weight <- num.wt * den.wt
  names(amalglr.weight) <- lr_name

  # 5. ASSEMBLE OUTPUT OBJECT WITH S3 REGISTRATION
  out <- list(
    LR         = amalglr, 
    LR.wt      = as.numeric(amalglr.weight),
    numer      = numer,
    denom      = denom,
    part.names = colnames(data_closed),
    part.wt    = weights
  )
  
  class(out) <- "SLR"
  return(out)
}
