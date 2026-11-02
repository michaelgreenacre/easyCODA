invSLR <- function(SLRdata, part.names = NULL, ratio.names = NULL) {
  # Inverts an I x (J-1) matrix of summated logratios (SLRs) back to original composition
  # SLRdata     = either a raw matrix/data.frame of SLRs OR an easyCODA list/SLR object
  # part.names  = character vector of names for the J final parts (REQUIRED)
  # ratio.names = definition of the ratios using the part names (e.g., "A&B/C&D")
  
  # 1. HANDLE INPUT POLYMORPHISM (Safely accept easyCODA list objects or raw matrices)
  if (is.list(SLRdata) && !is.data.frame(SLRdata)) {
    SLRmatrix <- as.matrix(SLRdata$LR)
    if (is.null(ratio.names)) ratio.names <- colnames(SLRmatrix)
  } else {
    SLRmatrix <- as.matrix(SLRdata)
    if (is.null(ratio.names)) ratio.names <- colnames(SLRmatrix)
  }
  
  if (is.null(part.names) || all(is.na(part.names))) {
    stop("Error: 'part.names' must be explicitly specified to invert summated log-ratios.")
  }
  if (is.null(ratio.names) || all(is.na(ratio.names))) {
    stop("Error: Ratio column definitions missing. Provide 'ratio.names' or a named SLR matrix.")
  }

  n_rows <- nrow(SLRmatrix)
  n_ratios <- ncol(SLRmatrix)
  J <- n_ratios + 1  # Total expected compositional dimensions

  if (length(part.names) != J) {
    stop(sprintf("Dimension mismatch: You provided %d part names, but the matrix requires exactly %d parts (ncol(SLR) + 1).", 
                 length(part.names), J))
  }

  # 2. RUN HIGH-PERFORMANCE PRE-COMPILATION OF THE RATIO STRUCTURES
  # Build indexing patterns ONCE before opening the loops to eliminate slow string parses
  num_indices_list <- list()
  den_indices_list <- list()
  parts_mentioned  <- character(0)

  for (j in 1:n_ratios) {
    split_parts <- strsplit(ratio.names[j], "/")[[1]]
    if (length(split_parts) != 2) {
      stop(sprintf("Invalid ratio format at column %d: '%s'. Expected format 'Num/Den'.", j, ratio.names[j]))
    }
    
    numer_parts <- strsplit(split_parts[1], "&")[[1]]
    denom_parts <- strsplit(split_parts[2], "&")[[1]]
    
    # Structural part validation checks
    if (!all(numer_parts %in% part.names)) {
      stop(paste("Unknown part(s) detected in numerator:", paste(setdiff(numer_parts, part.names), collapse=", ")))
    }
    if (!all(denom_parts %in% part.names)) {
      stop(paste("Unknown part(s) detected in denominator:", paste(setdiff(denom_parts, part.names), collapse=", ")))
    }
    
    # Store indices matching your explicit part array layout
    num_indices_list[[j]] <- match(numer_parts, part.names)
    den_indices_list[[j]] <- match(denom_parts, part.names)
    
    # Track global coherence presence
    parts_mentioned <- c(parts_mentioned, numer_parts, denom_parts)
  }

  # 3. GLOBAL COHERENCE EDGE-GUARD VERIFICATION (Executed outside the loop!)
  if (!all(part.names %in% parts_mentioned)) {
    missing_parts <- setdiff(part.names, parts_mentioned)
    stop(paste("System under-determined: The following parts are not mentioned in any log-ratio and cannot be inverted:", 
               paste(missing_parts, collapse = ", ")))
  }

  # 4. ROW-BY-ROW MATRIX MATRIX INVERSION CORE
  parts <- matrix(0, n_rows, J)
  b <- c(rep(0, n_ratios), 1) # Constant vector for the linear solver system (Ax = b)
  
  for (i in 1:n_rows) {
    # Initialize the coefficient matrix layout template
    A <- matrix(0, J, J)
    
    # Populate the structural linear constraints
    for (j in 1:n_ratios) {
      A[j, num_indices_list[[j]]] <- 1
      A[j, den_indices_list[[j]]] <- -exp(SLRmatrix[i, j])
    }
    
    # Enforce unit closure constraint on the final row matrix boundary
    A[J, ] <- 1
    
    # Solve the system of linear equations Ax = b instantly using LAPACK
    parts[i, ] <- solve(A, b)
  }

  # 5. ASSEMBLE OUTPUT ENVIRONMENT ATTRIBUTES
  colnames(parts) <- part.names
  rownames(parts) <- rownames(SLRmatrix)
  
  # Protect against minor numeric scaling artifacts by applying final simplex closure
  if (any(parts < 0)) {
    warning("Minor negative values detected due to rounding. Re-adjusting to boundary limits.")
    parts[parts < 0] <- 0
  }
  parts <- parts / rowSums(parts)
  
  return(parts)
}
