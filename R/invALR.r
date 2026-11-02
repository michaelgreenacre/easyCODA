invALR <- function(ALRdata, part.names = NULL, denom = NA) {
  # Inverts a matrix of additive logratios (ALRs) back to original compositions
  # ALRdata    = either a raw matrix/data.frame of ALRs OR an easyCODA list object
  # part.names = optional vector of names for the final columns
  # denom      = index or name of the reference part used as the denominator
  
  # 1. HANDLE INPUT POLYMORPHISM (Extract components safely from easyCODA lists)
  if (is.list(ALRdata) && !is.data.frame(ALRdata)) {
    ALRmatrix <- as.matrix(ALRdata$LR)
    if (is.na(denom)) denom <- ALRdata$denom
    if (is.null(part.names)) part.names <- ALRdata$part.names
  } else {
    ALRmatrix <- as.matrix(ALRdata)
  }
  
  n_rows <- nrow(ALRmatrix)
  n_cols_alr <- ncol(ALRmatrix)
  n_parts <- n_cols_alr + 1

  # 2. RESOLVE DENOMINATOR INDEX POSITION
  if (is.na(denom)) denom <- n_parts  # Default to the final column if not specified
  
  # 3. CONSTRUCT PARTS USING ROBUSTSimplex CLOSURE
  # Exponentiate the raw ALR values
  exp_mat <- exp(ALRmatrix)
  
  # Appending a column of 1s represents the reference denominator part
  raw_parts <- cbind(exp_mat, rep(1, n_rows))
  
  # Perform global closure scaling: guarantees all values are strictly positive
  parts <- raw_parts / rowSums(raw_parts)

  # 4. REARRANGE COLUMN LAYOUT ACCORDING TO THE DENOMINATOR INDEX
  if (denom != n_parts) {
    # Establish a safe template sequence mapping
    final_order <- rep(0, n_parts)
    final_order[denom] <- n_parts                 # The appended 1s move to the denom spot
    final_order[-denom] <- 1:(n_parts - 1)        # The rest fill in sequentially
    
    parts <- parts[, final_order, drop = FALSE]
  }

  # 5. ASSIGN CHARACTER LABELS AND MATRIX METRICS
  if (is.null(part.names)) {
    part.names <- paste0("part", 1:n_parts)
  }
  colnames(parts) <- part.names
  rownames(parts) <- rownames(ALRmatrix)
  
  return(parts)
}
