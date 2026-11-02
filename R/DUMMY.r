DUMMY <- function(x, catnames = NA) {
  # Converts a categorical vector or factor into a matrix of dummy/indicator variables
  # x        = a factor, character vector, or numeric category variable (e.g., 1s and 2s)
  # catnames = optional vector of custom column names to override default categories
  
  # 1. STANDARDIZE INPUT TO STRINGS (Isolates underlying factor-level integer traps)
  x_str <- as.character(x)
  
  # Extract and track the true native data categories
  native_cats <- sort(unique(x_str))
  n_cats <- length(native_cats)
  
  # 2. INITIALIZE LOGICAL PATTERN MATRIX 
  Z <- matrix(0, nrow = length(x), ncol = n_cats)
  rownames(Z) <- names(x)
  
  # 3. HIGH-PERFORMANCE COORDINATES MAPPING
  # FIXED: Always maps data strings against the native category names first!
  col_indices <- match(x_str, native_cats)
  
  # Matrix 2D sub-indexing assigns all indicator flags simultaneously
  Z[cbind(1:length(x), col_indices)] <- 1
  
  # 4. APPLY FINAL DISPLAY LABELS COSMETICALLY (Safe Override Boundary)
  if (!all(is.na(catnames)) && length(catnames) > 1) {
    if (length(catnames) != n_cats) {
      stop(sprintf("Dimension mismatch: You provided %d custom names, but the data has exactly %d categories.", 
                   length(catnames), n_cats))
    }
    colnames(Z) <- catnames
  } else {
    colnames(Z) <- native_cats
  }
  
  return(Z)
}

