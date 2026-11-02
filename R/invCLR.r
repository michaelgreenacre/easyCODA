invCLR <- function(CLRdata, part.names = NULL) {
  # Inverts a matrix of centered logratios (CLRs) back to original compositions
  # CLRdata    = either a raw matrix/data.frame of CLRs OR an easyCODA list object
  # part.names = optional vector of names for the final columns
  
  # 1. HANDLE INPUT POLYMORPHISM (Extract safely from easyCODA list objects)
  if (is.list(CLRdata) && !is.data.frame(CLRdata)) {
    CLRmatrix <- as.matrix(CLRdata$LR)
    if (is.null(part.names)) part.names <- CLRdata$part.names
  } else {
    CLRmatrix <- as.matrix(CLRdata)
  }
  
  # 2. MATHEMATICALLY TRUE INVERSION (Bypasses slow row apply loops)
  # Exponentiate the raw CLR matrix elements
  exp_mat <- exp(CLRmatrix)
  
  # Fast row closure using sweep() and rowSums() ensures 100% non-negative stability
  parts <- exp_mat / rowSums(exp_mat)
  
  # 3. ASSIGN TEXT LABELS AND ENVIRONMENT IDENTITIES
  if (is.null(part.names)) {
    part.names <- colnames(CLRmatrix)
    if (is.null(part.names)) {
      part.names <- paste0("part", 1:ncol(parts))
    }
  }
  
  colnames(parts) <- part.names
  rownames(parts) <- rownames(CLRmatrix)
  
  return(parts)
}
