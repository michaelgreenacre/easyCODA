CA <- function(data, nd = 2, suprow = NA, supcol = NA) {

# This is mainly a wrapper for the ca function with principal coordinates added
# The package ca is required

  if (!isNamespaceLoaded("ca")) {
    stop("The 'ca' package is not loaded. It might need installation first.")
  }
  if (!is.matrix(data)) {
    data <- as.matrix(data) 
  } 
  
# CA computations
  data.ca             <- ca(data, suprow=suprow, supcol=supcol)  
# add principal coordinates
  data.ca$rowpcoord   <- data.ca$rowcoord[,1:nd] %*% diag(data.ca$sv[1:nd])
  data.ca$colpcoord   <- data.ca$colcoord[,1:nd] %*% diag(data.ca$sv[1:nd])
  class(data.ca)      <- "CA"
  return(data.ca)
  }

