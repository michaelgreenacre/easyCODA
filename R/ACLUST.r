ACLUST <- function(data, weight = FALSE, close = TRUE) {
  # Amalgamation clustering of columns of a compositional data matrix
  # Clusters by finding part combinations that minimize unexplained log-ratio variance
  
  # 1. PRELIMINARIES AND WEIGHT VALIDATION
  data <- as.matrix(data)
  if (any(data == 0, na.rm = TRUE)) stop("Error: some data values are zero")
  
  data.pro <- data
  if (close) {
    data.pro <- data.pro / rowSums(data.pro)
  }
  
  n <- nrow(data.pro)
  m <- ncol(data.pro)

  # Process the column masses profile strictly
  if (is.logical(weight) && length(weight) == 1) {
    if (!weight) {
      cm <- rep(1 / m, m)
    } else {
      cm <- colMeans(data.pro)
    }
  } else if (is.numeric(weight)) {
    if (length(weight) != m) stop("Number of specified column weights not equal to number of columns of data")
    if (any(weight <= 0)) stop("Column weights have to be all positive")
    cm <- weight / sum(weight)
  } else {
    stop("Argument 'weight' must be FALSE, TRUE, or a numeric vector of positive values.")
  }

  # 2. BASELINE SPACE TRANSFORMATIONS
  clr_obj <- suppressMessages(CLR(data.pro, weight = cm, stats = FALSE))
  data.clr <- clr_obj$LR
  TOTVAR <- LR.VAR(clr_obj, vars = FALSE)

  # --- EXACT WEIGHTED CONSTRAINED VARIANCE SOLVER ---
  # Recreates the precise weighted metrics of your original correct RDA engine
  get_rda_unexplained_var <- function(Y, X_cov) {
    rmact <- rep(1 / n, n) # Uniform row weights matching ACLUST baseline
    
    # A. Center and weight the response matrix Y
    Y_centered <- sweep(Y, 2, colMeans(Y), "-")
    S <- sweep(sweep(Y_centered, 1, sqrt(rmact), "*"), 2, sqrt(cm), "*")
    
    # B. Center and scale the covariate matrix X_cov relative to row weights
    Zact <- sweep(X_cov, 2, colMeans(X_cov), "-")
    wvar <- colSums(sweep(Zact^2, 1, rmact, "*"))
    wvar[wvar < 1e-12] <- 1e-12 
    Zact <- sweep(Zact, 2, sqrt(wvar), "/")
    
    # C. Calculate the weighted correlation matrix R and its inverse via SVD
    R_mat <- t(sweep(Zact, 1, rmact, "*")) %*% Zact
    R.svd <- svd(R_mat)
    k_rank <- sum(R.svd$d > 1e-10)
    if (k_rank == 0) return(TOTVAR)
    
    invR <- R.svd$u[, 1:k_rank, drop=FALSE] %*% sweep(t(R.svd$v[, 1:k_rank, drop=FALSE]), 1, R.svd$d[1:k_rank], "/")
    
    # D. Project response S onto the weighted covariate space
    sqrt_rm <- sqrt(rmact)
    Z_weighted <- sweep(Zact, 1, sqrt_rm, "*")
    A_matrix <- Z_weighted %*% invR %*% (t(Zact) %*% (sweep(S, 1, sqrt_rm, "*")))
    
    # E. Extract exact canonical eigenvalues
    svdA <- svd(A_matrix)
    constrained_inertia <- sum(svdA$d^2)
    
    return(max(0, TOTVAR - constrained_inertia))
  }

  # 3. INITIAL DISSIMILARITY MATRIX COMPUTATION
  diss <- matrix(99, m, m)
  rownames(diss) <- colnames(diss) <- colnames(data.pro)

  for (j1 in 2:m) {
    for (j2 in 1:(j1-1)) {
      data.foo <- data.pro
      data.foo[, j1] <- data.pro[, j1] + data.pro[, j2]
      data.foo <- data.foo[, -j2, drop = FALSE]
      
      cov_clr <- suppressMessages(CLR(data.foo, weight = TRUE, stats = FALSE)$LR)
      diss[j1, j2] <- diss[j2, j1] <- get_rda_unexplained_var(data.clr, cov_clr)
    }
  }

  # 4. INITIALIZE CLUSTERING STATE SPACE CONTAINERS
  flag <- rep(1, m)                          
  a <- rep(0, m-1)                           
  b <- rep(0, m-1)                           
  ia <- rep(0, m-1)                          
  ib <- rep(0, m-1)                          
  lev <- rep(0, m-1)                         
  card <- rep(1, m)                          
  
  data.pro2 <- data.pro

  # Initialize Nearest Neighbors
  mm <- rep(0, m)
  mmdiss <- rep(0.0, m)
  MAXVAL <- 1.0e12
  
  for (j1 in 1:m) {
    mindis <- MAXVAL
    minobs <- -1
    for (j2 in 1:m) {
      if ((diss[j1, j2] < mindis) && (j1 != j2)) {
        mindis <- diss[j1, j2]
        minobs <- j2
      }
    }
    mm[j1] <- minobs
    mmdiss[j1] <- mindis
  }
  mmsmmsdiss <- list(mm = mm, mmdiss = mmdiss)

  clusmat <- matrix(0, m, m)                 
  for (j in 1:m) clusmat[j, m] <- j           

  # 5. MAIN AGGLOMERATIVE CLUSTERING LOOP
  for (ncl in (m-1):1) {                      
    minobs <- -1  
    mindis <- MAXVAL
    for (j in 1:m) {
      if (flag[j] == 1) {
        if (mmsmmsdiss$mmdiss[j] < mindis) {
          mindis <- mmsmmsdiss$mmdiss[j]
          minobs <- j
        }
      }
    }
    
    clus1 <- min(minobs, mmsmmsdiss$mm[minobs])
    clus2 <- max(minobs, mmsmmsdiss$mm[minobs])

    a[ncl] <- clus1                       
    b[ncl] <- clus2                       
    
    if (card[clus1] == 1) ia[ncl] <- (-clus1)     
    if (card[clus2] == 1) ib[ncl] <- (-clus2)     
    if (card[clus1] > 1) {                
      lastind <- max(which(a[(m-1):(ncl+1)] == clus1))
      actual_idx <- (m - 1) - lastind + 1
      ia[ncl] <- m - actual_idx
    }
    if (card[clus2] > 1) {                
      lastind <- max(which(a[(m-1):(ncl+1)] == clus2))
      actual_idx <- (m - 1) - lastind + 1
      ib[ncl] <- m - actual_idx
    }
    if (ia[ncl] > 0 || ib[ncl] > 0) {     
      left <- min(ia[ncl], ib[ncl])
      right <- max(ia[ncl], ib[ncl])
      ia[ncl] <- left                    
      ib[ncl] <- right
    }

    lev[ncl] <- mindis
    clusmat[, ncl] <- clusmat[, ncl+1]
    clusmat[clusmat[, ncl] == clus2, ncl] <- clus1

    data.temp <- data.pro2
    for (j in 1:m) {
      foo <- which(clusmat[, ncl] == j)
      if (length(foo) > 1) {
        data.temp[, foo[1]] <- rowSums(data.pro2[, foo, drop = FALSE], na.rm = TRUE)
        data.temp[, foo[-1]] <- NA
        diss[foo[-1], ] <- 99
        diss[, foo[-1]] <- 99
      }
    }
    data.pro2 <- data.temp
    card[clus1] <- card[clus1] + card[clus2]    
    flag[clus2] <- 0
    mmsmmsdiss$mmdiss[clus2] <- MAXVAL
    
    # Inner Re-evaluation Loop
    for (j1 in 2:m) {
      if ((j1 != clus2) && (flag[j1] == 1)) {
        for (j2 in 1:(j1-1)) {
          if ((j2 != clus2) && (flag[j2] == 1)) {
            
            data.foo <- data.pro2
            data.foo[, j1] <- data.pro2[, j1] + data.pro2[, j2]
            exclude <- c(j2, which(flag == 0))
            
            if (ncl > 2) {
              cov_clr_step <- suppressMessages(CLR(data.foo[, -exclude, drop = FALSE], weight = TRUE, stats = FALSE)$LR)
              diss[j1, j2] <- diss[j2, j1] <- get_rda_unexplained_var(data.clr, cov_clr_step)
            }
            if (ncl <= 2) {
              diss[j1, j2] <- diss[j2, j1] <- TOTVAR
            }
          }
        }
      }
    }

    # Re-calculate nearest neighbors for active clusters
    for (j1 in 1:m) {
      if (flag[j1] == 0) next
      mindis <- MAXVAL
      minobs <- -1
      for (j2 in 1:m) {
        if (flag[j2] == 0) next
        if ((diss[j1, j2] < mindis) && (j1 != j2)) {
          mindis <- diss[j1, j2]
          minobs <- j2
        }
      }
      mm[j1] <- minobs
      mmdiss[j1] <- mindis
    }
    mmsmmsdiss <- list(mm = mm, mmdiss = mmdiss)
  }

  # 6. STRUCTURING COMPLIANT R HCLUST ORDERING ATTRIBUTES
  merge <- cbind(ia, ib)[(m-1):1, , drop = FALSE]
  dimnames(merge) <- NULL

  orderlist <- c(merge[m-1, 1], merge[m-1, 2])
  norderlist <- 2
  for (i in 1:(m-2)) {           
    for (i2 in 1:norderlist) {       
      if (orderlist[i2] > 0) {     
        tobeexp <- orderlist[i2]
        if (i2 == 1) {
          orderlist <- c(merge[tobeexp, 1], merge[tobeexp, 2], orderlist[2:norderlist])
        } else if (i2 == norderlist) {
          orderlist <- c(orderlist[1:(norderlist-1)], merge[tobeexp, 1], merge[tobeexp, 2])
        } else {
          orderlist <- c(orderlist[1:(i2-1)], merge[tobeexp, 1], merge[tobeexp, 2], orderlist[(i2+1):norderlist])
        }
        norderlist <- length(orderlist)
        break 
      }
    }
  }
  orderlist <- as.integer(-orderlist)
  
  retlist <- list(merge = merge, height = lev[(m-1):1], order = orderlist,
                  method = "amalgamation", labels = colnames(data), call = match.call())
  class(retlist) <- "hclust"
  return(retlist)
}
