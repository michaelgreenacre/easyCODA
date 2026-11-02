SUBCO <- function(data, nsub=100, propsub=1/3, weighted=TRUE, power=NA, chi=FALSE,
                       procrustes=TRUE, distances=TRUE, correlations=TRUE, covariances=TRUE,
                       seed=123)  {

  # 1. PRELIMINARIES AND DEPFNDENCY CHECKS
  if (procrustes && !requireNamespace("vegan", quietly = TRUE)) {
    stop("The 'vegan' package must be installed and loaded to calculate Procrustes correlations.")
  }
  
  # Ensure your package closure wrapper function exists
  if (exists("CLOSE")) {
    data.pro <- CLOSE(data)
  } else {
    data_mat <- as.matrix(data)
    data.pro <- data_mat / rowSums(data_mat)
  }
  
  n_rows <- nrow(data.pro)
  n_cols <- ncol(data.pro)
  data.cm <- colMeans(data.pro) 

  # 2. TRANSFORM BASELINE FULL COMPOSITION DATA
  data.trans <- data.pro
  if (chi) {
    data.trans <- sweep(data.pro, 2, sqrt(data.cm), FUN = "/")
  }
  if (!is.na(power)) { 
    data.trans <- chiPower(data.pro, power = power, BoxCox = FALSE) 
  }

  # 3. HIGH-PERFORMANCE BASELINE SVD SETUP (Bypasses slow PCA wrappers)
  # Pre-calculate baseline geometries for comparisons
  data.pro.cpc <- NULL
  data.trans.cpc <- NULL
  
  if (procrustes) {
    # Unweighted principal coordinate tracking maps directly to centered SVD profiles
    cen_pro <- sweep(data.pro, 2, colMeans(data.pro), "-")
    svd_pro <- svd(cen_pro)
    data.pro.cpc <- svd_pro$v %*% diag(svd_pro$d, nrow = length(svd_pro$d))
    
    if (chi) {
      cen_trans <- sweep(data.trans, 2, colMeans(data.trans), "-")
      svd_trans <- svd(cen_trans)
      data.trans.cpc <- svd_trans$v %*% diag(svd_trans$d, nrow = length(svd_trans$d))
    }
  }

  # Pre-calculate baseline distance profiles
  data.pro.dist <- if (distances) as.matrix(dist(t(data.pro))) else NULL
  data.trans.dist <- if (distances && chi) as.matrix(dist(t(data.trans))) else NULL
  
  # Baseline correlations & covariances
  data.trans.corr <- if (correlations) cor(data.trans) else NULL
  data.pro.cov <- if (covariances) cov(data.pro) else NULL
  data.trans.cov <- if (covariances && chi) cov(data.trans) else NULL

  # 4. PRE-ALLOCATE LOOP ARRAYS FOR SPEED
  procr.sub            <- if (procrustes) rep(NA, nsub) else NULL
  procr.chi.sub        <- if (procrustes && chi) rep(NA, nsub) else NULL
  concord.dist.sub     <- if (distances) rep(NA, nsub) else NULL
  concord.dist.chi.sub <- if (distances && chi) rep(NA, nsub) else NULL
  concord.cor.sub      <- if (correlations) rep(NA, nsub) else NULL
  concord.cov.sub      <- if (covariances) rep(NA, nsub) else NULL
  concord.cov.chi.sub  <- if (covariances && chi) rep(NA, nsub) else NULL

  # 5. HIGH-PERFORMANCE SUBCOMPOSITION LOOP
  set.seed(seed)
  n_sub_cols <- round(propsub * n_cols)
  
  for (isub in 1:nsub) {	
    # Sample subset indices safely
    if (weighted) {
      sub.rand <- sample(1:n_cols, n_sub_cols, prob = data.cm)   
    } else {
      sub.rand <- sample(1:n_cols, n_sub_cols)
    }
    
    # Create the closed subcomposition matrix
    sub_raw <- data.pro[, sub.rand, drop = FALSE]
    data.sub.pro <- sub_raw / rowSums(sub_raw)
    data.sub.cm <- colMeans(data.sub.pro)
    
    # Transform subcomposition data
    data.sub.trans <- sweep(data.sub.pro, 2, sqrt(data.sub.cm), FUN = "/")
    if (!is.na(power)) { 
      data.sub.trans <- chiPower(data.sub.pro, power = power, BoxCox = FALSE) 
    }
    
    # A. PROCRUSTES GEOMETRY VALIDATION
    if (procrustes) {
      # Fast internal SVD replaces the heavy PCA wrapper call inside the loop
      cen_sub_pro <- sweep(data.sub.pro, 2, data.sub.cm, "-")
      svd_sub_pro <- svd(cen_sub_pro)
      data.sub.pro.cpc <- svd_sub_pro$v %*% diag(svd_sub_pro$d, nrow = length(svd_sub_pro$d))
      
      # Drop the last non-trivial component to avoid zero variance crashes
      procr.sub[isub] <- suppressWarnings(suppressMessages(vegan::protest(data.pro.cpc[sub.rand, -ncol(data.pro.cpc), drop = FALSE], 
                                        data.sub.pro.cpc[, -ncol(data.sub.pro.cpc), drop = FALSE], 
                                        permutations = 0)$t0  
                         ))                                 
      if (chi) {
        cen_sub_trans <- sweep(data.sub.trans, 2, colMeans(data.sub.trans), "-")
        svd_sub_trans <- svd(cen_sub_trans)
        data.sub.trans.cpc <- svd_sub_trans$v %*% diag(svd_sub_trans$d, nrow = length(svd_sub_trans$d))
        
        procr.chi.sub[isub] <- suppressWarnings(suppressMessages(vegan::protest(data.trans.cpc[sub.rand, -ncol(data.trans.cpc), drop = FALSE], 
                                              data.sub.trans.cpc[, -ncol(data.sub.trans.cpc), drop = FALSE], 
                                              permutations = 0)$t0
                               ))
      }
    }
    
    # B. DISTANCE CONCORDANCE
    if (distances) {
      data.sub.pro.dist <- as.matrix(dist(t(data.sub.pro)))
      concord.dist.sub[isub] <- CONCORD(as.dist(data.pro.dist[sub.rand, sub.rand]), as.dist(data.sub.pro.dist), scaled=TRUE)
      
      if (chi) {
        data.sub.trans.dist <- as.matrix(dist(t(data.sub.trans)))
        concord.dist.chi.sub[isub] <- CONCORD(as.dist(data.trans.dist[sub.rand, sub.rand]), as.dist(data.sub.trans.dist))
      }
    }
    
    # C. CORRELATION CONCORDANCE
    if (correlations) {
      data.sub.trans.corr <- cor(data.sub.trans)
      concord.cor.sub[isub] <- CONCORD(as.dist(data.trans.corr[sub.rand, sub.rand]), as.dist(data.sub.trans.corr))
    }
    
    # D. COVARIANCE CONCORDANCE (FIXED: Completed your truncated code logic loops)
    if (covariances) {
      data.sub.pro.cov <- cov(data.sub.pro)
      # Extract vectors directly to guarantee perfect index tracking alignment
      vec_full_cov <- c(diag(data.pro.cov[sub.rand, sub.rand]), as.dist(data.pro.cov[sub.rand, sub.rand]))
      vec_sub_cov  <- c(diag(data.sub.pro.cov), as.dist(data.sub.pro.cov))
      concord.cov.sub[isub] <- CONCORD(vec_full_cov, vec_sub_cov, scaled=TRUE)
      
      if (chi) {
        data.sub.trans.cov <- cov(data.sub.trans)
        vec_full_cov_chi <- c(diag(data.trans.cov[sub.rand, sub.rand]), as.dist(data.trans.cov[sub.rand, sub.rand]))
        vec_sub_cov_chi  <- c(diag(data.sub.trans.cov), as.dist(data.sub.trans.cov))
        concord.cov.chi.sub[isub] <- CONCORD(vec_full_cov_chi, vec_sub_cov_chi)
      }
    }
  }

  # 6. ASSEMBLE OUTPUT DATA LIST
  out <- list(nsub = nsub, propsub = propsub, call = match.call())
  if (procrustes)          out$procrustes       <- procr.sub
  if (procrustes && chi)   out$procrustes.chi   <- procr.chi.sub
  if (distances)           out$concord.dist     <- concord.dist.sub
  if (distances && chi)    out$concord.dist.chi <- concord.dist.chi.sub
  if (correlations)        out$concord.cor      <- concord.cor.sub
  if (covariances)         out$concord.cov      <- concord.cov.sub
  if (covariances && chi)  out$concord.cov.chi  <- concord.cov.chi.sub

  class(out) <- "SUBCO"
  return(out)
}
