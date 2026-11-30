STEPR <- function(data, y, method = 1, family = "gaussian", 
                  nsteps = ncol(data)-1, top = 1, previous = NA, 
                  criterion = "Bonferroni", alpha = 0.05, 
                  previousparts=NA, denom=NA) {
  
  # 1. PRELIMINARIES AND VALIDATION
  data <- as.matrix(data)
  n_rows <- nrow(data)
  n_cols <- ncol(data)
  
  if (!is.numeric(y) && !is.factor(y)) {
    stop("Response variable neither numeric nor a factor")
  }
  if (!is.factor(y) && family == "binomial") {
    stop("Response for binomial family should be a factor")
  }
  if (is.factor(y) && nlevels(y) != 2) {
    stop("Response factor must have two levels")
  }
  if (any(data < 0, na.rm = TRUE)) {
    stop("Negative values in compositional data are not allowed")  
  }
  if (any(data == 0, na.rm = TRUE)) {
    stop("Zero values in matrix data on which logratios constructed -- please replace")
  }
  if (!method %in% c(1, 2, 3)) {
    stop("Method choice must be 1 (Unconstrained), 2 (No Overlap), or 3 (ALR Subset)")
  }
  if (method == 3 && !all(is.na(denom))) {
    if (is.character(denom)) {
      denom <- match(denom, colnames(data))
    }
    if (is.na(denom) || denom < 1 || denom > n_cols) {
      stop("For Method 3, 'denom' must be NA, a valid column name, or a column index.")
    }
  }

  BonValue <- qchisq(1 - alpha / (n_cols - 1), 1)
  has_previous <- !all(is.na(previous))
  has_criterion <- !all(is.na(criterion))

  # Establish raw mathematical solvers link parameters
  if (family == "binomial") {
    glm_family <- binomial()
  } else if (family == "poisson") {
    glm_family <- poisson()
  } else {
    glm_family <- gaussian()
  }
  y_numeric <- if(is.factor(y)) as.numeric(y) - 1 else as.vector(y)

  # Setup base matrix for forced predictors
  base_X <- matrix(1, nrow = n_rows, ncol = 1)
  if (has_previous) base_X <- cbind(base_X, as.matrix(previous))

  log_data_all <- log(data)
  nratios <- nsteps
  
  # Track part lockouts for Method 2
  used_parts <- rep(FALSE, n_cols)
  if (method == 2 && !all(is.na(previousparts))) {
    used_parts[previousparts] <- TRUE
  }

  # Vector matrices layout trackers
  ratios     <- matrix(NA, nrow = 0, ncol = 2)
  rationames <- c()
  deviance   <- c()
  logLik     <- c()
  AIC        <- c()
  BIC        <- c()
  Bonferroni <- c()
  logratios  <- matrix(NA, nrow = n_rows, ncol = 0)

  # --- REGRESSION ENGINE LOOP ---
  for (jratio in 1:nratios) {
    deviances_step <- matrix(999999, n_cols, n_cols)
    logLiks_step   <- matrix(999999, n_cols, n_cols)
    
    # Establish current iteration baseline variables matrix
    current_base_X <- base_X
    if (jratio > 1) {
      current_base_X <- cbind(base_X, logratios)
    }
    
    # Combinatorial loop scanner
    for (j in 2:n_cols) {
      for (i in 1:(j - 1)) {
        
        # METHOD 2: Skip combination if either part has already been locked out
        if (method == 2 && (used_parts[i] || used_parts[j])) next
        
        # METHOD 3: Skip if denom is set and neither index matches it
        if (method == 3 && !is.na(denom) && (i != denom && j != denom)) next
        
        pair_lr <- log_data_all[, i] - log_data_all[, j]
        X_design <- cbind(current_base_X, pair_lr)
        
        if (family == "gaussian") {
          fit <- lm.fit(X_design, y_numeric)
          rss <- sum(fit$residuals^2)
          deviances_step[i, j] <- rss
          logLiks_step[i, j]   = n_rows * (log(2 * pi * rss / n_rows) + 1)
        } else {
          fit <- glm.fit(X_design, y_numeric, family = glm_family)
          deviances_step[i, j] <- fit$deviance
          logLiks_step[i, j]   <- fit$aic - 2 * length(fit$coefficients)
        }
      }
    }
    
    logLik.min <- min(logLiks_step)
    
    # If no combinations are left or all combinations are collinear
    if (logLik.min == 999999) {
      if (jratio == 1) stop("No valid log-ratios could be evaluated. Check method constraints.")
      message(paste("Stepwise search stopped early at step ", jratio - 1, " due to configuration limits.", sep=""))
      break
    }
    
    foo_pairs <- which(logLiks_step == logLik.min, arr.ind = TRUE)
    if (nrow(foo_pairs) > 1) {
      foo_pairs <- foo_pairs[sample(1:nrow(foo_pairs), 1), , drop = FALSE]
    }
    
    # Lock down selection properties
    p_num <- foo_pairs[1, 1]
    p_den <- foo_pairs[1, 2]
    
    # UPDATED: Auto-set denom on step 1 if NA, and force denom to be the denominator
    if (method == 3) {
      if (is.na(denom)) {
        denom <- p_den
      } else if (p_num == denom) {
        p_num <- p_den
        p_den <- denom
      }
    }
    
    # METHOD 2 LOCKOUT TRIGGER: Flag parts as permanently consumed
    if (method == 2) {
      used_parts[p_num] <- TRUE
      used_parts[p_den] <- TRUE
    }
    
    ratios <- rbind(ratios, c(p_num, p_den))
    curr_name <- paste(colnames(data)[p_num], colnames(data)[p_den], sep = "/")
    rationames <- c(rationames, curr_name)
    
    # Append log-ratio matrix column features
    logratios <- cbind(logratios, (log_data_all[, p_num] - log_data_all[, p_den]))
    
    # Calculate fit criteria using traditional GLM wrapper at step boundary
    predictors <- data.frame(logratios = logratios)
    if (has_previous) predictors <- data.frame(previous = previous, predictors)
    
    npar <- ncol(predictors)
    if (family == "gaussian") npar <- jratio + 1
    
    ratio.glm  <- glm(y ~ ., family = family, data = predictors)
    deviance   <- c(deviance, deviance(ratio.glm))
    logLik     <- c(logLik, -2 * as.numeric(logLik(ratio.glm)))
    AIC        <- c(AIC, -2 * as.numeric(logLik(ratio.glm)) + 2 * (npar + 1))
    BIC        <- c(BIC, -2 * as.numeric(logLik(ratio.glm)) + log(n_rows) * (npar + 1))
    Bonferroni <- c(Bonferroni, -2 * as.numeric(logLik(ratio.glm)) + BonValue * (npar + 1))
    
    # --- HOOK TO EXTRACT CLOSE COMPETITORS WITH ALL CRITERIA ARRAYS ---
    if (jratio == 1 && nratios == 1 && top > 1) {
      # Filter out non-evaluated matrix cells (999999 placeholders) before sorting
      flat_logLiks <- as.vector(logLiks_step)
      valid_evals  <- which(flat_logLiks < 999999)
      logLik.order <- valid_evals[order(flat_logLiks[valid_evals])]
      
      actual_top <- min(top, length(logLik.order))
      top_flat_slice <- logLik.order[1:actual_top]
      
      # Extract 2D matrix part coordinates safely
      ratios.top <- arrayInd(top_flat_slice, dim(logLiks_step))
      
      # UPDATED: Ensure denom is always in the Denominator column for top competitors
      if (method == 3 && !is.na(denom)) {
        swap <- ratios.top[, 1] == denom
        ratios.top[swap, ] <- ratios.top[swap, c(2, 1)]
      }
      
      rationames.top <- paste(colnames(data)[ratios.top[, 1]], colnames(data)[ratios.top[, 2]], sep = "/")
      rownames(ratios.top) <- rationames.top
      colnames(ratios.top) <- c("Numerator", "Denominator")
      
      # Pre-allocate complete metrics containers
      logratios.top  <- matrix(0, nrow = n_rows, ncol = actual_top)
      deviance.top   <- rep(0, actual_top)
      logLik.top     <- rep(0, actual_top)
      AIC.top        <- rep(0, actual_top)
      BIC.top        <- rep(0, actual_top)
      Bonferroni.top <- rep(0, actual_top)
      
      # Calculate the correct baseline parameter scaling dimensions
      base_npar <- if (has_previous) ncol(as.matrix(previous)) else 0
      npar_top <- base_npar + 1
      if (family == "gaussian") npar_top <- 2 # Intercept + 1 predictor log-ratio
      
      for (k in 1:actual_top) {
        p_n <- ratios.top[k, 1]
        p_d <- ratios.top[k, 2]
        
        # Build individual predictor log-ratio vector
        logratios.top[, k] <- log_data_all[, p_n] - log_data_all[, p_d]
        
        # UPDATED: Pull direct raw fit values from the upper triangle (min, max)
        r_idx <- min(p_n, p_d)
        c_idx <- max(p_n, p_d)
        deviance.top[k] <- deviances_step[r_idx, c_idx]
        logLik.top[k]   <- logLiks_step[r_idx, c_idx]
        
        # Compute exact AIC, BIC, and Bonferroni metrics for all alternatives
        AIC.top[k]        <- logLik.top[k] + 2 * (npar_top + 1)
        BIC.top[k]        <- logLik.top[k] + log(n_rows) * (npar_top + 1)
        Bonferroni.top[k] <- logLik.top[k] + BonValue * (npar_top + 1)
      }
      
      colnames(logratios.top) <- rationames.top
      rownames(logratios.top) <- rownames(data)
      names(deviance.top)     <- rationames.top
      names(logLik.top)       <- rationames.top
      names(AIC.top)          <- rationames.top
      names(BIC.top)          <- rationames.top
      names(Bonferroni.top)   <- rationames.top
      
      out <- list(names = rationames, ratios = ratios, logratios = logratios, 
                  logLik = logLik, deviance = deviance, AIC = AIC, BIC = BIC, 
                  Bonferroni = Bonferroni, null.deviance = ratio.glm$null.deviance,
                  ratios.top = ratios.top, logratios.top = logratios.top, 
                  logLik.top = logLik.top, deviance.top = deviance.top,
                  AIC.top = AIC.top, BIC.top = BIC.top, Bonferroni.top = Bonferroni.top)
      class(out) <- "STEPR"
      return(out)
    }

    # Evaluate stopping criteria
    if (has_criterion && jratio > 1) {
      deciding <- 9999
      if (criterion == "AIC")        deciding <- AIC[jratio] - AIC[jratio - 1]
      if (criterion == "BIC")        deciding <- BIC[jratio] - BIC[jratio - 1]
      if (criterion == "Bonferroni") deciding <- Bonferroni[jratio] - Bonferroni[jratio - 1]  
      
      if (deciding > 0) {
        message(paste("Criterion increases when ", jratio, "-th ratio enters. Stepwise halted.", sep = ""))
        ratios <- ratios[-jratio, , drop = FALSE]
        rationames <- rationames[-jratio]
        logratios <- logratios[, -jratio, drop = FALSE]
        deviance <- deviance[-jratio]
        logLik <- logLik[-jratio]
        AIC <- AIC[-jratio]
        BIC <- BIC[-jratio]
        Bonferroni <- Bonferroni[-jratio]
        break
      }
    }
  }
  
  rownames(ratios) <- rationames
  colnames(ratios) <- c("Numerator", "Denominator")
  colnames(logratios) <- rationames
  rownames(logratios) <- rownames(data)

  out <- list(names = rationames, ratios = ratios, logratios = logratios, 
              logLik = logLik, deviance = deviance, AIC = AIC, BIC = BIC, 
              Bonferroni = Bonferroni, null.deviance = ratio.glm$null.deviance)
  class(out) <- "STEPR"
  return(out)
}
