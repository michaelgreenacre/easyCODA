PLOT.RDA <- function(obj,
                          map="symmetric",
                          indcat=NA,
                          rescale=1,
                          dim=c(1,2),
                          axes.inv=c(1,1), 
                          main="", 
                          arrows=TRUE,
                          most=FALSE,
                          type= "wa",
                          cols=c("blue","red","forestgreen"),
                          colarrows=c("pink","lightgreen"),
                          cexs=c(0.8,0.8,0.8),
                          fonts=c(2,4,4),
                          group=NA,
                          groupnames=NA,
                          groupcols=NA,
                          grouppchs=NA, 
                          legendpos=NA, 
                          ellipse=NA,
                          conf=0.95,
                          labelrows=TRUE) {
  
  # 1. STANDARDIZE THE TWO-ELEMENT RESCALE PARAMETER STRICTLY
  if (length(rescale) == 1) rescale <- c(rescale, rescale)
  
  vars <- obj$cov
  var.ind <- 1:ncol(vars)
  if (ncol(vars) == length(indcat)) var.ind <- NA
  if ((ncol(vars) > length(indcat)) && !is.na(indcat[1])) var.ind <- (1:ncol(vars))[-indcat]

  # 2. MATCH AND SAFE-EXTRACT TARGET ROW COORDINATES (WITH DIMENSION SUBSET)
  if (type == "wa") {
    raw_rows <- if (!is.null(obj$rowpcoord_wa)) obj$rowpcoord_wa[, dim, drop = FALSE] else obj$rowcoord_wa[, dim, drop = FALSE]
  } else {
    raw_rows <- obj$rowpcoord[, dim, drop = FALSE]
  }
  
  # Crucial: Apply axis inversions to row points to preserve alignment
  obj.rpc <- t(t(raw_rows) * axes.inv)

  # 3. CONVERT MATRIX MULTIPLICATIONS TO ELEMENT-WISE VECTOR SCALING
  obj.csc   <- t(t(obj$colcoord[, dim, drop = FALSE]) * axes.inv)
  obj.cpc   <- t(t(obj.csc) * obj$sv[dim])
  obj.ccc   <- obj.csc * sqrt(obj$colmass)

  # Extract and invert covariate regression vectors
  obj.cvcrd <- t(t(obj$covcoord[, dim, drop = FALSE]) * axes.inv)

  if (map == "symmetric")    obj.crd <- obj.cpc
  if (map == "asymmetric")   obj.crd <- obj.csc
  if (map == "contribution") obj.crd <- obj.ccc

  # 3b. INCLUDE ONLY MOST CONTRIBUTING IF most=TRUE
  col_include <- rep(TRUE, nrow(obj.ccc))
  if(most) {
    for(j in 1:nrow(obj.ccc)) {
      col_include[j] <- (obj.ccc[j,dim[1]]^2 > 1/nrow(obj.ccc)) | (obj.ccc[j,dim[2]]^2 > 1/nrow(obj.ccc))
    }
  }

  # 4. COMPUTE THE DYNAMIC INTER-ELEMENT ARROW SCALING PROFILE (covscale)
  active_cv <- obj.cvcrd[var.ind, , drop = FALSE]
  covmax1 <- max(abs(active_cv[, 1]))
  covmax2 <- max(abs(active_cv[, 2]))
  colmax1 <- max(abs(obj.crd[, 1]))
  colmax2 <- max(abs(obj.crd[, 2]))
  
  covscale <- 0.8 * max(colmax1 / covmax1, colmax2 / covmax2)
  
  # 5. GENERATE FINAL COVARIATE SCATTER OBJECT ARRAYS
  final_cov_arrows <- rescale[2] * covscale * obj.cvcrd[var.ind, , drop = FALSE]

  # Process and construct categorical indicator cluster centroids
  cov.catcoord <- NULL
  if (!is.na(indcat[1])) {
    Z_cat <- as.matrix(obj$cov[, indcat, drop = FALSE])
    cov.catcoord <- t(Z_cat) %*% obj.rpc / colSums(Z_cat)
  }

  # 6. DEFENSIVE BOUNDING BOX GENERATION (Includes rows, columns, AND arrows)
  points_to_bound <- rbind(obj.rpc, rescale[1] * obj.crd[col_include, , drop = FALSE])
  if (!all(is.na(var.ind)))  points_to_bound <- rbind(points_to_bound, final_cov_arrows)
  if (!is.null(cov.catcoord)) points_to_bound <- rbind(points_to_bound, cov.catcoord)
  
  # Calculate ordination variance percentages axes slices labels
  tot_sv2  <- sum(obj$sv^2)
  perc.hor <- 100 * obj$sv[dim[1]]^2 / tot_sv2
  perc.ver <- 100 * obj$sv[dim[2]]^2 / tot_sv2

  # Safe check: If user wants labels but names don't exist, fallback to indices
  if (labelrows && is.null(obj$rownames)) {
    warning("Object does not contain '$rownames'. Falling back to numeric row indices.")
    plot_rownames <- 1:nrow(obj.rpc)
  } else {
    plot_rownames <- if (!is.null(obj$rownames)) obj$rownames else 1:nrow(obj.rpc)
  }
  plot_colnames <- if (!is.null(obj$colnames)) obj$colnames else 1:nrow(obj.crd)

  # Dynamic rounding scale picker
  max_val <- max(abs(points_to_bound))
  round_digits <- if(max_val < 0.01) 4 else if(max_val < 0.1) 3 else 2

  # 7. RUN COMPREHENSIVE NATIVE TRIPLOT CANVAS DEVICE
  old_options <- options(scipen = 10)
  on.exit(options(old_options)) 
  
  plot(1.05 * points_to_bound, type = "n", asp = 1, 
       xlab = paste("RDA dimension ", dim[1], " (", round(perc.hor, 1), "%)", sep = ""), 
       ylab = paste("RDA dimension ", dim[2], " (", round(perc.ver, 1), "%)", sep = ""),
       xaxt = if (rescale[1] == 1) "s" else "n", 
       yaxt = if (rescale[1] == 1) "s" else "n", 
       main = main)

  if (rescale[1] != 1) {
    axis(1, col = cols[1], col.ticks = cols[1], col.axis = cols[1])
    axis(2, col = cols[1], col.ticks = cols[1], col.axis = cols[1])
    
    ticks3 <- axTicks(3)
    ticks4 <- axTicks(4)
    axis(3, at = ticks3, labels = format(round(ticks3 / rescale[1], round_digits), nsmall = round_digits), 
         col = cols[2], col.ticks = cols[2], col.axis = cols[2])
    axis(4, at = ticks4, labels = format(round(ticks4 / rescale[1], round_digits), nsmall = round_digits), 
         col = cols[2], col.ticks = cols[2], col.axis = cols[2])
  }
  
  abline(h = 0, v = 0, col = "gray", lty = 2)

  # 9. COMPOSITIONAL ELLIPSES ACCENT GENERATOR
  if (!is.na(ellipse)) {
    if (!requireNamespace("ellipse", quietly = TRUE)) {
      stop("The 'ellipse' package must be installed and loaded to display confidence ellipses.")
    }
#    if (!requireNamespace("easyCODA", quietly = TRUE)) {
#      stop("The 'easyCODA' package must be installed and loaded to access CIplot_biv function.")
#    }   
    set.seed(123)
    CIplot_biv(obj.rpc[, 1], obj.rpc[, 2], group = group, groupcols = rep("white", length(groupcols)), 
               add = TRUE, cex = 0.8, shownames = FALSE, shade = TRUE, 
               alpha.f = 0.5, alpha = conf, ellipse = ellipse)
    set.seed(123)
    CIplot_biv(obj.rpc[, 1], obj.rpc[, 2], group = group, groupcols = groupcols, 
               add = TRUE, shade = TRUE, cex = 0.8, shownames = FALSE, alpha = conf,
               ellipse = ellipse)
    set.seed(123)
    CIplot_biv(obj.rpc[, 1], obj.rpc[, 2], group = group, groupcols = groupcols, 
                 add = TRUE, cex = 0.8, groupnames = groupnames, alpha = conf,
                 ellipse = ellipse)
  }
  
  # 8. RENDER GEOMETRIC DATA TRIPLOT LAYER MAPS
  if (map != "symmetric" && arrows) {
    arrows(0, 0, 0.95 * rescale[1] * obj.crd[col_include, 1], 0.95 * rescale[1] * obj.crd[col_include, 2], 
           length = 0.1, angle = 10, col = colarrows[1], lwd = 2)
  }
  
  if (!all(is.na(var.ind))) {
    arrows(0, 0, 0.95 * final_cov_arrows[, 1], 0.95 * final_cov_arrows[, 2], 
           length = 0.1, angle = 10, col = colarrows[2], lwd = 2)
  }

  # Render Row Points / Labels Text Layer
  if (labelrows) {
    if (all(is.na(groupcols))) {
      text(obj.rpc, labels = plot_rownames, col = cols[1], font = fonts[1], cex = cexs[1])
    } else {
      text(obj.rpc, labels = plot_rownames, col = groupcols[group], font = fonts[1], cex = cexs[1])
    }
  } else {
    # RESTORED COMPLETE SYMBOLS RENDER LAYER
    if (all(is.na(groupcols)) && all(is.na(grouppchs))) {
      points(obj.rpc, pch = 1, col = cols[1], cex = cexs[1])
    } else if (!all(is.na(groupcols)) && all(is.na(grouppchs))) {
      points(obj.rpc, pch = 1, col = groupcols[group], cex = cexs[1])
    } else if (all(is.na(groupcols)) && !all(is.na(grouppchs))) {
      points(obj.rpc, pch = grouppchs, col = cols[1], cex = cexs[1])
    } else if (!all(is.na(groupcols)) && !all(is.na(grouppchs))) {
      points(obj.rpc, pch = grouppchs[group], col = groupcols[group], cex = cexs[1])
    }
  }
  
  # RESTORED: Render final text layouts for components labels (Using col_include)
  text(rescale[1] * obj.crd[col_include, , drop = FALSE], labels = plot_colnames[col_include], 
       col = cols[2], font = fonts[2], cex = cexs[2])
  
  # RESTORED: Render continuous environmental regression vector direction names
  if (!all(is.na(var.ind))) {
    text(final_cov_arrows[, 1], final_cov_arrows[, 2], labels = obj$covnames[var.ind], 
         col = cols[3], cex = cexs[3], font = fonts[3])
  }
  
  # RESTORED: Render categorical variable cluster centroids
  if (!is.null(cov.catcoord)) {
    text(cov.catcoord[, 1], cov.catcoord[, 2], labels = obj$covnames[indcat], 
         col = groupcols, cex = cexs[3], font = fonts[1])
  }
  
  # RESTORED: Render final map tracking labels block legend
  if (!all(is.na(legendpos))) {
    legend_pch <- if (labelrows) NULL else (if (all(is.na(grouppchs))) 1 else grouppchs)
    legend(legendpos, legend = groupnames, pch = legend_pch, col = groupcols, text.col = groupcols, cex = 0.8)
  }
}

