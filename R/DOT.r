DOT <- function(data, cols=NA, names=NA, group=NA, pch=NA, horizon=FALSE, jitter=1, 
                xscale=NA, xscalefac=1, yaxis=TRUE, shownames=TRUE, main="", ylab="", 
                xlim=c(NA,NA), ylim=c(NA, NA), cex=1)
{
  # Standardize primary data matrix conversion
  data_mat <- as.matrix(data)
  
  # 1. RESOLVE STATE VARIABLES AND CONDITIONAL PROFILE HOOKS
  has_groups <- !all(is.na(group))
  has_xlim   <- !all(is.na(xlim))
  has_ylim   <- !all(is.na(ylim))
  has_xscale <- !all(is.na(xscale))

  # Compute number of groups if requested
  if (has_groups) {
    # Convert groups explicitly to character strings to eliminate logical cross-matching bugs
    groups_str <- as.character(group)
    unique_groups <- unique(groups_str)
    ngroups <- length(unique_groups)
  }

  # Establish target x-axis limits and horizontal scaling grids
  if (!has_xlim) {
    if (!has_groups) {
      xrange <- c(0, ncol(data_mat) + 1)
      xscale_vec <- xscalefac * (1:ncol(data_mat))
    } else {
      xrange <- c(0, ngroups + 1)
      xscale_vec <- xscalefac * (1:ngroups)
    }
  } else {
    xrange <- xlim
    xscale_vec <- if (has_xscale) xscale else xscalefac * (1:(if(has_groups) ngroups else ncol(data_mat)))
  }

  # Establish target y-axis limits safely
  if (!has_ylim) {
    yrange <- max(data_mat, na.rm = TRUE) - min(data_mat, na.rm = TRUE)
    if (yrange == 0) yrange <- 1 # Protection against single constant column entries
    ylim <- c(min(data_mat, na.rm = TRUE), max(data_mat, na.rm = TRUE) + 0.05 * yrange)
  }

  # 2. SEPARATE AND FORMAT TARGET MATRIX ARRAYS (DATA)
  if (!has_groups) {
    DATA <- data_mat
    if (all(is.na(names))) {
      names <- colnames(data_mat)
      if (is.null(names)) names <- paste0("Var", 1:ncol(data_mat))
    }
  } else {
    # Build group-sliced matrix matching maximum sub-table capacities
    group_counts <- table(groups_str)
    DATA <- matrix(NA, nrow = max(group_counts), ncol = ngroups)
    colnames(DATA) <- unique_groups
    
    for (j in 1:ncol(DATA)) {
      # FIXED: Forces character string subset matching to bypass factor/numeric class traps
      foo <- data_mat[groups_str == colnames(DATA)[j]] 
      DATA[1:length(foo), j] <- foo
    }
    
    if (all(is.na(names))) names <- colnames(DATA)
    if (all(is.na(cols))) cols <- rainbow(ncol(DATA))
    if (length(pch) == 1 && is.na(pch)) pch <- rep(19, ncol(DATA))
  }

  # 3. SET DISPLAY GRAPHICS DEFAULTS AND PALETTES
  if (all(is.na(cols))) cols <- rainbow(ncol(DATA))
  if (all(is.na(pch)))  pch <- rep(19, ncol(DATA))
  if (length(pch) < ncol(DATA)) pch <- rep(pch, length.out = ncol(DATA))
  if (length(cols) < ncol(DATA)) cols <- rep(cols, length.out = ncol(DATA))

  # Establish R plotting parameters layout
  par(mar = c(4, 4.2, 3, 1), font.lab = 2, las = 1, cex.lab = 1.2)
  
  # Initialize the clean canvas device
  plot(0, 0, type = "n", xlim = xrange, ylim = ylim, xaxt = "n", yaxt = "n", bty = "n", 
       xlab = "", main = main, ylab = ylab)
  
  if (yaxis) axis(2)
  
  # Conditional group/labels text generation
  display_labels <- if (shownames) names else rep("", length(names))
  axis(1, at = xscale_vec, labels = display_labels, tick = FALSE, font = 2, col.axis = "black")
  
  # 4. HORIZONTAL HORIZON LINES ACCENT GENERATOR (Clean placeholder solution)
  if (horizon) {
    grid_ticks <- axTicks(2)
    abline(h = grid_ticks, col = "lightgray", lty = "dashed")
  }

  # 5. CORE JITTERED TEXT & DATA SYMBOLS PLOTTING ENGINE
  for (j in 1:ncol(DATA)) {
    foodata <- DATA[!is.na(DATA[, j]), j]
    if (length(foodata) == 0) next
    
    footab <- table(foodata)
    yval   <- as.numeric(names(footab))
    
    for (i in 1:length(yval)) {
      count_at_y <- footab[[i]]
      
      if (count_at_y == 1) {
        points(xscale_vec[j], yval[i], pch = pch[j], col = cols[j], cex = cex)
      } else if (count_at_y > 1) {
        # Calculate dynamic spreading scale offset indices
        spread_idx <- 1:count_at_y
        centered_spread <- spread_idx - mean(spread_idx)
        
        # Jitter width adapts smoothly to prevent points clustering on dense subsets
        jitter_step <- centered_spread * 0.04 * jitter
        x_positions <- xscale_vec[j] + jitter_step
        
        points(x_positions, rep(yval[i], length(x_positions)), 
               pch = pch[j], col = cols[j], cex = cex)
      } 
    }
  }
}
