BAR <- function(data, 
                cols=rainbow(ncol(data)), 
                col.names=colnames(data), 
                row.names=rownames(data),
                order.column=NA, eps=0.5,
                main="", ylab="", 
                ylim=c(0,nrow(data)), xlim=c(0,100), 
                cex=1, truncate=NA) {

  message("Note: Data values are assumed to be closed as percentages (0 to 100)")
  
  data_mat <- as.matrix(data)
  n_rows <- nrow(data_mat)
  n_cols <- ncol(data_mat)

  if(n_rows > 50 || n_cols > 15) {
    warning("This visualization layout is optimized for matrices under 50 rows and 15 columns.")
  }

  # 1. STANDARDIZE TEXT LABELS AND CHARACTER SIZES
  if (!is.na(truncate)) col.names <- substr(col.names, 1, truncate)
  if (is.null(col.names)) col.names <- paste0("Comp", 1:n_cols)
  if (is.null(row.names)) row.names <- as.character(1:n_rows)

  col.char <- nchar(col.names)
  spchar <- 20/10
  spbloc <- 12
  tot.char <- spchar * sum(col.char) + spbloc * n_cols
  
  # Calculate rows and columns safely
  nr.rows  <- max(1, ceiling(tot.char / 100))
  nr.cols  <- ceiling(n_cols / nr.rows)
  
  # 2. RESOLVE SAMPLE ROWS ORDERING SEQUENCES
  neworder <- 1:n_rows
  if (!is.na(order.column)) {
    if (order.column < 1 || order.column > n_cols) stop("Invalid 'order.column' index.")
    neworder <- order(data_mat[, order.column])
  }
  
  longestrowlab <- max(nchar(row.names))
  
  # Dynamically expand bottom margin to comfortably fit the calculated multi-line legend rows
  bottom_mar <- 3 + (nr.rows * 1.5)
  left_mar   <- max(3, 1 + (longestrowlab * 0.5))
  
  par(mar=c(bottom_mar, left_mar, 3, 2), font.lab=2, las=1, cex.lab=1.2, xpd=NA)
  
  # 3. INITIALIZE GRAPHICS DEVICE CANVAS
  plot(0, 0, type="n", ylab=ylab, xlab="", main=main, ylim=ylim, xlim=xlim, 
       bty="n", xaxt="n", yaxt="n")
  
  axis(1, labels=c(0,20,40,60,80,100), at=c(0,20,40,60,80,100), mgp=c(2, 0.6, 0))
  axis(2, tick=FALSE, labels=row.names[neworder], at=seq(n_rows - 0.5, 0.5, -1), 
       las=1, cex.axis=cex)

  # 4. COMPUTE CUMULATIVE SUMS & DRAW SAMPLE PLOT BARS
  data.cum <- cbind(rep(0, n_rows), t(apply(data_mat, 1, cumsum)))
  data.cum[, ncol(data.cum)] <- data.cum[, ncol(data.cum)] + eps
  
  # Adaptive line width scales smoothly to make bars fill the row gaps perfectly
  dynamic_lwd <- max(4, (350 / n_rows))

  for(i in 1:n_rows) {
    irow     <- n_rows + 0.5 - i
    irow.ind <- neworder[i]
    for(j in 1:n_cols) {
      segments(data.cum[irow.ind, j], irow, data.cum[irow.ind, j+1] - eps, irow, 
               col=cols[j], lwd=dynamic_lwd, lend=1)
    }
  }

  # 5. RESTORED SIGNATURE COLOUR BAR LEGEND ENGINE (Safely Formatted)
  jlab <- 1
  for(row in 1:nr.rows) {
    # Isolate active row index sequences
    start_idx <- (nr.cols * (row - 1)) + 1
    end_idx   <- min(nr.cols * row, n_cols)
    if (start_idx > n_cols) break
    
    set.cols <- start_idx:end_idx
    n_row_items <- length(set.cols)
    
    # Generate horizontal coordinates cleanly across the grid space
    x_positions <- seq(3, 93, length.out = n_row_items)
    
    # Calculate vertical drop position based on data maximum limit scale
    # This forces the legend to always sit beautifully below the plot boundary!
    y_pos <- 0 - (row * (ylim[2] / 8)) - (ylim[2] * 0.05)
    
    for(k in 1:n_row_items) {
      if (jlab > n_cols) break
      
      # RESTORED: Draws your exact, elegant color bar segments behind the labels
      segments(x_positions[k], y_pos, x_positions[k] + 4, y_pos, 
               col=cols[jlab], lwd=10, lend=1)
      
      # Annotate the text strings cleanly beside the indicator segments
      text(x_positions[k] + 4.5, y_pos, labels=col.names[jlab], 
           pos=4, offset=0.1, cex=cex * 0.85)
      
      jlab <- jlab + 1
    }
  }
}


