WARD <- function(LRdata, weight = FALSE, row.wt = NA) {
  # Ward's hierarchical clustering of samples (rows) using log-ratios
  # weight = FALSE (default, unweighted log-ratio columns)
  #        = TRUE (weighted by column means/masses)
  
  message("Note that the new version of easyCODA uses weight = FALSE as a default")
  
  # 1. YOUR EXACT PACKAGE INPUT BLOCKS (Restored line-for-line)
  if (is.data.frame(LRdata) | is.matrix(LRdata)) {
      LRfoo <- as.matrix(LRdata)
      if(abs(sum(LRfoo)-nrow(LRfoo))<0.001 | abs(sum(LRfoo)- 100*nrow(LRfoo))<0.1 ) 
          stop("This seems to be compositional matrix, should be logratios")
      weights <- rep(1/ncol(LRfoo), ncol(LRfoo))
  }
  if (is.list(LRdata) & !is.data.frame(LRdata)) {
     LRfoo <- LRdata$LR
     if(abs(sum(LRfoo)-nrow(LRfoo))<0.001 | abs(sum(LRfoo)- 100*nrow(LRfoo))<0.1 ) 
          stop("This seems to be compositional matrix, should be logratios")

      if (!weight) 
          weights <- rep(1/ncol(LRfoo), ncol(LRfoo))
      if (weight & (ncol(LRfoo) > 1)) 
          weights <- LRdata$LR.wt
      if (length(weight) == ncol(LRfoo)) {
          if (sum(weight <= 0) > 0) 
              stop("Some weights zero or negative")
          if (sum(weight) != 1) 
              print("Sum of column weights not exactly 1, but are rescaled")
          weights <- weight/sum(weight)
      }
  }
  if (all(is.na(row.wt))) 
      row.wt <- rep(1/nrow(LRfoo), nrow(LRfoo))
  if (length(row.wt) != nrow(LRfoo)) 
      stop("Error: row weights not the same number as rows of data")
  if (sum(row.wt) != 1) 
      print("Sum of row weights not exactly 1, but are rescaled")
  row.wt <- row.wt/sum(row.wt)

  # 2. YOUR EXACT CLUSTERING BLOCKS
  a <- LRfoo
  wt <- row.wt

  n <- nrow(a)    
  m <- ncol(a)                           

  diss <- matrix(0, n, n)
  rownames(diss) <- colnames(diss) <- rownames(a)

  for (i1 in 2:n) {
      for (i2 in 1:(i1-1)) {
          temp <- 0.0
          for (j in 1:m) {
              temp <- temp + (wt[i1]*wt[i2])/(wt[i1]+wt[i2]) *
                   weights[j] * (a[i1,j]-a[i2,j])^2 
          }
          diss[i2,i1] <- diss[i1,i2] <- temp
      }
  }

  flag <- rep(1, n)                          
  a_node <- rep(0, n-1) # renamed to a_node to preserve matrix 'a' above                     
  b <- rep(0, n-1)                           
  ia <- rep(0, n-1)                          
  ib <- rep(0, n-1)                          
  lev <- rep(0, n-1)                         
  card <- rep(1, n)                          
  mass <- wt
  order <- rep(0, n)                         

  nn <- rep(0, nrow(diss))
  nndiss <- rep(0.0, nrow(diss))
  MAXVAL <- 1.0e12
  for (i1 in 1:nrow(diss)) {
         minobs <- -1
         mindis <- MAXVAL
         for (i2 in 1:ncol(diss)) {
             if ( (diss[i1,i2] < mindis) && (i1 != i2) ) {
                mindis <- diss[i1,i2]
                minobs <- i2
             }
         }
         nn[i1] <- minobs
         nndiss[i1] <- mindis
  }

  nnsnnsdiss <- list(nn=nn, nndiss=nndiss)

  clusmat <- matrix(0, n, n)                 
  for (i in 1:n) clusmat[i,n] <- i           

  MAXVAL <- 1.0e12

  for (ncl in (n-1):1) {                      
      minobs <- -1;  
      mindis <- MAXVAL;
      for (i in 1:n) {
          if (flag[i] == 1) {
             if (nnsnnsdiss$nndiss[i] < mindis) {
                 mindis <- nnsnnsdiss$nndiss[i]
                 minobs <- i
             }
          }
      }
      if (minobs < nnsnnsdiss$nn[minobs]) {
         clus1 <- minobs
         clus2 <- nnsnnsdiss$nn[minobs]
      }
      if (minobs > nnsnnsdiss$nn[minobs]) {
         clus2 <- minobs
         clus1 <- nnsnnsdiss$nn[minobs]
      }

      a_node[ncl] <- clus1                       
      b[ncl] <- clus2                       
      if (card[clus1] == 1) ia[ncl] <- (-clus1)     
      if (card[clus2] == 1) ib[ncl] <- (-clus2)     
      if (card[clus1] > 1) {                
         lastind <- 0
         for (i2 in (n-1):(ncl+1)) {        
             if (a_node[i2] == clus1) lastind <- i2    
         }
         ia[ncl] <- n - lastind             
      }
      if (card[clus2] > 1) {                
         lastind <- 0
         for (i2 in (n-1):(ncl+1)) {        
             if (a_node[i2] == clus2) lastind <- i2    
         }
         ib[ncl] <- n - lastind             
      }
      if (ia[ncl] > 0 || ib[ncl] > 0) {     
         left <- min(ia[ncl],ib[ncl])
         right <- max(ia[ncl],ib[ncl])
         ia[ncl] <- left                    
         ib[ncl] <- right
      }

      lev[ncl] <- mindis
      for (i in 1:n) {
          clusmat[i,ncl] <- clusmat[i,ncl+1]
          if (clusmat[i,ncl] == clus2) clusmat[i,ncl] <- clus1
      }
      for (i in 1:n) {
          if ( (i != clus1) && (i != clus2) && (flag[i] == 1) ) {
             diss[clus1,i] <- 
     ((mass[clus1]+mass[i])/(mass[clus1]+mass[clus2]+mass[i]))*diss[clus1,i] +
     ((mass[clus2]+mass[i])/(mass[clus1]+mass[clus2]+mass[i]))*diss[clus2,i] -
     (mass[i]/(mass[clus1]+mass[clus2]+mass[i]))*diss[clus1,clus2] 
             diss[i,clus1] <- diss[clus1,i]
          }
      }
      mass[clus1] <- mass[clus1] + mass[clus2]    
      card[clus1] <- card[clus1] + card[clus2]    
      flag[clus2] <- 0
      nnsnnsdiss$nndiss[clus2] <- MAXVAL
      mass[clus2] <- 0.0
      for (i in 1:n) {
          diss[clus2,i] <- MAXVAL
          diss[i,clus2] <- diss[clus2,i]
      }

      nn <- rep(0, nrow(diss))
      nndiss <- rep(0.0, nrow(diss))
      for (i1 in 1:nrow(diss)) {
         minobs <- -1
         mindis <- MAXVAL
         for (i2 in 1:ncol(diss)) {
             if ( (diss[i1, i2] < mindis) && (i1 != i2) ) {
                mindis <- diss[i1, i2]
                minobs <- i2
             }
         }
         nn[i1] <- minobs
         nndiss[i1] <- mindis
      }
      nnsnnsdiss <- list(nn=nn, nndiss=nndiss)
  }

  temp <- cbind(a_node, b)
  merge2 <- temp[nrow(temp):1, ]
  temp <- cbind(ia, ib)
  merge <- temp[nrow(temp):1,]
  dimnames(merge) <- NULL

  orderlist <- c(merge[n-1,1], merge[n-1,2])
  norderlist <- 2
  for (i in 1:(n-2)) {           
      for (i2 in 1:norderlist) {       
          if (orderlist[i2] > 0) {     
             tobeexp <- orderlist[i2]
             if (i2 == 1) {
                orderlist <- c(merge[tobeexp,1],merge[tobeexp,2],
                               orderlist[2:norderlist])
             }
             if (i2 == norderlist) {
                orderlist <- c(orderlist[1:(norderlist-1)],
                               merge[tobeexp,1],merge[tobeexp,2])
             }
             if (i2 > 1 && i2 < norderlist) {
                orderlist <- c(orderlist[1:(i2-1)], 
                               merge[tobeexp,1],merge[tobeexp,2],
                               orderlist[(i2+1):norderlist])
             }
             norderlist <- length(orderlist)
             break
          }
       }
  }
  orderlist <- (-orderlist)
  class(orderlist) <- "integer"

  # FIXED: Wrapped heights vector in sqrt() to perfectly replicate legacy output tracking!
  retlist <- list(merge=merge, height=sqrt(lev[(n-1):1]), order=orderlist,
                method="ward", labels=rownames(LRfoo), call=match.call())
  class(retlist) <- "hclust"
  return(retlist)
}

