\name{LR.VAR}
\alias{LR.VAR}
\title{
Total logratio variance
}
\description{
Computation of total (weighted)logratio variance.
}
\usage{
LR.VAR(LRdata, row.wt = NA, weight=FALSE, vars=FALSE)
}
\arguments{
  \item{LRdata}{
Matrix of logratios, either a vector or preferably the logratio object resulting from one of the functions ALR, CLR or PLR 
}
  \item{row.wt}{
Optional set of row weights (default: equal weights)
}
  \item{weight}{
Logical indicating if parts are weighted or not (default: \code{FALSE} for unweighted (i.e., equal weights)). If \code{TRUE}, parts are weighted by compositional means. Alternatively a set of positive weights can be specified.
}
  \item{vars}{
If \code{TRUE}, output individual variances as well (default: \code{FALSE})
}
}
\details{
The function \code{LR.VAR} computes the sum of the logratio variances provided as input, using the weights in the logratio data object. 
}
\value{
  \item{LRtotvar}{
  The total logratio variance
  }
  \item{LRvars}{
  (optional, if vars=TRUE, the individual logratio variances composing the total)
  }
}
\references{
Aitchison, J. (1986), The Statistical Analysis of Compositional Data, Chapman & Hall.  \cr
Greenacre, M. (2018, 2026), Compositional Data Analysis in Practice, 1st and 2nd editions, Chapman & Hall / CRC Press.
}
\author{
Michael Greenacre
}
\seealso{
\code{\link{PLR}}, \code{\link{ALR}}, \code{\link{CLR}}
}
\examples{
data(RomanCups)
# These give identical total weighted logratio variances
LR.VAR(CLR(RomanCups, weight=TRUE))
LR.VAR(PLR(RomanCups, weight=TRUE))
# Summing over all sets of ALRs gives twice the total variance
totvar <- 0
for(j in 1:ncol(RomanCups)) 
    totvar <- totvar + suppressMessages(LR.VAR(ALR(RomanCups, denom=j, weight=TRUE)))
totvar/2
}
\keyword{logratio}
