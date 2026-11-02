\name{PLR}
\alias{PLR}
\title{
All pairwise logratios
}
\description{
Computation of all pairwise logratios.
}
\usage{
PLR(data, ordering=1:ncol(data), weight=FALSE, stats=FALSE)
}
\arguments{
  \item{data}{
A compositional data frame or matrix 
}
  \item{ordering}{
A permutation of the columns (default: the original ordering) 
}
  \item{weight}{
Logical indicating if varying weights are returned (default:\code{FALSE} unweighted, i.e. equal weights ared returned). If \code{TRUE}, weights proportional to compositional averages are returned. Alternatively a set of positive weights can be specified.
}
 \item{stats}{
Logical indicating if means, variances and total variance of the ALRs are returned (default:\code{FALSE})
}
}
\details{
The function \code{PLR} computes the complete set of pairwise logratios, in the order [1,2], [1,3], [2,3], [1,4], [2,4], [3,4], etc. 
}
\value{
  \item{LR}{
  The pairwise logratios as columns of a data matrix
  }
  \item{LR.wt}{
  The weights assigned to the respective logratios
  }
    \item{part.names}{
  The part names in the data, i.e. column names 
  }
  \item{part.wt}{
  The part weights 
  }
  \item{means}{
  The means of the PLRs (only returned if \code{stats = TRUE})
  }
  \item{vars}{
  The variances of the ALRs (only returned if \code{stats = TRUE})
  }
  \item{totvar}{
  The total variance of the ALRs (only returned if \code{stats = TRUE}
  }
}
\references{
Aitchison, J. (1986), The Statistical Analysis of Compositional Data, Chapman & Hall. \cr 
Greenacre, M. (2018, 2026), Compositional Data Analysis in Practice, 1st and 2nd editions, Chapman & Hall / CRC Press.
}
\author{
Michael Greenacre
}
\seealso{
\code{\link{ALR}}, \code{\link{invALR}}, \code{\link{CLR}}, \code{\link{invCLR}}, \code{\link{LR.VAR}}
}
\examples{
data(Vegetables)
PLR(Vegetables)
}
\keyword{logratio}