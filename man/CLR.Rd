\name{CLR}
\alias{CLR}
\title{
Centred logratios
}
\description{
Computation of centred logratios (CLRs).
}
\usage{
CLR(data, weight = FALSE, stats = FALSE)
}
\arguments{
  \item{data}{
A compositional data frame or matrix 
}
  \item{weight}{
Logical indicating if varying weights are returned(default:\code{FALSE}, for unweighted (i.e. equal weights)). If \code{TRUE}, weights eequal to compositional means are returned. Alternatively a set of positive weights can be specified.
}
 \item{stats}{
Logical indicating if means, variances and total variance of the ALRs are returned (default:\code{FALSE})
}
}
\details{
The function \code{CLR} computes the set of centred logratios (CLRs). 
}
\value{
  \item{LR}{
  The centred logratios (CLRs)
  }
  \item{LR.wt}{
  The weights assigned to the CLRs
  }
  \item{part.names}{
  The part names in the data, i.e. column names 
  }
  \item{part.wt}{
  The part weights 
  }
  \item{means}{
  The means of the ALRs (only returned if \code{stats = TRUE})
  }
  \item{vars}{
  The variances of the ALRs (only returned if \code{stats = TRUE})
  }
  \item{totvar}{
  The total variance of the ALRs (only returned if \code{stats = TRUE})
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
\code{\link{invCLR}}, \code{\link{ALR}}, \code{\link{invALR}}, \code{\link{PLR}}, \code{\link{LR.VAR}}
}
\examples{
data(Vegetables)
CLR(Vegetables, stats=TRUE)
}
\keyword{logratio}
