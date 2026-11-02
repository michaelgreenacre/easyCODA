\name{invALR}
\alias{invALR}
\title{
Inverse of additive logratios
}
\description{
 Given additive logratios (ALRs) with respect to a specified part, compute the inverse (i.e. original parts)
}
\usage{
invALR(ALRdata, part.names=NULL, denom=NA)
}
\arguments{
  \item{ALRdata}{
A matrix of additive logratios (ALRs) with respect to a specified part)
}
 \item{part.names}{
  Part names in the reconstructed compositional data matrix
}
  \item{denom}{
   The index of the denominator used in the computation of the ALRs (default: last part))
}
}
\details{
The function \code{invALR} computes the original parts, given the additive logratios (ALRs)
}
\value{
  \item{parts}{
  The reconstructed parts (they add up to 1)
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
\code{\link{ALR}}, \code{\link{PLR}}, \code{\link{CLR}}, \code{\link{invCLR}}, \code{\link{LR.VAR}}
}
\examples{
data(Vegetables)
# compute additive logratios with respect to second part
veg.ALR <- ALR(Vegetables, denom=2)$LR
# recover original parts (to get same order, specify the denominator used originally)
invALR(veg.ALR, part.names=colnames(Vegetables), denom=2)
}
\keyword{logratio}
