\name{invSLR}
\alias{invSLR}
\title{
Inverse of full set of amalgamation balances
}
\description{
Given a full set of amalgamation (or summation) balances (SLRs), compute the inverse (i.e. recover the original parts)
}
\usage{
invSLR(SLRdata, part.names=NULL, ratio.names=NULL)
}
\arguments{
  \item{SLRdata}{
  A matrix of amalgamation logratios, one less column than the number of parts
}
 \item{part.names}{
  Part names in the reconstructed compositional data matrix
}
 \item{ratio.names}{
  Definition of the amalgamation logratios
}
}
\details{
The function \code{invSLR} computes the original parts, given the amalgamation logratios (CLRs).
The amalgamation logratios are specified in \code{ratio.names} in the format \code{num/den} where \code{num} and \code{den} are the numerator and denominator amalgamations respectively. 
An amalgamation is specified as \code{"p1&p2&..."}, where \code{p1}, \code{p2}, etc. are the parts summed in the amalgamation.
For example, an SLR of the ratio MnO/(CaO+P2O5) would be names as \code{"MnO/CaO&P2O5"}. 
If the SLRs were created using gunction \code{SLR}, then the ratio.names are in their names -- see example below.
}
\value{
  \item{parts}{
  The reconstructed parts (they add up to 1)
  }
}
\references{
Aitchison, J. (1986), The Statistical Analysis of Compositional Data, Chapman & Hall.   \cr
Greenacre, M. (2020), Amalgamations are valid in compositional data analysis,
                      can be used in agglomerative clustering, and their
                      logratios have an inverse transformation.
                      Applied Computing and Geosciences, 5: 100017. Open access.\cr
Greenacre, M. (2018, 2026), Compositional Data Analysis in Practice, 1st and 2nd editions, Chapman & Hall / CRC Press.
}
\author{
Michael Greenacre
}
\seealso{
\code{\link{SLR}}, \code{\link{LR.VAR}}
}
\examples{
data(Vegetables)
# compute two SLRs, logs of Carbohydrate / (Protein+Fat)), and Protein/Fat
veg.SLR <- cbind(SLR(Vegetables, numer=2, denom=c(1,3))$LR, SLR(Vegetables, numer=1, denom=3)$LR)
# invert back to original parts (parts closed to sum to 1)
invSLR(veg.SLR, part.names=colnames(Vegetables), ratio.names=colnames(veg.SLR))
}
\keyword{logratio}
