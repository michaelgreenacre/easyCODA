\name{chiPower}
\alias{chiPower}
\title{
The chiPower transformation
}
\description{
Transformation of compositional data with power transformation and chi-square normalization.
}
\usage{
chiPower(X, close=TRUE, power=1, chi=TRUE, BoxCox=TRUE, CLR=TRUE)
}
\arguments{
  \item{X}{
the compositional data matrix
}
  \item{close}{
close the data after powering; default is TRUE
}
  \item{power}{
power of the transformation; default is 1 (no powering)
}
  \item{chi}{
apply chi-square normalization; default is TRUE
}
  \item{BoxCox}{
apply Box-Cox style of transformation; default is TRUE
}
  \item{CLR}{
translate columns so that convergence is to CLR transformation; default is TRUE
}
}
\details{
The function \code{chiPower} generates the chiPower transformation to new variables 
  as alternatives to logratios, with the advantage that these new variables converge
  to centred logratios as the power decreases (for positive data). This transformation
  is convenient for data with zeros, but then the power needs to be monitored.
}
\value{
 new chiPower-transformed variables
}
\references{
Greenacre, M. (2024). The chiPower transformation: a valid alternative to logratio
transformations in compositional data analysis.
Advances in Data Analysis and Classification, 
https://doi.org/10.1007/s11634-024-00600-x
}
\author{
Michael Greenacre
}
\seealso{
\code{\link{CLR}}
}
\examples{
# transform a compositional data set to chiPower variables   
data(Kimberlite)
kim <- CLOSE(Kimberlite[,3:24])
kim.chiP <- chiPower(kim)
}
\keyword{transform}
