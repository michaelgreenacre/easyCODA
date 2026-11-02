\name{CONCORD}
\alias{CONCORD}
\title{
Concordance coefficient
}
\description{
Computation of Lin's concordance coefficient, with optional rescaling.
}
\usage{
CONCORD(x1, x2, scaled = FALSE)
}
\arguments{
  \item{x1, x2}{
two vectors of same length
}
  \item{scaled}{
if FALSE (default), no rescaling of one of the vectors, giving the regular concordance coefficient; if TRUE, one of the vectors is rescaled to fit the other one, giving a scaled concordance coefficient
}
}
\details{
The function \code{CONCORD} computes the agreement between two vectors, measured by the concordance coefficent; alternatively, it measures the scaled concordance coefficient for  agreement up to a scaling factor. 
}
\value{
 the concordance coefficient 
}
\references{
Lin, L. I.-K. (1989). A concordance correlation coefficient to evaluate reproducibility.
Biometrics 45: 255-268.
}
\author{
Michael Greenacre
}
\seealso{
\code{\link{SUBCO}}
}
\examples{
# measure how close the Kimberlite compositions are to subcompositional coherence 
# using Spearman correlations and a subcomposition of 2/3 of the parts      
data(Kimberlite)
kim <- CLOSE(Kimberlite[,3:24])
set.seed(1)
select <- sample(1:22, 14)
kim.sub <- CLOSE(kim[,select])
kim.cor <- as.dist(cor(kim, method="spearman")[select,select])
kim.sub.cor <- as.dist(cor(kim.sub, method="spearman"))
CONCORD(kim.cor,kim.sub.cor)
}
\keyword{logratio}
