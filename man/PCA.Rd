\name{PCA}
\alias{PCA}
\title{
Principal component analysis
}
\description{
Computation of unweighted or weighted principal component analysis of a matrix of interval-scale data (e.g., a matrix of logratios).
}
\usage{
PCA(data, nd = 2, weight = FALSE, row.wt = NA, suprow = NA, msg = TRUE)
}
\arguments{
  \item{data}{
A matrix of interval-scale data, or logratio object from functions \code{ALR}, \code{CLR} or \code{LR}
}
 \item{nd}{
Number of dimensions for summary solution if not 2 (default)
}
  \item{weight}{
FALSE (default) for no differential part weighting (i.e., equal weights), TRUE for weights equal to compositional part means, or a user-provided vector of part weights
}
 \item{row.wt}{
Optional user-defined set of positive weights for the rows (samples) (default: equal weights)
}
 \item{suprow}{
Indices of rows that are supplementary points
}
 \item{msg}{
TRUE (default) for printing a message to users to remind them that the new default is \code{weight=FALSE}
}
}
\details{
The function \code{PCA} computes an unstandardized principal component analysis, based on the singular value decomposition, of a matrix of interval-scale data, usually a matrix of logratios in the context of this package (but it can be used for general data as well). 
Thr unweighted option \code{weight = FALSE} is the default, weights can be specified, either the part means using the \code{weight=TRUE} option a set of weights provided by the user.

User-specified weights can also be supplied for the rows.
Usually row weights are not specified, and are equal unless intentional weighting of the samples is desired. 

Supplementary rows can be declared (also known as passive points) -- these do not contribute to the solution but are positioned on the solution axes.  }

\value{
  \item{sv        }{Singular values}
  \item{nd        }{Dimenson of the solution}
  \item{rownames  }{Row names}
  \item{rowmass   }{Row weights}
  \item{rowdist   }{Row logratio distances to centroid}
  \item{rowinertia}{Row variances}
  \item{rowcoord  }{Row standard coordinates}
  \item{rowpcoord }{Row principal coordinates}
  \item{rowsup    }{Indices of row supplementary points}
  \item{colnames  }{Column names}
  \item{colmass   }{Column weights}
  \item{coldist   }{Column logratio distances to centroid}
  \item{colinertia}{Column variances}
  \item{colcoord  }{Column standard coordinates}
  \item{colpcoord }{Column principal coordinates}
  \item{N         }{The data table}
}
\references{
Aitchison, J. and Greenacre, M. (2002), Biplots of compositional data, Applied Statistics 51, 375-392.\cr
Greenacre, M. (2010), Biplots in Practice, BBVA Foundation, Bilbao. Free download from www.multivariatestatistics.org
Greenacre, M., Groenen, P.J.F., Hastie, T., Iiodice d'Enza, A., Markos, A. and Tuzilhina, E. (2022), Principal component analysis, Nature Reeviews Methods Primer 2, 101.)
}
\author{
Michael Greenacre
}
\seealso{
\code{PLOT}
}
\examples{
# compute pairwise logratios of Vegetables data set
data("Vegetables")
veg.LR <- PLR(Vegetables)
# unweighted PCA biplot of the results
veg.pca <- PCA(veg.LR$LR)
PLOT(veg.pca, map="asymmetric")
}
\keyword{multivariate}
