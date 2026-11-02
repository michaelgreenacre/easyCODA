\name{RDA}
\alias{RDA}
\title{
Redundancy analysis
}
\description{
Computation of unweighted or weighted redundancy analysis of a samples-by-parts compositional data table, given a set of covariates.
}
\usage{
RDA(data, cov=NA, nd = NA, weight = FALSE, suprow = NA, row.wt = NA) 
}
\arguments{
  \item{data}{
A data frame or matrix of interval-scale data, e.g. logratios (which are preferably in a list object with weights)
}
 \item{cov}{
List of covariates for constraining solution
}
 \item{nd}{
Number of dimensions for summary output, by default the number of constraining dimensions
}
  \item{weight}{
FALSE (default) for no differential part weighting (i.e., equal weights), TRUE for weights equal to compositional part means, or a user-provided vector of part weights
}
 \item{suprow}{
Indices of rows that are supplementary (passive) points  (NOTE: this option is not implemented in this version)
}
 \item{row.wt}{
Optional user-defined set of positive weights for the rows (samples) (default: equal weights)
}
}
\details{
The function \code{RDA} computes a redundancy analysis of a matrix of interval-scaled data, constrained by a matrix of covariates, using the singular value decomposition. 
The unweighted logratio analysis, with \code{weight=FALSE}, is the default.
If \code{weight = TRUE} (the default) it is assumed that the weights are included in the data object, which comes from one of the logratio functions.
User-specified part weights can be provided using the same \code{weight} option. 

Usually row weights are not specified, they are equal unless intentional weighting of the samples is desired.
Supplementary rows can be declared (also known as passive points) -- these do not contribute to the solution but are positioned on the solution axes.
}
\value{
  \item{sv        }{Singular values}
  \item{nd        }{Number of dimensions in the solution output}
  \item{rownames  }{Row names}
  \item{rowmass   }{Row weights}
  \item{rowdist   }{Row distances to centroid}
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
  \item{covcoord  }{Regression coordinates of constraining variables}
  \item{covnames  }{Names of constraining variables}
  \item{N         }{The data table (usually logratios in this package)}
  \item{cov       }{The table of covariates}
}
\references{
Van den Wollenbergh, A. (1977), Redundancy analysis. An alternative to canonical correlation analysis, Psychometrika 42, 207-219.\cr
Greenacre, M. (2013), Contribution biplots, Journal of Computational and Graphical Statistics 22, 107-122.  \cr
Greenacre, M. (2018, 2026), Compositional Data Analysis in Practice, 1st and 2nd editions, Chapman & Hall / CRC Press.
}
\author{
Michael Greenacre
}
\seealso{
\code{\link{PLOT.RDA}}, \code{\link{CLR}}, \code{\link{PLR}}, \code{\link{ALR}}, \code{\link{DUMMY}}
}
\examples{
# Data set FishMorphology has sex, habitat and mass in first columns, 
# then morphometric data in remaining 26 columns
data(FishMorphology)
sex     <- FishMorphology[,1]
habitat <- FishMorphology[,2]
mass    <- FishMorphology[,3]
fish    <- as.matrix(FishMorphology[,4:29])
# Convert to compositional data matrix
fish    <- CLOSE(fish)
# Compute logarithm of mass and interaction of sex (F/M) and habitat (L/P) categories
logmass <- log(mass)
sexhab  <- 2*(sex-1)+habitat
sexhab.names <- c("FL","FP","ML","MP")
rownames(fish) <- sexhab.names[sexhab]
# Create dummy variables for sexhab and create matrix of covariates
sexhab.Z <- DUMMY(sexhab, catnames=sexhab.names)
vars     <- cbind(logmass, sexhab.Z)
# Perform RDA on centred logratios constrined by vars
fish.rda <- RDA(CLR(fish), cov=vars)
# Plot results (see Appendix C of book for more oprtions)
PLOT.RDA(fish.rda, map="asymmetric", rescale=c(0.02,0.005), group=sexhab, indcat=2:5, 
         groupcols=rainbow(4, start=0.1, end=0.8), grouppchs=rep(19, 4), 
         groupnames=sexhab.names, labelrows=FALSE, ellipse=1, legendpos="topright")	
}
\keyword{multivariate}
