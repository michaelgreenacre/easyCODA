\name{CIplot_uni}
\alias{CIplot_uni}
\title{
Univariate confidence plots 
}
\description{
Draws univariate confidence plots of single variables
}
\usage{
CIplot_uni(data, group=NA, names=colnames(data), group.order=NA, 
           cols=rainbow(ncol(data)), ylim=c(NA,NA), cex=1, 
           pch=rep(21, ncol(data)), fg=rainbow(ncol(data)), bg="white", 
           shade=FALSE, alpha.f=0.2, horizon=FALSE, nperm=1000, 
           conf=0.5, CONF=0.95, thin=1, end=1, main="", ylab="") 
}
\arguments{
  \item{data}{
matrix with data in columns (if not a matrix, then it is a vector with corresponding grouping variable group)
}
  \item{group}{
Grouping variable (if data is a vector)
}
 \item{names}{
labels for variables; if data is a matrix then by default the column names of data
}
 \item{group.order}{
group names in order preferred in plot
}
 \item{cols}{
Vector of colours for different variables (or groups)
}
 \item{ylim}{
Possible new y-limits for plot (after seeing first attempt at plotting))
}
  \item{cex}{
Expansion factor for symbols
}
 \item{pch}{
alternative set of symbols for samples, otherwise small filled circles (pch=21)
}
 \item{fg}{
colours for symbols 
}
 \item{bg}{
colours for possible fill colour
}
 \item{shade}{
=\code{TRUE} for ellipse shading (default=\code{FALSE})
}
  \item{alpha.f}{
shading factor, by default=0.2 (should be between 0 and 1)
}
  \item{horizon}{
TRUE if horizontal gray dashed lines required at "nice" y-values, not implemented yet
}
  \item{nperm}{
number of replicates for bootstrap sampling (default is 1000)
}
  \item{conf}{
confidence level for box, default 50\% (0.5)
}
 \item{CONF}{
confidence level for whiskers, default 95\% (0.95)
}
  \item{thin}{
by default=1, adjust for fatter or thinner boxes
}
  \item{end}{
by default=1, adjust for wider or narrower ends of whiskers
}
  \item{main}{
title for figure
}
 \item{ylab}{
y-axis label
}
}
\details{
The function \code{CIplot_uni} plots univariate confidene intervals, called confidence plots, using bootstrapping.
It is mainly for plotting several confidence plots alongside one another. These could be based on different variables in the columns of a matrix or groups of variables defined on a single vector.  The package \code{boot} is required.
}
\references{
Greenacre, M. (2016), Data reporting and visualization in ecology, Polar Biology, 39:2189-2205.
}
\author{
Michael Greenacre
}
\seealso{
\code{\link{DOT}}, \code{\link{BAR}}, \code{\link{CIplot_biv}}
}
\examples{
# Generate two normal variables in three groups with different means
# Means (1,0), (0,1) and (0,0)
means  <- matrix(c(1,0,0,1,0,0), ncol=3)
data   <- matrix(nrow=300, ncol=2)
groups <- sample(rep(c(1,2,3), 100))
for(i in 1:300) data[i,] <- rnorm(c(1,1), mean=means[,groups[i]])
# Confidence plots of first and second variable, with shading
require(boot)
CIplot_uni(data[,1], group=groups, shade=TRUE, ylim=c(-0.5,1.5), main="First variable")
CIplot_uni(data[,2], group=groups, shade=TRUE, ylim=c(-0.5,1.5), main="Second variable")
}
\keyword{visualization}
