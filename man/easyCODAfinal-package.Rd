\name{easyCODA-package}
\alias{easyCODApackage}
\docType{package}
\title{
\packageTitle{easyCODA}
}
\description{
\packageDescription{easyCODA}
}
\details{
The DESCRIPTION file:
\packageDESCRIPTION{easyCODA}
\packageIndices{easyCODA}
}
\author{
\packageAuthor{easyCODA}

Maintainer: \packageMaintainer{easyCODA}
}
\references{
Greenacre, Michael (2018, 2026) Compositional Data Analysis in Practice, 1st and 2nd editions. Chapman & Hall / CRC Press
}
\keyword{package}
\seealso{
\code{\link[ca]{ca}}
}
\examples{
# Roman cups glass compositions
# Notice that from version 0.50 of easyCODA onwards, coinciding with the 
# 2nd edition of COmpositional Data Analysis in Practice, the function default 
# is now weight = FALSE for unweighted analysis (i.e., equally weighted parts) 
data(RomanCups)
# unweighted logratio analysis
cups.ulra <- LRA(RomanCups)
PLOT(cups.ulra)
# weighted logratio analysis
cups.wlra <- LRA(RomanCups, weight=TRUE)
PLOT(cups.wlra)
}
