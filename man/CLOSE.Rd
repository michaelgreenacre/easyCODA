\name{CLOSE}
\alias{CLOSE}
\title{
Closure of rows of compositional data matrix
}
\description{
This function closes (or normalizes) the rows of a compositional data matrix, resulting in rows summing to 1.
}
\usage{
CLOSE(x)
}
\arguments{
  \item{x}{
Compositional data matrix.
}
}
\details{
Compositional data carry relative information. It is sometimes required to close the data so that each row of observations sums to 1.
The function \code{CLOSE} performs the closure.
}
\value{
The closed compositional data matrix.
}
\references{
Greenacre, M. (2018, 2026), Compositional Data Analysis in Practice, 1st and 2nd editions, Chapman & Hall / CRC. \cr
}
\author{
Michael Greenacre
}
\examples{
# column means of original data set and closed data
data(RomanCups)
apply(RomanCups, 2, mean)
cups <- CLOSE(RomanCups)
apply(cups, 2, mean)
}


