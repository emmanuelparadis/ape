\name{write.nexus}
\alias{write.nexus}
\title{Write Tree File in Nexus Format}
\usage{
write.nexus(..., file = "", translate = TRUE, digits = 10,
            translate.nodes = FALSE)
}
\arguments{
  \item{\dots}{either (i) a single object of class \code{"phylo"}, (ii) a
    series of such objects separated by commas, or (iii) a list
    containing such objects.}
  \item{file}{a file name specified by either a variable of mode character,
    or a double-quoted string; if \code{file = ""} (the default) then the
    tree is written on the standard output connection.}
  \item{translate}{a logical, if \code{TRUE} (the default) a translation
    of the tip labels is done which are replaced in the parenthetic
    representation with tokens.}
  \item{digits}{a numeric giving the number of digits used for printing
    branch lengths. For negative numbers no branch lengths are printed.}
  \item{translate.nodes}{by default only the tip labels are translated
    as tokens. If the node labels of the tree(s) are also taxon names,
    if can swith this option to \code{TRUE} to add them to the TRANSLATE
    block of the NEXUS file (ignored if \code{translate = FALSE})}
}
\description{
  This function writes trees in a file with the NEXUS format.
}
\details{
  Until \pkg{ape} version 5.8-1, if several trees are given, they must
  all have the same tip labels. From \pkg{ape} 5.9, there is no such
  restriction and any collection of trees can be written.

  If among the objects given some are not trees of class \code{"phylo"},
  they are simply skipped and not written in the file.

  See \code{\link{write.tree}} for details on how tip (and node) labels
  are checked before being printed.
}
\value{
  None (invisible `NULL').
}
\references{
  Maddison, D. R., Swofford, D. L. and Maddison, W. P. (1997) NEXUS: an
  extensible file format for systematic information. \emph{Systematic
    Biology}, \bold{46}, 590--621.
}

\author{Emmanuel Paradis}
\seealso{
  \code{\link{read.nexus}}, \code{\link{read.tree}},
  \code{\link{write.tree}}, \code{\link{read.nexus.data}},
  \code{\link{write.nexus.data}}, \code{\link{write.phyloXML}}
}
\keyword{manip}
\keyword{IO}
