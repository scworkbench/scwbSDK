\name{limma_calls}
\alias{limma_calls}
\title{Native limma names for activated client operations}
\description{Registration hook used by scwbClient when scwbLimma is activated.
Use the resulting functions under \code{wb$ops$scwblimma}.}
\usage{limma_calls(ops)}
\arguments{\item{ops}{Named list of this pack's canonical operation handles.}}
\value{Named client functions and their corresponding operation identifiers.}
\details{Use the typed design output of make_design. Pass a complete voom result
to use its precision weights, or select the expression output for an unweighted fit.
The operation returns reference collections. Use the ranked or decisions output
to retrieve a table. Only supported limma arguments are exposed.}
