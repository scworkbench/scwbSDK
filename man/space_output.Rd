\name{space_output}
\alias{space_output}
\title{Declare a learned coordinate space}
\description{Describe a cell embedding whose component count is an integer parameter.
The compiler derives the reader, coordinate order, axis labels and dimension policy.}
\usage{
space_output(from, description, dimensions, prefix, axis = "components",
             id = "space_id_out", cell_offset = -1L, feature_offset = 0L)
}
\arguments{
\item{from}{Name of an ordered-cell \code{matrix_input} in the operation.}
\item{description}{What the coordinates represent. The compiler documents the two-component view.}
\item{dimensions}{Name of a declared integer parameter. Native spaces require at least two components.}
\item{prefix}{Prefix for one-based component names.}
\item{axis}{Axis name. Use distinct names for different axes.}
\item{id}{Name of the string parameter for the output space ID.}
\item{cell_offset,feature_offset}{Non-positive integer offsets applied to selected cell
and feature counts. The smaller adjusted count limits the dimension. Defaults
assume a centered fit. Choose offsets appropriate for the method.}
}
\value{An output declaration for \code{operation()}.}
\details{Use \code{ref$coordinates()} to obtain a matrix in any dimension.
For a runnable integration example, open \code{system.file("templates", "scwbFastMNN", "README.md", package = "scwbSDK")}.}
\examples{
space <- space_output("rna", "Corrected coordinates.", "d", "PC")
}
