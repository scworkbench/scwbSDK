\name{column_set}
\alias{column_set}
\alias{retained_fields}
\alias{ancestry_reads}
\title{Reuse column documentation and provenance declarations}
\description{Define columns once per pack or method family. Select columns in result order and insert local definitions where meanings differ. Declare metadata copied from an output or ancestry reads for inputs using the standard naming convention.}
\usage{
column_set(...)
retained_fields(output, fields)
ancestry_reads(inputs)
}
\arguments{
\item{...}{Named column declarations.}
\item{output}{Output supplying metadata.}
\item{fields}{Distinct field names to retain under the same names.}
\item{inputs}{Distinct input names. The read name for each is the input name followed by \code{_ancestry}.}
}
\value{\code{column_set} returns a function accepting unnamed strings or character vectors and named local columns. It returns an ordered named list for a table declaration. The other helpers return ordered lists for the native retained parameters and registry reads fields.}
\examples{
cols <- column_set(id = column("character", "Cell ID."),
                   n = column("integer", "Total observations."))
cols("id", score = column("double", "Raw score."), "n")
cols("id", n = column("integer", "Number of detected features."))
retained_fields("summary", c("n_cells", "n_features"))
ancestry_reads(c("signal", "depth"))
}
