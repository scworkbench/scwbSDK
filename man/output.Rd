\name{output}
\alias{output}
\alias{matrix_output}
\alias{obs_table}
\alias{feature_table}
\alias{column}
\title{Specify scientific outputs}
\description{Define the output contract and public data view. A matrix output adds a nullable identifier parameter and an overwrite switch. Table column order follows declaration order.}
\usage{
output(kind, description, fields = list(), columns = list())
matrix_output(from, measurement, layer, description,
                          id = "output_matrix_id", overwrite = "overwrite", required_id = FALSE)
obs_table(type, entity, description, columns)
feature_table(type, features_from, description, columns)
column(type, description, when = NULL)
}
\arguments{
\item{kind}{Core primitive kind.}
\item{description}{Scientific meaning and interpretation.}
\item{fields}{Additional native contract fields as a named list. Use unnamed lists for JSON arrays.}
\item{columns}{Ordered named list of column declarations.}
\item{from}{Name of the input matrix supplying both axes.}
\item{measurement}{Scientific measurement required or produced.}
\item{layer}{Layer label or list containing a parameter name and optional prefix.}
\item{id}{Generated output matrix identifier parameter name.}
\item{required_id}{Require a nonempty ID at invocation.}
\item{overwrite}{Generated overwrite parameter name. Replacement defaults to false.}
\item{type}{Scalar type, table identifier or returned column type, according to the helper.}
\item{entity}{Observation unit.}
\item{when}{Optional text explaining when the column is present.}
\item{features_from}{Input supplying the feature registry.}
}
\value{An output or column declaration.}
\examples{
obs_table("cell_depth", "cell", "Total counts per cell.",
    list(cell_id = column("character", "Cell barcode."),
         total = column("double", "Library total.")))
}
