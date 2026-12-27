\name{graph_input}
\alias{graph_input}
\alias{graph_output}
\alias{table_input}
\alias{string_vector}
\title{Declare graph and observation table contracts}
\description{Describe ordinary graph references, graph resource policies, observation table inputs and string vector parameters.}
\usage{
graph_input(label, help, contract)
graph_output(description, budgets, columns = list())
table_input(label, help, type = NULL, columns = NULL,
            column_parameters = NULL, bound = TRUE, optional = FALSE)
string_vector(help, default, min_items = NULL, min_length = NULL,
              nullable = FALSE, unique = FALSE, scientific = NULL)
}
\arguments{
\item{label}{Short public input label.}
\item{help}{Guidance on using the input or parameter.}
\item{contract}{Name of the ordinary graph contract accepted by the runner.}
\item{description}{Public graph output description.}
\item{budgets}{Named list of native graph resource limits, including partition limits.}
\item{columns}{For a table input, named vector of required column types. For a graph output, named list of column declarations.}
\item{type}{Table type identifier. Supply together with required columns or omit both.}
\item{column_parameters}{Parameter names identifying columns chosen by the caller.}
\item{bound}{Require a reference bound to a completed producer.}
\item{optional}{Allow omission of this input.}
\item{default}{Optional character vector. Use character(0) for an empty default.}
\item{nullable}{Also accept NULL.}
\item{unique}{Require distinct entries.}
\item{scientific}{Optional named list of scientific role metadata.}
\item{min_items}{Minimum number of elements.}
\item{min_length}{Minimum length of each string.}
}
\value{An input, output or parameter declaration for \code{operation()}.}
\examples{
graph_input("Source", "Undirected graph.", "ordinary_undirected_auto_v1")
table_input("Neighbors", "Ranked cell neighbors.", "knn_neighbors",
    c(query_cell_id = "character", cell_id = "character",
      neighbor_rank = "numeric", distance = "numeric"))
string_vector("Variables to compare.", min_items = 1L)
}
