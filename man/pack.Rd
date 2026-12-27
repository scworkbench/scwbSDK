\name{pack}
\alias{pack}
\alias{operation}
\alias{dependency}
\alias{parameter}
\title{Declare operations and runtime requirements}
\description{Define the method, its inputs, outputs, dependencies and retention requirements. Parameters support integer, number, boolean and string schemas. Registration uses the named runner at package load time.}
\usage{
pack(..., dependencies = list(), namespace = NULL, plot_notes = list(),
     retention_order = c("declared", "lexical"))
operation(name, title, description, run = paste0(".run_", name), intent, inputs, outputs,
                      parameters = list(), dependencies = list(),
                      requires = list(), fields = list(), required = NULL, together = FALSE,
                      empty_array = FALSE)
dependency(package, version, probe)
parameter(type, help, default, nullable = FALSE, constraints = list())
}
\arguments{
\item{...}{Operation declarations in display order.}
\item{dependencies}{List of dependency declarations. A matching requirement ID on the operation overrides a common requirement.}
\item{namespace}{Optional qualified operation prefix. Defaults to the lowercase package name.}
\item{name}{Unqualified operation identifier.}
\item{title}{Short display title.}
\item{description}{Scientific meaning and interpretation.}
\item{run}{Defaults to the operation name prefixed with \code{.run_}. Name of the package runner function, with arguments readers, writers, params and context.}
\item{intent}{Distinct search terms.}
\item{inputs}{Named input declarations.}
\item{outputs}{Named output declarations.}
\item{parameters}{Named scalar or string vector declarations.}
\item{requires}{Named list mapping each output to its directly required sibling output names.}
\item{required}{Names of mandatory parameters. NULL omits the field. Use character(0) for an explicit empty list.}
\item{together}{Use TRUE to retain all outputs together, FALSE for ordinary closure, or a list of disjoint character vectors covering all outputs in group order. NULL omits the closure field for native contracts without one. Cannot omit model or graph closure.}
\item{retention_order}{Order of automatically generated all-output retention groups. Lexical order uses radix sorting. Explicit groups keep their declared order.}
\item{plot_notes}{Named list of public plot suggestions passed to registration.}
\item{empty_array}{For matching older zero-parameter contracts, emit an empty array in place of the usual empty object.}
\item{fields}{Additional native contract fields as a named list. Use unnamed lists for JSON arrays.}
\item{package}{Runtime R package name.}
\item{version}{Version constraint including the comparison operator.}
\item{probe}{Name of a required export.}
\item{type}{Scalar type, table identifier or returned column type, according to the helper.}
\item{help}{Guidance for choosing the value or result.}
\item{default}{Optional scalar default. Use NULL only for a nullable parameter.}
\item{nullable}{Whether the parameter accepts null.}
\item{constraints}{Named schema constraints such as minimum, maximum or enum.}
}
\value{A declaration consumed during compilation.}
\examples{
parameter("integer", "Number of genes to retain.", 50L, constraints = list(minimum = 1L))
dependency("Matrix", ">=1.5.0", "colSums")
}
