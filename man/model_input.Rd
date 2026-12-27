\name{model_input}
\alias{model_input}
\alias{model_output}
\alias{matrix_model_output}
\alias{schema_parameter}
\title{Declare contained models and structured parameters}
\description{Describe a model reader or fitted model. The compiler joins named model ports with their operation and derives the corresponding read and fitted axis policies.}
\usage{
model_input(label, help, models, reader, files, bytes)
matrix_model_output(description, engine, type, path, source, siblings,
                    files, bytes, id = "model_id", derived = FALSE)
model_output(description, engine, type, path, source, siblings,
             files, bytes, axis_limits, dimensions = NULL, companions = character())
schema_parameter(schema, display = NULL, help = NULL, scientific = NULL)
}
\arguments{
\item{label}{Short input label.}
\item{help}{Public guidance.}
\item{models}{Character vector of model types named by engine. Repeat an engine name to accept distinct types.}
\item{reader}{Name the runner uses to request its authenticated payload exactly once.}
\item{files, bytes}{Maximum file count and total payload bytes.}
\item{description}{What the fitted model represents.}
\item{engine, type}{Model engine and type identifiers.}
\item{path}{Relative path to the primary model payload.}
\item{source}{Name of the source space, training matrix or parent model input.}
\item{id}{Name of the string parameter for the new model ID.}
\item{derived}{Use TRUE for a transform of a self-linked non-embedding matrix model. Preserve its sample and feature axes.}
\item{siblings}{Output names on the fitted axis. Cell vectors cover the axis exactly. Cell vector families support per-key subsets.}
\item{axis_limits}{Native resource limits for selected cells, combined ID bytes, individual ID bytes and family keys.}
\item{dimensions}{Optional name of the parameter selecting source dimensions.}
\item{companions}{Additional terminals required by the contained model outside the fitted cell axis.}
\item{schema}{Native parameter schema with lists for arrays.}
\item{display}{Parameter type for public help. Omitting both display and help preserves a schema-only parameter during migration.}
\item{scientific}{Optional named list of scientific role metadata.}
}
\value{An input, output or parameter declaration for \code{operation()}.}
\examples{
model_input("Fit", "Model for projection.", c(slingshot = "slingshot"),
            "fitted_model", files = 8L, bytes = 1073741824L)
schema_parameter(list(type = "array", items = list(type = "integer", minimum = 1L)),
                 "list", "Dimensions to include.")
}
