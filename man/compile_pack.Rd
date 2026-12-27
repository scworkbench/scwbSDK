\name{compile_pack}
\alias{compile_pack}
\alias{generate_pack}
\title{Compile, generate or check an R operation pack}
\description{Compile a declaration using package metadata from DESCRIPTION and validate the generated manifest with scworkbench. Generation writes inst/scworkbench/operation-pack.json and R/register-generated.R. Check mode only compares bytes.}
\usage{
compile_pack(spec, path = ".")
generate_pack(spec, path = ".", check = FALSE)
}
\arguments{
\item{spec}{A pack declaration.}
\item{path}{Path to the root of the R operation pack.}
\item{check}{If true, fail on stale or absent generated files without writing.}
}
\value{A list containing manifest, json and registration. Generation returns it invisibly.}
