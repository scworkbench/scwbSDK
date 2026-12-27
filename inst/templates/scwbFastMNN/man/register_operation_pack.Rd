\name{register_operation_pack}
\alias{register_operation_pack}
\title{Register the fastMNN operation pack}
\usage{register_operation_pack()}
\description{
Registers the generated operation manifest and runner with scworkbench. For
interactive use, activate \pkg{scwbFastMNN} through
\code{scwbClient::scwb_open()} and call \code{wb$ops$scwbfastmnn$fast_mnn()}.
}
\value{The registration result from scworkbench.}
