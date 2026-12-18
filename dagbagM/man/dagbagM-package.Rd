\name{dagbagM-package}
\alias{dagbagM-package}
\alias{dagbagM}
\docType{package}
\title{DAG bagging for mixed node types}
\description{
Local package for learning directed acyclic graphs from mixtures of continuous
and binary variables using hill climbing and bootstrap aggregation, and for
estimating the covariance matrix implied by a given DAG.
}
\details{
The v2 implementation uses operation-specific hill-climbing caches, stricter
input validation, finite-score guards, native C++ adjacency lists, and
frequency-based bootstrap aggregation.

Main functions:
\itemize{
\item \code{\link{hc}}: learn a DAG by hill climbing.
\item \code{\link{hc_boot}}: learn a DAG for every bootstrap resample.
\item \code{\link{score_shd}}, \code{\link{score_shd_freq}}: aggregate
bootstrap DAGs by generalized structural Hamming distance.
\item \code{\link{dag_LinMech}}: estimate the covariance matrix implied by a
given DAG from the data, by fitting the DAG's linear mechanism.
\item \code{\link{cal_order}}, \code{\link{skeleton}},
\code{\link{moral_graph}}, \code{\link{vstructures}},
\code{\link{compare.vstructures}}: graph summaries.
}
}
\keyword{package}
