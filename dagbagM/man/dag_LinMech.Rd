\name{dag_LinMech}
\alias{dag_LinMech}
\title{Estimate the Covariance Matrix Implied by a Given DAG from Data}
\description{
Fits the linear mechanism (Gaussian structural equation model) of a given
DAG to a data matrix and returns the DAG-implied covariance matrix, together
with the edge coefficients, the reduced-form matrix and the error variances.
Adapted from \code{TSDAG_LinMech} in the \pkg{InterCellDAGv3} package, which
fits the same model from a sufficient statistic; here the sufficient
statistic is the sample covariance of \code{Y}.
}
\usage{
dag_LinMech(Y, adj, nodeType = NULL, standardize = FALSE,
            useRidge = FALSE, ridge = 1e-8)
}
\arguments{
\item{Y}{An \eqn{n \times p}{n by p} numeric data matrix or data frame.}
\item{adj}{A \eqn{p \times p}{p by p} DAG adjacency matrix (logical or 0/1),
with the same convention as \code{\link{hc}}: \code{adj[j, i]} is
\code{TRUE} (or 1) for the edge \code{j -> i}. Must have a \code{FALSE}
diagonal and be acyclic. The list returned by \code{\link{hc}} is also
accepted, in which case its \code{adjacency} component is used. The
aggregated DAG from \code{\link{score_shd}} or \code{\link{score_shd_freq}}
can be passed directly.}
\item{nodeType}{Optional character vector of length \eqn{p} with entries
\code{"c"} (continuous) and \code{"b"} (binary), as in \code{\link{hc}}.
Binary nodes are checked to contain only 0/1 values. Only used for this
check and for \code{standardize}.}
\item{standardize}{Whether to standardize continuous nodes to mean 0 and
standard deviation 1 before fitting, as \code{\link{hc}} does by default.
Binary nodes are left as 0/1. With \code{FALSE} (default) the fit is on the
original scale of \code{Y}.}
\item{useRidge}{Whether to add \code{ridge} to the diagonal of a parent
covariance matrix that is not positive definite, as a Cholesky fallback.}
\item{ridge}{Positive ridge value used when \code{useRidge = TRUE}.}
}
\details{
Fits the linear structural equation model
\deqn{Y_i = \mu_i + \sum_{j \in pa(i)} W_{ji} (Y_j - \mu_j) + \varepsilon_i,\qquad \varepsilon_i \sim N(0,\omega_i)}{Y_i = mu_i + sum_{j in pa(i)} W[j, i] (Y_j - mu_j) + eps_i,  eps_i ~ N(0, omega_i)}
with independent errors, where \eqn{pa(i)} is the parent set of node \eqn{i}
in \code{adj}. With \eqn{S} the sample covariance of \code{Y} (divisor
\eqn{n}, the maximum likelihood estimate), each node is regressed on its
parents by least squares: \eqn{W_{pa(i),i} = S_{pa,pa}^{-1}S_{pa,i}}{W[pa, i] = solve(S[pa, pa], S[pa, i])}
and \eqn{\omega_i = S_{ii} - S_{i,pa}W_{pa(i),i}}{omega_i = S[i, i] - S[i, pa] W[pa, i]}.
These are the Gaussian maximum likelihood estimates under the DAG. In matrix
form \eqn{Y - \mu = W^\top (Y - \mu) + \varepsilon}{Y - mu = t(W) (Y - mu) + eps},
so \eqn{Y - \mu = B\varepsilon}{Y - mu = B eps} with
\eqn{B = (I - W^\top)^{-1}}{B = solve(I - t(W))}, and the DAG-implied
covariance is \eqn{\Sigma = B\,\mathrm{diag}(\omega)\,B^\top}{Sigma = B diag(omega) t(B)}.

Because the node-wise estimates are the maximum likelihood estimates,
\eqn{\Sigma} is the Gaussian maximum likelihood estimate of the covariance
matrix subject to the conditional independences encoded by the DAG. For the
complete DAG (every pair of nodes joined) \eqn{\Sigma = S}, and for the
empty graph \eqn{\Sigma = \mathrm{diag}(S)}{Sigma = diag(diag(S))}.

Binary nodes are fitted by the same linear (least squares) mechanism, so for
binary nodes \code{coef} gives the best linear predictor rather than
logistic regression coefficients, and \code{Sigma} is the covariance implied
by the DAG under linear mechanisms.
}
\value{
A list with
\item{coef}{\eqn{p \times p}{p by p} matrix \eqn{W} of direct edge
coefficients: \code{coef[j, i]} is the effect of parent \code{j} on child
\code{i} (nonzero only where \code{adj[j, i]} is \code{TRUE}).}
\item{B}{\eqn{p \times p}{p by p} reduced-form (total-effect) matrix
\eqn{B = (I - W^\top)^{-1}}{B = solve(I - t(W))}, with unit diagonal;
\code{B[i, k]} is the total effect of the error of node \code{k} on node
\code{i}.}
\item{Sigma}{\eqn{p \times p}{p by p} DAG-implied covariance matrix
\eqn{B\,\mathrm{diag}(\omega)B^\top}{B diag(omega) t(B)}.}
\item{error.var}{Length-\eqn{p} vector of error variances \eqn{\omega_i}.}
\item{mean}{Length-\eqn{p} vector of sample means \eqn{\mu} (after
standardization when \code{standardize = TRUE}).}
Dimension names are taken from \code{colnames(Y)}, or else from the
dimension names of \code{adj}.
}
\seealso{\code{\link{hc}}, \code{\link{hc_boot}}, \code{\link{score_shd}},
\code{\link{score_shd_freq}}}
\examples{
## Simulate from a known linear SEM: 1 -> 2, 1 -> 3, 2 -> 4, 3 -> 4
set.seed(1)
n <- 500
p <- 4
adj <- matrix(FALSE, p, p)
adj[1, 2] <- adj[1, 3] <- adj[2, 4] <- adj[3, 4] <- TRUE
W <- matrix(0, p, p)
W[adj] <- c(0.8, -0.5, 1.2, 0.7)
omega <- c(1, 0.5, 2, 0.3)
B <- solve(diag(p) - t(W))
eps <- matrix(rnorm(n * p), n, p) \%*\% diag(sqrt(omega))
Y <- eps \%*\% t(B)
colnames(Y) <- paste0("x", 1:p)

lm.fit <- dag_LinMech(Y, adj)
round(lm.fit$coef, 2)          # close to W
round(lm.fit$error.var, 2)     # close to omega
round(lm.fit$Sigma, 2)         # DAG-implied covariance
round(B \%*\% diag(omega) \%*\% t(B), 2)  # true covariance

## Covariance implied by a DAG learned with hc()
fit <- hc(Y, nodeType = rep("c", p), seed = 1)
dag_LinMech(Y, fit)$Sigma
}
\keyword{models}
