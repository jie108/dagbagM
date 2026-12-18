## Linear mechanism (Gaussian structural equation model) fit for a given DAG,
## estimated from the data. Adapted from TSDAG_LinMech() in InterCellDAGv3,
## which fits the same model from a sufficient statistic S; here S is the
## sample covariance of Y.
##
## Model: Y_i = mu_i + sum_{j in pa(i)} W[j, i] (Y_j - mu_j) + eps_i,
##        eps_i ~ N(0, omega_i) independent,
## i.e. Y - mu = W' (Y - mu) + eps, so Y - mu = B eps with B = (I - W')^{-1}
## and the DAG-implied covariance is Sigma = B diag(omega) B'.
##
## Each node is regressed on its parents by least squares on S (the MLE, with
## divisor n): W[pa, i] = S[pa, pa]^{-1} S[pa, i] and
## omega_i = S[i, i] - S[i, pa] W[pa, i].

.lin_mech_adj <- function(adj, p) {
  ## Accept a p by p logical or 0/1 matrix, or the list returned by hc().
  if (is.list(adj) && !is.null(adj$adjacency)) {
    adj <- adj$adjacency
  }
  if (!is.matrix(adj) || !identical(dim(adj), c(p, p))) {
    stop("adj must be a p by p logical or 0/1 matrix, with p = ncol(Y)")
  }
  adj <- .as_graph_matrix(adj, p, "adj")
  if (any(diag(adj))) {
    stop("adj diagonal must be FALSE (no self-loops)")
  }
  if (!.is_dag_matrix(adj)) {
    stop("adj must be acyclic")
  }
  adj
}

dag_LinMech <- function(Y, adj, nodeType = NULL, standardize = FALSE,
                        useRidge = FALSE, ridge = 1e-8) {
  if (!is.matrix(Y) && !is.data.frame(Y)) {
    stop("Y must be a numeric matrix or data frame")
  }
  Y <- as.matrix(Y)
  if (!is.numeric(Y) && !is.logical(Y)) {
    stop("Y must contain only finite numeric values")
  }
  storage.mode(Y) <- "double"
  if (anyNA(Y) || any(!is.finite(Y))) {
    stop("Y must contain only finite numeric values")
  }
  n <- nrow(Y)
  p <- ncol(Y)
  if (n < 2L || p < 1L) {
    stop("Y must have at least two rows and one column")
  }
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
    stop("standardize must be TRUE or FALSE")
  }
  if (!is.logical(useRidge) || length(useRidge) != 1L || is.na(useRidge)) {
    stop("useRidge must be TRUE or FALSE")
  }
  if (useRidge && (!is.numeric(ridge) || length(ridge) != 1L ||
                   !is.finite(ridge) || ridge <= 0)) {
    stop("ridge must be a finite positive scalar when useRidge = TRUE")
  }

  if (is.null(nodeType)) {
    nodeType <- rep("c", p)
  }
  if (!is.character(nodeType) || length(nodeType) != p || anyNA(nodeType) ||
      !all(nodeType %in% c("c", "b"))) {
    stop("nodeType must be a character vector of length ncol(Y) with entries 'c' or 'b'")
  }
  for (i in which(nodeType == "b")) {
    if (!all(Y[, i] %in% c(0, 1))) {
      stop("binary nodes must contain only 0/1 values")
    }
  }

  adj <- .lin_mech_adj(adj, p)

  ## Same scaling as hc(): continuous nodes to mean 0 / sd 1, binary nodes
  ## left as 0/1.
  if (standardize) {
    for (i in which(nodeType == "c")) {
      s <- stats::sd(Y[, i])
      if (!is.finite(s) || s <= 0) {
        stop("continuous nodes must have positive finite standard deviation when standardize = TRUE")
      }
      Y[, i] <- (Y[, i] - mean(Y[, i])) / s
    }
  }

  mu <- colMeans(Y)
  Yc <- sweep(Y, 2L, mu, check.margin = FALSE)
  S <- crossprod(Yc) / n            # MLE covariance, divisor n (as in hc's BIC)
  S <- (S + t(S)) / 2

  W <- matrix(0, p, p)
  B <- matrix(0, p, p)
  omega <- numeric(p)
  node_order <- cal_order(adj)
  for (i in node_order) {
    pa <- which(adj[, i])
    s_ii <- S[i, i]
    if (!is.finite(s_ii) || s_ii <= 0) {
      stop(sprintf("node %d has zero variance; the linear mechanism cannot be fitted", i))
    }
    B[i, i] <- 1
    if (length(pa) == 0L) {
      omega[i] <- s_ii
      next
    }
    S_pp <- S[pa, pa, drop = FALSE]
    S_pi <- S[pa, i]
    R <- tryCatch(chol(S_pp), error = function(e) NULL)
    if (is.null(R) && useRidge) {
      R <- tryCatch(chol(S_pp + diag(ridge, length(pa))), error = function(e) NULL)
    }
    if (is.null(R)) {
      stop(sprintf("covariance of the parents of node %d is not positive definite; try useRidge = TRUE", i))
    }
    beta <- backsolve(R, forwardsolve(t(R), S_pi))
    W[pa, i] <- beta
    resid <- s_ii - sum(S_pi * beta)
    if (!is.finite(resid) || resid <= .Machine$double.eps * s_ii) {
      stop(sprintf("node %d has nonpositive residual variance given its parents", i))
    }
    omega[i] <- resid
    ## Reduced form, built in topological order so B has an exact unit
    ## diagonal: row i of B = e_i + sum_l beta_l * row pa_l of B.
    B[i, ] <- B[i, ] + drop(crossprod(beta, B[pa, , drop = FALSE]))
  }

  Sigma <- B %*% (omega * t(B))     # B diag(omega) B'
  Sigma <- (Sigma + t(Sigma)) / 2   # exact symmetry

  lab <- colnames(Y)
  if (is.null(lab)) lab <- colnames(adj)
  if (is.null(lab)) lab <- rownames(adj)
  dn <- if (is.null(lab)) NULL else list(lab, lab)
  dimnames(W) <- dn
  dimnames(B) <- dn
  dimnames(Sigma) <- dn
  if (!is.null(lab)) {
    names(omega) <- lab
    names(mu) <- lab
  }

  list(coef = W, B = B, Sigma = Sigma, error.var = omega, mean = mu)
}
