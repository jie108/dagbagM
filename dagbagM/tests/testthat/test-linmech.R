## Tests for dag_LinMech(): linear mechanism / DAG-implied covariance from data.

## Data whose MLE sample covariance (divisor n) equals Sig exactly.
exact_data <- function(Sig, n = 50L, seed = 1L) {
  set.seed(seed)
  p <- ncol(Sig)
  Z <- scale(matrix(rnorm(n * p), n, p), scale = FALSE)
  Z <- Z %*% solve(chol(crossprod(Z) / n))   # whiten: crossprod(Z) / n = I
  Z %*% chol(Sig) + matrix(rep(1:p, each = n), n, p)
}

sem4 <- function() {
  p <- 4
  adj <- matrix(FALSE, p, p)
  adj[1, 2] <- adj[1, 3] <- adj[2, 4] <- adj[3, 4] <- TRUE
  W <- matrix(0, p, p); W[adj] <- c(0.8, -0.5, 1.2, 0.7)
  omega <- c(1, 0.5, 2, 0.3)
  B <- solve(diag(p) - t(W))
  list(adj = adj, W = W, omega = omega, B = B, Sig = B %*% diag(omega) %*% t(B))
}

mle_cov <- function(Y) {
  Yc <- scale(Y, scale = FALSE)
  crossprod(Yc) / nrow(Y)
}

test_that("dag_LinMech recovers SEM parameters from exact data", {
  m <- sem4()
  Y <- exact_data(m$Sig)
  colnames(Y) <- letters[1:4]
  fit <- dag_LinMech(Y, m$adj)
  expect_named(fit, c("coef", "B", "Sigma", "error.var", "mean"))
  expect_equal(unname(fit$coef), m$W, tolerance = 1e-10)
  expect_equal(unname(fit$error.var), m$omega, tolerance = 1e-10)
  expect_equal(unname(fit$B), m$B, tolerance = 1e-10)
  expect_equal(unname(fit$Sigma), m$Sig, tolerance = 1e-10)
  expect_equal(unname(fit$mean), 1:4, tolerance = 1e-10)
  expect_equal(diag(fit$B), c(a = 1, b = 1, c = 1, d = 1))
  expect_true(all(fit$coef[!m$adj] == 0))
  expect_true(isSymmetric(fit$Sigma))
  expect_equal(dimnames(fit$Sigma), list(letters[1:4], letters[1:4]))
  expect_equal(names(fit$error.var), letters[1:4])
})

test_that("coefficients match lm() and Sigma follows the DAG structure", {
  set.seed(3)
  n <- 200; p <- 6
  Y <- matrix(rnorm(n * p), n, p)
  Y[, 2] <- Y[, 2] + 0.7 * Y[, 1]
  Y[, 4] <- Y[, 4] + 0.5 * Y[, 2] - 0.4 * Y[, 3]
  Y[, 6] <- Y[, 6] + 0.9 * Y[, 4]
  adj <- matrix(FALSE, p, p)
  adj[1, 2] <- adj[2, 4] <- adj[3, 4] <- adj[4, 6] <- adj[5, 6] <- TRUE
  fit <- dag_LinMech(Y, adj)

  ref <- coef(lm(Y[, 4] ~ Y[, 2] + Y[, 3]))[-1]
  expect_equal(unname(fit$coef[c(2, 3), 4]), unname(ref), tolerance = 1e-10)
  res <- residuals(lm(Y[, 6] ~ Y[, 4] + Y[, 5]))
  expect_equal(unname(fit$error.var[6]), mean(res^2), tolerance = 1e-10)

  S <- mle_cov(Y)
  ## Root 1 with single child 2: the (1, 2) block is saturated, Sigma = S.
  expect_equal(fit$Sigma[1:2, 1:2], S[1:2, 1:2], tolerance = 1e-10)
  ## Node 5 shares no ancestor with nodes 1-4: zero implied covariance.
  expect_equal(unname(fit$Sigma[5, 1:4]), rep(0, 4))
  ## Non-adjacent roots 1 and 3 are marginally independent under the DAG.
  expect_equal(fit$Sigma[1, 3], 0)
  expect_true(all(eigen(fit$Sigma, only.values = TRUE)$values > 0))
})

test_that("complete DAG gives S and empty DAG gives diag(S)", {
  set.seed(4)
  Y <- matrix(rnorm(300), 60, 5)
  S <- mle_cov(Y)
  full <- upper.tri(matrix(0, 5, 5))
  expect_equal(unname(dag_LinMech(Y, full)$Sigma), unname(S), tolerance = 1e-10)
  empty <- matrix(FALSE, 5, 5)
  expect_equal(unname(dag_LinMech(Y, empty)$Sigma), diag(diag(S)), tolerance = 1e-12)
})

test_that("refitting on data with the implied covariance is self-consistent", {
  set.seed(9)
  Y <- matrix(rnorm(200 * 6), 200, 6)
  adj <- matrix(FALSE, 6, 6)
  adj[1, 2] <- adj[2, 3] <- adj[1, 4] <- adj[4, 5] <- adj[3, 6] <- TRUE
  f1 <- dag_LinMech(Y, adj)
  f2 <- dag_LinMech(exact_data(f1$Sigma, n = 80), adj)
  expect_equal(unname(f2$coef), unname(f1$coef), tolerance = 1e-10)
  expect_equal(unname(f2$error.var), unname(f1$error.var), tolerance = 1e-10)
})

test_that("adj accepts logical, 0/1, score_shd output and hc() fits", {
  m <- sem4()
  Y <- exact_data(m$Sig)
  ref <- dag_LinMech(Y, m$adj)
  expect_equal(dag_LinMech(Y, m$adj * 1)$Sigma, ref$Sigma)
  expect_equal(dag_LinMech(Y, matrix(as.integer(m$adj), 4, 4))$Sigma, ref$Sigma)
  expect_equal(unname(dag_LinMech(as.data.frame(Y), m$adj)$Sigma), ref$Sigma)

  fit <- hc(Y, nodeType = rep("c", 4), seed = 1)
  expect_equal(dag_LinMech(Y, fit)$Sigma, dag_LinMech(Y, fit$adjacency)$Sigma)

  arr <- hc_boot(Y, n.boot = 3L, nodeType = rep("c", 4), maxStep = 20, seed = 2)
  agg <- score_shd(arr)
  expect_true(isSymmetric(dag_LinMech(Y, agg)$Sigma))
})

test_that("standardize matches fitting hc-scaled data, binary nodes left 0/1", {
  set.seed(5)
  n <- 150
  x1 <- rnorm(n, 3, 2)
  x2 <- 0.5 * x1 + rnorm(n)
  x3 <- rbinom(n, 1, plogis(x2 - 1.5))
  Y <- cbind(x1, x2, x3)
  adj <- matrix(FALSE, 3, 3); adj[1, 2] <- adj[2, 3] <- TRUE
  nt <- c("c", "c", "b")
  Ys <- Y
  Ys[, 1:2] <- scale(Y[, 1:2])
  expect_equal(dag_LinMech(Y, adj, nodeType = nt, standardize = TRUE),
               dag_LinMech(Ys, adj, nodeType = nt), tolerance = 1e-12)
  fit <- dag_LinMech(Y, adj, nodeType = nt, standardize = TRUE)
  expect_equal(unname(diag(fit$Sigma)[1:2]), (n - 1) / n * c(1, 1), tolerance = 1e-12)
})

test_that("ridge fallback handles collinear parents", {
  set.seed(6)
  n <- 50
  x1 <- rnorm(n)
  Y <- cbind(x1, 2 * x1, x1 + rnorm(n))      # x2 is an exact multiple of x1
  adj <- matrix(FALSE, 3, 3); adj[1, 3] <- adj[2, 3] <- TRUE
  expect_error(dag_LinMech(Y, adj), "not positive definite")
  fit <- dag_LinMech(Y, adj, useRidge = TRUE, ridge = 1e-6)
  expect_true(all(is.finite(fit$Sigma)))
})

test_that("invalid inputs are rejected", {
  m <- sem4()
  Y <- exact_data(m$Sig)
  cyc <- m$adj; cyc[4, 1] <- TRUE
  expect_error(dag_LinMech(Y, cyc), "acyclic")
  dg <- m$adj; dg[2, 2] <- TRUE
  expect_error(dag_LinMech(Y, dg), "diagonal")
  expect_error(dag_LinMech(Y[, 1:3], m$adj), "p by p")
  bad <- m$adj * 1; bad[1, 2] <- 2
  expect_error(dag_LinMech(Y, bad), "0/1")
  Yna <- Y; Yna[1, 1] <- NA
  expect_error(dag_LinMech(Yna, m$adj), "finite")
  Yc <- Y; Yc[, 3] <- 5
  expect_error(dag_LinMech(Yc, m$adj), "zero variance")
  Ydet <- Y; Ydet[, 2] <- 2 * Y[, 1]
  expect_error(dag_LinMech(Ydet, m$adj), "residual variance")
  expect_error(dag_LinMech(Y, m$adj, nodeType = c("c", "c", "c", "b")), "0/1")
  expect_error(dag_LinMech(Y, m$adj, useRidge = TRUE, ridge = -1), "ridge")
  expect_error(dag_LinMech(Y[1, , drop = FALSE], m$adj), "two rows")
})
