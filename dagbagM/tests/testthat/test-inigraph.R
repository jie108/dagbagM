## Tests for the iniGraph (initial graph) option of hc() and hc_boot().
## Helpers is_dag_matrix() and make_mixed_data() are defined in test-core.R;
## redefine locally so this file runs on its own.
make_ini_data <- function(n = 120L) {
  set.seed(11)
  x1 <- rnorm(n)
  x2 <- 0.8 * x1 + rnorm(n, 0, 0.6)
  x3 <- -0.4 * x1 + 0.7 * x2 + rnorm(n, 0, 0.7)
  x4 <- rbinom(n, 1, plogis(0.9 * x1 - 0.6 * x2))
  x5 <- rnorm(n)  # independent noise node
  cbind(x1, x2, x3, x4, x5)
}
node_type5 <- c("c", "c", "c", "b", "c")

ini_is_dag <- function(adj) {
  p <- nrow(adj)
  indeg <- colSums(adj != 0)
  queue <- which(indeg == 0)
  seen <- 0L
  while (length(queue) > 0L) {
    node <- queue[1L]; queue <- queue[-1L]; seen <- seen + 1L
    for (child in which(adj[node, ] != 0)) {
      indeg[child] <- indeg[child] - 1L
      if (indeg[child] == 0L) queue <- c(queue, child)
    }
  }
  seen == p
}

test_that("iniGraph = NULL matches an all-zero iniGraph", {
  y <- make_ini_data()
  fit0 <- hc(y, node_type5, maxStep = 50, seed = 3)
  fit1 <- hc(y, node_type5, iniGraph = matrix(0, 5, 5), maxStep = 50, seed = 3)
  expect_identical(fit0$adjacency, fit1$adjacency)
  expect_identical(fit0$operations, fit1$operations)
})

test_that("maxStep = 0 returns iniGraph | whiteList", {
  y <- make_ini_data()
  ini <- matrix(0, 5, 5); ini[1, 2] <- 1; ini[2, 3] <- 1
  wl <- matrix(FALSE, 5, 5); wl[1, 4] <- TRUE
  fit <- hc(y, node_type5, whiteList = wl, iniGraph = ini, maxStep = 0)
  expect_identical(unname(fit$adjacency), (ini != 0) | wl)
  expect_equal(fit$steps, 0L)
})

test_that("logical and 0/1 iniGraph give identical results", {
  y <- make_ini_data()
  ini_num <- matrix(0L, 5, 5); ini_num[1, 3] <- 1L; ini_num[5, 2] <- 1L
  fit_num <- hc(y, node_type5, iniGraph = ini_num, maxStep = 50, seed = 5)
  fit_lgl <- hc(y, node_type5, iniGraph = ini_num == 1L, maxStep = 50, seed = 5)
  expect_identical(fit_num$adjacency, fit_lgl$adjacency)
})

test_that("whiteList and blackList also accept 0/1 matrices", {
  y <- make_ini_data()
  wl <- matrix(0, 5, 5); wl[1, 2] <- 1
  bl <- matrix(0, 5, 5); bl[3, 1] <- 1
  fit_num <- hc(y, node_type5, whiteList = wl, blackList = bl, maxStep = 50)
  fit_lgl <- hc(y, node_type5, whiteList = wl == 1, blackList = bl == 1, maxStep = 50)
  expect_identical(fit_num$adjacency, fit_lgl$adjacency)
  expect_true(fit_num$adjacency[1, 2])
  expect_false(fit_num$adjacency[3, 1])
})

test_that("iniGraph edges are not fixed: spurious edges can be removed", {
  y <- make_ini_data()
  ini <- matrix(0, 5, 5); ini[5, 1] <- 1; ini[5, 3] <- 1  # noise node as parent
  fit <- hc(y, node_type5, iniGraph = ini, maxStep = 100, seed = 1)
  expect_true(ini_is_dag(fit$adjacency))
  expect_false(fit$adjacency[5, 1] && fit$adjacency[5, 3])
  ops <- do.call(rbind, fit$operations)
  expect_true(any(ops[, 3] %in% c(2L, 3L)))
})

test_that("iniGraph works with restarts and debug checks", {
  y <- make_ini_data()
  ini <- matrix(0, 5, 5); ini[2, 1] <- 1; ini[3, 2] <- 1
  fit <- hc(y, node_type5, iniGraph = ini, maxStep = 100, restart = 3,
            seed = 2, debug = TRUE)
  expect_true(ini_is_dag(fit$adjacency))
})

test_that("invalid iniGraph inputs are rejected", {
  y <- make_ini_data()
  ini <- matrix(0, 5, 5); ini[1, 2] <- 1
  bl <- matrix(FALSE, 5, 5); bl[1, 2] <- TRUE
  expect_error(hc(y, node_type5, blackList = bl, iniGraph = ini),
               "iniGraph and blackList conflict")

  wl <- matrix(FALSE, 5, 5); wl[2, 3] <- TRUE
  cyc <- matrix(0, 5, 5); cyc[1, 2] <- 1; cyc[3, 1] <- 1
  expect_error(hc(y, node_type5, whiteList = wl, iniGraph = cyc),
               "acyclic")

  rev <- matrix(0, 5, 5); rev[3, 2] <- 1
  expect_error(hc(y, node_type5, whiteList = wl, iniGraph = rev),
               "both directions")

  dg <- matrix(0, 5, 5); dg[1, 1] <- 1
  expect_error(hc(y, node_type5, iniGraph = dg), "diagonal")

  bad <- matrix(0, 5, 5); bad[1, 2] <- 2
  expect_error(hc(y, node_type5, iniGraph = bad), "0/1")
  expect_error(hc(y, node_type5, iniGraph = matrix(0, 4, 4)), "p by p")
  na <- matrix(0, 5, 5); na[1, 2] <- NA
  expect_error(hc(y, node_type5, iniGraph = na), "NA")
  expect_error(hc_boot(y, n.boot = 2, nodeType = node_type5, blackList = bl,
                       iniGraph = ini), "iniGraph and blackList conflict")
})

test_that("hc_boot applies iniGraph to every replicate, with node shuffling", {
  y <- make_ini_data()
  ini <- matrix(0, 5, 5); ini[1, 2] <- 1; ini[2, 3] <- 1; ini[4, 5] <- 1
  for (shuffle in c(TRUE, FALSE)) {
    arr <- hc_boot(y, n.boot = 4L, nodeType = node_type5, iniGraph = ini,
                   maxStep = 0, seed = 9, nodeShuffle = shuffle,
                   output_type = "array")
    for (b in seq_len(4L)) {
      expect_identical(arr[, , b], ini)
    }
  }
})

test_that("hc_boot with iniGraph returns valid DAGs and is reproducible", {
  y <- make_ini_data()
  ini <- matrix(0, 5, 5); ini[1, 2] <- 1; ini[5, 3] <- 1
  arr1 <- hc_boot(y, n.boot = 3L, nodeType = node_type5, iniGraph = ini,
                  maxStep = 50, seed = 4, output_type = "array")
  arr2 <- hc_boot(y, n.boot = 3L, nodeType = node_type5, iniGraph = ini,
                  maxStep = 50, seed = 4, output_type = "array")
  expect_identical(arr1, arr2)
  for (b in seq_len(3L)) expect_true(ini_is_dag(arr1[, , b]))
})
