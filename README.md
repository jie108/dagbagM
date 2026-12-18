# DAGBagM: Learning Directed Acyclic Graphs via Bootstrap Aggregation for Mixture of Continuous and Binary Variables

<img src="fig1.png" width="700" align="center">

## Contents
- [Reference](#Reference)
- [Overview](#Overview)
- [Major update disclosure](#major-update-disclosure)
- [Installation](#Installation)
- [Usage](#Usage)
- [Arguments](#Arguments)
- [Value](#Value)
- [Examples](#Examples)
  - [Example 1: continuous nodes](#example-1-continuous-nodes-from-the-bundled-data)
  - [Example 2: binary node with two continuous parents](#example-2-binary-node-with-two-continuous-parents)
  - [Example 3: initial graph (iniGraph)](#example-3-initial-graph-inigraph)
  - [Example 4: covariance matrix given a DAG (dag_LinMech)](#example-4-covariance-matrix-given-a-dag-dag_linmech)
- [Contributions](#contributions)

## Reference

If you use DAGBagM in your research please cite:

Chowdhury, S., Wang, R., Yu, Q. et al. DAGBagM: learning directed acyclic graphs of mixed variables with an application to identify protein biomarkers for treatment response in ovarian cancer. BMC Bioinformatics 23, 321 (2022). https://doi.org/10.1186/s12859-022-04864-y.


## Overview
```
dagbagM: 
contains the R package "dagbagM" for learning directed acyclic graphs for mixtures of continuous and binary variables,
and for estimating the covariance matrix implied by a given DAG

```

## Major update disclosure

### Update (2026-12-18): initial graph option `iniGraph` and covariance estimation `dag_LinMech`

- `hc` and `hc_boot` add an `iniGraph` argument: a p by p logical or 0-1 matrix giving the initial graph for the hill-climbing search, using the same convention as `whiteList` and `blackList` (the (i,j)th-entry TRUE/1 means the edge i-->j). See [Example 3](#example-3-initial-graph-inigraph).
- The search starts from `iniGraph` together with `whiteList`. Unlike whitelisted edges, `iniGraph` edges are not fixed: hill climbing may delete or reverse them.
- `iniGraph` must have a zero diagonal, must not contain blacklisted edges, and must be acyclic together with `whiteList`.
- In `hc_boot`, every bootstrap replicate starts from the same `iniGraph` (permuted together with the nodes when `nodeShuffle = TRUE`).
- `hc` and `hc_boot` now accept `whiteList` and `blackList` as either logical or 0-1 matrices, consistent with `score_shd` and `score_shd_freq`. Previously `hc` and `hc_boot` accepted only logical matrices.
- Backward compatible: the default `iniGraph = NULL` starts from the empty graph and gives the same results as before.
- New function `dag_LinMech(Y, adj)`: estimates the covariance matrix implied by a given DAG from the data, by fitting the linear mechanism (Gaussian structural equation model) of the DAG with node-wise least squares. Returns the DAG-implied covariance `Sigma`, the edge coefficients `coef`, the reduced-form matrix `B`, the error variances `error.var`, and the sample means `mean`. Adapted from `TSDAG_LinMech` in InterCellDAGv3. See [Example 4](#example-4-covariance-matrix-given-a-dag-dag_linmech).

### Version 2.1 (2026-04-30)

This release is a major update with bug fixes, efficiency improvements, and package interface changes.

Main user interface changes:

- `hc_boot` now unifies sequential and parallel bootstrap fitting through the `future` framework.
- `hc_boot` adds `backend` and `output_type` arguments. Use `backend = "sequential"` for one-by-one fitting and `backend = "future"` for parallel fitting. Use `output_type = "array"`, `"freq"`, or `"both"` to choose the returned bootstrap output.
- `score_shd` continues to aggregate bootstrap adjacency arrays.
- `score_shd_freq` is a new function for aggregating edge-frequency outputs from `hc_boot(..., output_type = "freq")`.
- `score_shd`: Argument names changed from `whitelist` and `blacklist` to `whiteList` and `blackList`.
- `score_shd`: The frequency threshold argument changed from `threshold` to `freq.cutoff`.


## Installation

To prevent lazy loading of a previously installed version and avoid accidentally
using the old package, first remove any existing `dagbagM` installation, quit R,
restart a fresh R session, and then install the package:

```
if ("dagbagM" %in% rownames(installed.packages())) {
  remove.packages("dagbagM")
}
q()
```

After restarting R:

```
#install.packages("devtools")
library(devtools)
install_github("jie108/dagbagM",subdir="dagbagM")
```
or alternatively
```
#install.packages("remotes")
library(remotes)
remotes::install_github("jie108/dagbagM",subdir="dagbagM")
```
or install to a local library
```
.libPaths("~/R_libs")
install_github("jie108/dagbagM",subdir="dagbagM", lib = "~/R_libs")
```

After installation, check the installed version and confirm that the correct
package version `2.1` is loaded:

```
packageVersion("dagbagM")
```

## Usage

```
hc: Learn a DAG model by hill climbing for mixture of continuous and binary variables.
dagbagM::hc(Y, nodeType, whiteList, blackList, iniGraph, standardize, tol, maxStep,
              restart, seed, verbose, debug, addDeleteOnly)

hc_boot: Learn a DAG model for every bootstrap resample. Supports sequential and
         parallel (future multisession) execution via the backend argument.
dagbagM::hc_boot(Y, n.boot, nodeType, whiteList, blackList, iniGraph, standardize, tol,
                   maxStep, restart, seed, nodeShuffle, backend, workers, verbose, debug,
                   addDeleteOnly, output_type)

score_shd: Aggregate an ensemble of DAGs using generalized structural hamming distance.
dagbagM::score_shd(boot.adj, alpha, freq.cutoff, whiteList, blackList, maxStep, verbose)

score_shd_freq: Aggregate from an edge frequency matrix using generalized structural hamming distance.
dagbagM::score_shd_freq(freq, alpha, freq.cutoff, whiteList, blackList, maxStep, verbose)

dag_LinMech: Estimate the covariance matrix implied by a given DAG from the data, by fitting
             the DAG's linear mechanism (Gaussian structural equation model).
dagbagM::dag_LinMech(Y, adj, nodeType, standardize, useRidge, ridge)
```


## Arguments

### Arguments for dagbagM::hc and dagbagM::hc_boot
  
| Parameter | Default | Description |
| :--- | :---: | :--- |
| Y | | an n by p data matrix: n -- sample size, p -- number of variables |
| n.boot (hc_boot only) | 100 | an integer: the number of bootstrap resamples of the data matrix Y |
| nodeType | NULL | a vector of length p specifying the type of each variable: "c" for continuous and "b" for binary |
| whiteList | NULL | a p by p logical or 0-1 matrix: if the (i,j)th-entry is TRUE/1, the edge i-->j will always be included in the DAG |
| blackList | NULL | a p by p logical or 0-1 matrix: if the (i,j)th-entry is TRUE/1, the edge i-->j will be excluded from the DAG |
| iniGraph | NULL | a p by p logical or 0-1 matrix: the initial graph for hill climbing; if the (i,j)th-entry is TRUE/1, the search starts with the edge i-->j. NULL starts from the empty graph. The search starts from `iniGraph` together with `whiteList`; unlike whitelisted edges, `iniGraph` edges can be deleted or reversed. `iniGraph` must have a zero diagonal, must not contain blacklisted edges, and must be acyclic together with `whiteList`. In `hc_boot`, every bootstrap replicate starts from the same `iniGraph` |
| standardize | TRUE | logical: whether to standardize continuous nodes to have mean zero and sd one |
| tol | 1e-06 | a scalar: minimum BIC improvement threshold for accepting a step |
| maxStep | 2000 | an integer: the maximum number of search steps of the hill climbing algorithm |
| restart | 1 | an integer: number of random restarts to search for a global optimum |
| seed | 1 | an integer: seed for bootstrap resampling, node shuffling, and HC tie-breaking. All randomness is derived from this one value so sequential and future backends produce identical results |
| nodeShuffle (hc_boot only) | TRUE | logical: whether to randomize node visit order within each bootstrap fit to reduce greedy-search ordering bias |
| backend (hc_boot only) | "sequential" | execution backend: "sequential" runs replicates one by one; "future" distributes them in parallel using future::multisession |
| workers (hc_boot only) | NULL | number of parallel workers for backend = "future"; NULL uses all available cores minus one, capped at n.boot |
| verbose | FALSE | logical: whether to print step information |
| debug | FALSE | logical: whether to run additional cache and acyclicity checks during HC |
| addDeleteOnly | FALSE | logical: whether to skip edge reversal candidates in HC |
| output_type (hc_boot only) | "array" | bootstrap output mode: "array" (p x p x B adjacency array), "freq" (p x p edge selection frequencies), or "both" |


### Arguments for dagbagM::score_shd and dagbagM::score_shd_freq
  
| Parameter | Default | Description |
| :--- | :---: | :--- |
| boot.adj (score_shd only) | | a p by p by B array of bootstrap DAG adjacency matrices |
| freq (score_shd_freq only) | | a p by p edge selection frequency matrix |
| alpha | 1 | a positive scalar: controls the gSHD family member used for aggregation; larger alpha retains fewer edges (lower FDR, less power) |
| freq.cutoff | 0.5 | a scalar in [0, 1]: edge selection frequency cutoff; edges with generalized selection frequency above this value are candidates for inclusion. Default 0.5 corresponds to majority-vote selection |
| whiteList | NULL | a p by p logical or 0-1 matrix: if the (i,j)th-entry is TRUE/1, the edge i-->j will always be included |
| blackList | NULL | a p by p logical or 0-1 matrix: if the (i,j)th-entry is TRUE/1, the edge i-->j will be excluded |
| maxStep | NULL | deprecated legacy parameter with no effect |
| verbose | FALSE | logical: whether to print step information |


### Arguments for dagbagM::dag_LinMech

| Parameter | Default | Description |
| :--- | :---: | :--- |
| Y | | an n by p data matrix: n -- sample size, p -- number of variables |
| adj | | a p by p logical or 0-1 DAG adjacency matrix: if the (i,j)th-entry is TRUE/1, the DAG has the edge i-->j. Must be acyclic with a zero diagonal. The output of `hc` (its `adjacency` is used), `score_shd` or `score_shd_freq` can be passed directly |
| nodeType | NULL | a vector of length p specifying the type of each variable: "c" for continuous and "b" for binary; binary nodes are checked to be 0/1 |
| standardize | FALSE | logical: whether to standardize continuous nodes to have mean zero and sd one before fitting (as `hc` does); FALSE fits on the original scale of Y |
| useRidge | FALSE | logical: whether to add `ridge` to the diagonal of a parent covariance matrix that is not positive definite |
| ridge | 1e-08 | a positive scalar: ridge value used when `useRidge = TRUE` |



## Value

### Value for dagbagM::hc

a list of five components

| Object | Description |
| :--- | :--- |
| adjacency | adjacency matrix of the learned DAG |
| score | BIC score for each node under the final parent configuration |
| operations | a list of 3-element vectors recording the selected operation (1=add, 2=delete, 3=reverse) at each step |
| deltaMin | score change (delta) at every accepted step |
| steps | total number of accepted steps |

### Value for dagbagM::hc_boot

depends on the `output_type` argument

| output_type | Value |
| :--- | :--- |
| "array" | a p by p by B array of bootstrap DAG adjacency matrices |
| "freq" | a p by p matrix of edge selection frequencies |
| "both" | a list with components `adjacency` (array) and `freq` (matrix) |


### Value for dagbagM::score_shd and dagbagM::score_shd_freq

| Object | Description |
| :--- | :--- |
| (matrix) | a p by p integer adjacency matrix of the aggregated DAG |

### Value for dagbagM::dag_LinMech

`dag_LinMech` fits the linear structural equation model Y_i = mu_i + sum_{j in pa(i)} W[j,i] (Y_j - mu_j) + e_i, with independent errors e_i ~ N(0, omega_i), by regressing each node on its parents in the DAG (least squares on the sample covariance with divisor n, i.e. the Gaussian maximum likelihood estimates). The DAG-implied covariance is Sigma = B diag(omega) B' with B = (I - W')^(-1). Binary nodes are fitted by the same linear mechanism (best linear predictor).

a list of five components

| Object | Description |
| :--- | :--- |
| Sigma | p by p DAG-implied covariance matrix B diag(omega) B' |
| coef | p by p matrix W of direct edge coefficients: coef[j,i] is the effect of parent j on child i (zero where there is no edge) |
| B | p by p reduced-form (total-effect) matrix B = (I - W')^(-1), with unit diagonal |
| error.var | length-p vector of error variances omega |
| mean | length-p vector of sample means |


  
## Examples
### Example 1: continuous nodes from the bundled data
```
rm(list=ls())
library(dagbagM)
data(example)
Y.n <- example$Y      # data matrix
p   <- ncol(Y.n)      # number of nodes: p = 102
n   <- nrow(Y.n)      # sample size: n = 102

true.dir   <- example$true.dir        # adjacency matrix of the data-generating DAG
true.moral <- moral_graph(true.dir)   # moral graph of the data-generating DAG
true.ske   <- skeleton(true.dir)      # skeleton of the data-generating DAG
true.vstr  <- vstructures(true.dir)   # v-structures of the data-generating DAG

sum(true.dir)  # number of edges: |E| = 109

# (i) DAG learning by hill climbing: no bootstrap resample

temp     <- dagbagM::hc(Y = Y.n, nodeType = rep("c", p), whiteList = NULL,
                          blackList = NULL, tol = 1e-6, standardize = TRUE,
                          maxStep = 1000, restart = 1, seed = 1, verbose = FALSE)
adj.temp <- temp$adjacency

# Evaluations
# results on DAG estimation
sum(adj.temp==1 & true.dir==0) / sum(adj.temp==1)  ## FDR:   0.8803681
sum(adj.temp==1 & true.dir==1) / sum(true.dir==1)  ## Power: 0.3577982

# results on skeleton graph estimation
adj.temp.ske <- skeleton(adj.temp)
sum(adj.temp.ske==1 & true.ske==0) / sum(adj.temp.ske==1)  ## FDR:   0.7055215
sum(adj.temp.ske==1 & true.ske==1) / sum(true.ske==1)      ## Power: 0.8807339


# (ii) DAG learning by hill climbing: bootstrap resamples (sequential)

boot.adj <- dagbagM::hc_boot(Y = Y.n, n.boot = 100, nodeType = rep("c", p),
                               whiteList = NULL, blackList = NULL,
                               standardize = TRUE, tol = 1e-6, maxStep = 1000,
                               restart = 1, seed = 1, nodeShuffle = TRUE,
                               backend = "sequential",
                               output_type = "array",
                               verbose = FALSE)

# For parallel execution across multiple cores, use backend = "future":
# boot.adj <- dagbagM::hc_boot(..., backend = "future", workers = 4, output_type = "array")

# (iii) Bootstrap aggregation: freq.cutoff=0.5 corresponds to 50% selection frequency cutoff
adj.bag <- dagbagM::score_shd(boot.adj, alpha = 1, freq.cutoff = 0.5)

# (iv) Evaluations
## results on DAG estimation
sum(adj.bag==1 & true.dir==0) / sum(adj.bag==1)  ## FDR:   0.4
sum(adj.bag==1 & true.dir==1) / sum(true.dir==1) ## Power: 0.5779817

## results on skeleton graph estimation
adj.bag.ske <- skeleton(adj.bag)
sum(adj.bag.ske==1 & true.ske==0) / sum(adj.bag.ske==1)  ## FDR:   0.152381
sum(adj.bag.ske==1 & true.ske==1) / sum(true.ske==1)     ## Power: 0.8165138

## results on moral graph estimation
adj.bag.moral <- moral_graph(adj.bag)
sum(adj.bag.moral==1 & true.moral==0) / sum(adj.bag.moral==1)  ## FDR:   0.1948052
sum(adj.bag.moral==1 & true.moral==1) / sum(true.moral==1)     ## Power: 0.673913

## results on v-structure estimation
adj.bag.vstr <- vstructures(adj.bag)
vstr.corr    <- compare.vstructures(target.vstructures = adj.bag.vstr,
                                    true.vstructures   = true.vstr)
1 - nrow(vstr.corr) / nrow(adj.bag.vstr)  ## FDR:   0.34
nrow(vstr.corr) / nrow(true.vstr)         ## Power: 0.4285714
```

### Example 2: binary node with two continuous parents

This example starts from two continuous variables in `data(example)`, then adds
one binary child generated from both continuous parents. It uses
`hc_boot(..., output_type = "freq")` and aggregates directly with
`score_shd_freq()`.

```
library(dagbagM)
data(example)
Y.n <- example$Y      # data matrix
p   <- ncol(Y.n)      # number of nodes: p = 102
n   <- nrow(Y.n)      # sample size: n = 102

Y0 <- example$Y[, 1:2]
colnames(Y0) <- c("parent1", "parent2")

set.seed(123)
eta <- 0.9 * scale(Y0[, "parent1"]) - 0.7 * scale(Y0[, "parent2"])
binary_child <- rbinom(nrow(Y0), size = 1, prob = plogis(eta))

Y.mix <- cbind(Y.n, binary_child = binary_child)
nodeType.mix <- c(rep("c", p), "b")

true.dir.mix <- matrix(0, p + 1, p + 1)
true.dir.mix[1:p, 1:p] <- example$true.dir
true.dir.mix[c(1, 2), p + 1] <- 1

fit.mix <- dagbagM::hc(Y = Y.mix, nodeType = nodeType.mix,
                       whiteList = NULL,
                       standardize = TRUE, tol = 1e-6,
                       maxStep = 1000, restart = 1,
                       seed = 2, verbose = FALSE)
adj.mix <- fit.mix$adjacency

# Overall DAG estimation
sum(adj.mix==1 & true.dir.mix==0) / sum(adj.mix==1)  ## FDR: 0.8779762
sum(adj.mix==1 & true.dir.mix==1) / sum(true.dir.mix==1)  ## Power: 0.3693694

# Recovery of the two added continuous -> binary edges
sum(adj.mix[c(1, 2), p + 1] == 1) / 2  ## Power for added binary-node parents: 1
adj.mix[c(1, 2), p + 1] # TRUE TRUE

# aggregation 
boot.freq.mix <- dagbagM::hc_boot(Y = Y.mix, n.boot = 100,
                                  nodeType = nodeType.mix,
                                  whiteList = NULL,
                                  standardize = TRUE, tol = 1e-6,
                                  maxStep = 1000, restart = 1,
                                  seed = 2, nodeShuffle = TRUE,
                                  backend = "future", workers = 5,
                                  output_type = "freq",
                                  verbose = FALSE)

adj.bag.mix <- dagbagM::score_shd_freq(freq = boot.freq.mix,
                                       alpha = 1,
                                       freq.cutoff = 0.5,
                                       whiteList = NULL)
                                       
# Overall DAG estimation after bootstrap aggregation
sum(adj.bag.mix==1 & true.dir.mix==0) / sum(adj.bag.mix==1)  ## FDR: 0.3783784
sum(adj.bag.mix==1 & true.dir.mix==1) / sum(true.dir.mix==1)  ## Power: 0.6216216

# Recovery and bootstrap frequencies for the two added continuous -> binary edges
sum(adj.bag.mix[c(1, 2), p + 1] == 1) / 2  ## Power for added binary-node parents: 0
boot.freq.mix[c(1, 2), p + 1] # 0.28 0.31
```

### Example 3: initial graph (iniGraph)

`iniGraph` sets the starting graph of the hill-climbing search, using the same
0-1 (or logical) matrix convention as `whiteList` and `blackList`. Use it to
encode soft prior knowledge, or to warm-start the search from a previous
estimate. Edges in `whiteList` are always kept. Edges in `iniGraph` are only a
starting point: the search keeps them only if they improve the BIC, and can
delete or reverse them.

This example continues from Example 2 (it reuses `Y.mix`, `nodeType.mix`,
`true.dir.mix`, `boot.freq.mix` and `adj.bag.mix`). In Example 2, bootstrap
aggregation lost the two continuous --> binary edges: their selection
frequencies were only 0.28 and 0.31. Here those two edges are given as a soft
prior through `iniGraph`.

```
# Initial graph: start the search with parent1 --> binary_child and parent2 --> binary_child
iniGraph.mix <- matrix(0, p + 1, p + 1)
iniGraph.mix[c(1, 2), p + 1] <- 1

# (i) single hill-climbing fit from the initial graph
fit.ini <- dagbagM::hc(Y = Y.mix, nodeType = nodeType.mix,
                       iniGraph = iniGraph.mix,
                       standardize = TRUE, tol = 1e-6,
                       maxStep = 1000, restart = 1,
                       seed = 2, verbose = FALSE)
adj.ini <- fit.ini$adjacency
adj.ini[c(1, 2), p + 1] # TRUE TRUE: both prior edges are kept because they improve the BIC

# (ii) bootstrap: every replicate starts from the same initial graph
boot.freq.ini <- dagbagM::hc_boot(Y = Y.mix, n.boot = 100,
                                  nodeType = nodeType.mix,
                                  iniGraph = iniGraph.mix,
                                  standardize = TRUE, tol = 1e-6,
                                  maxStep = 1000, restart = 1,
                                  seed = 2, nodeShuffle = TRUE,
                                  backend = "future", workers = 5,
                                  output_type = "freq",
                                  verbose = FALSE)

adj.bag.ini <- dagbagM::score_shd_freq(freq = boot.freq.ini,
                                       alpha = 1,
                                       freq.cutoff = 0.5)

# Overall DAG estimation after bootstrap aggregation
sum(adj.bag.ini==1 & true.dir.mix==0) / sum(adj.bag.ini==1)   ## FDR: 0.3684211
sum(adj.bag.ini==1 & true.dir.mix==1) / sum(true.dir.mix==1)  ## Power: 0.6486486

# The prior edges are kept, but not forced: their frequencies are 0.87, not 1
# as they would be with whiteList, so they are dropped in the
# replicates where they do not improve the BIC
boot.freq.ini[c(1, 2), p + 1] # 0.87 0.87
adj.bag.ini[c(1, 2), p + 1]   # 1 1

# (iii) warm start: refine the bagged DAG from Example 2 by hill climbing
fit.warm <- dagbagM::hc(Y = Y.mix, nodeType = nodeType.mix,
                        iniGraph = adj.bag.mix,
                        standardize = TRUE, tol = 1e-6,
                        maxStep = 1000, restart = 1, seed = 2)
fit.cold <- dagbagM::hc(Y = Y.mix, nodeType = nodeType.mix,
                        standardize = TRUE, tol = 1e-6,
                        maxStep = 1000, restart = 1, seed = 2)
sum(fit.warm$score)  ## total BIC from the warm start:  25298.71
sum(fit.cold$score)  ## total BIC from the empty graph: 25413.78
```

### Example 4: covariance matrix given a DAG (dag_LinMech)

`dag_LinMech` estimates the covariance matrix implied by a DAG from the data.
Each node is regressed on its parents, and the fitted coefficients and error
variances give the covariance matrix `Sigma` of the DAG's linear structural
equation model. Unlike the sample covariance, `Sigma` follows the conditional
independences encoded by the DAG, and it is positive definite even when p >= n.

This example continues from Example 1 (it reuses `Y.n`, `true.dir` and the
bagged DAG `adj.bag`).

```
# (i) covariance implied by the bagged DAG from Example 1
cov.bag   <- dagbagM::dag_LinMech(Y = Y.n, adj = adj.bag)
Sigma.bag <- cov.bag$Sigma        # 102 x 102 DAG-implied covariance
cov.bag$coef                      # edge coefficients: coef[j, i] for edge j --> i
cov.bag$error.var                 # error variances

# (ii) covariance implied by the true DAG, for comparison
cov.true <- dagbagM::dag_LinMech(Y = Y.n, adj = true.dir)

# (iii) sample covariance (divisor n): singular here because n = p = 102
S <- crossprod(scale(Y.n, scale = FALSE)) / nrow(Y.n)

min(eigen(S, symmetric = TRUE, only.values = TRUE)$values)          ## ~0 (-3.35e-16)
min(eigen(Sigma.bag, symmetric = TRUE, only.values = TRUE)$values)  ## 0.1046524

# relative Frobenius distance to the covariance implied by the true DAG
rel.err <- function(A, B) norm(A - B, "F") / norm(B, "F")
rel.err(S, cov.true$Sigma)          ## sample covariance: 0.7294428
rel.err(Sigma.bag, cov.true$Sigma)  ## bagged-DAG covariance: 0.2299329

# A DAG learned by hc() can be passed directly
fit <- dagbagM::hc(Y = Y.n, nodeType = rep("c", p), maxStep = 1000, seed = 1)
cov.hc <- dagbagM::dag_LinMech(Y = Y.n, adj = fit)
```

## Contributions

If you find small bugs, larger issues, or have suggestions, please let us know. Contributions (via pull requests or otherwise) are welcome.
