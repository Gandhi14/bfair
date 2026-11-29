# tests/shims_pipeline.R
# Test stand-ins for the pipeline functions the map code calls, so the
# drivers run on a synthetic city without data or INLA. Not used by the
# real drivers.

suppressPackageStartupMessages({ library(FNN); library(Matrix); library(gbm); library(ggplot2) })
APP_VERSION <- "TEST-SHIM"; BFAIR_CORE_VERSION <- "TEST-SHIM"
HAS_INLA <- FALSE
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), sprintf(...), "\n", sep = "")
inv_logit <- function(x) stats::plogis(pmax(pmin(x, 30), -30))
load_core <- function(cfg) invisible(TRUE)

make_spatial_basis <- function(coords, n_axis = 2L, bandwidth_mult = 1.0, tol = 1e-7) {
  n_axis <- as.integer(n_axis)
  if (n_axis < 2L) return(matrix(numeric(0), nrow = nrow(coords), ncol = 0L))
  rx <- range(coords[, 1]); ry <- range(coords[, 2])
  kx <- seq(rx[1], rx[2], length.out = n_axis)
  ky <- seq(ry[1], ry[2], length.out = n_axis)
  knots <- as.matrix(expand.grid(x = kx, y = ky))
  spacing <- max(diff(rx), diff(ry)) / (n_axis - 1L)
  b <- bandwidth_mult * spacing
  B <- matrix(0, nrow = nrow(coords), ncol = nrow(knots))
  for (j in seq_len(nrow(knots))) {
    d2 <- (coords[, 1] - knots[j, 1])^2 + (coords[, 2] - knots[j, 2])^2
    B[, j] <- exp(-d2 / (2 * b^2))
  }
  B <- scale(B, center = TRUE, scale = FALSE)
  attr(B, "scaled:center") <- NULL
  qrB <- qr(B, tol = tol)
  keep <- sort(qrB$pivot[seq_len(qrB$rank)])
  B <- B[, keep, drop = FALSE]
  colnames(B) <- paste0("sb", seq_len(ncol(B)))
  B
}

bfair_peer_graph <- function(F_resid, k = 20L, h_quantile = 0.5, sigma_ridge = 1e-6, h_fixed = NULL) {
  X <- as.matrix(F_resid); n <- nrow(X); p <- ncol(X); k <- as.integer(min(k, n - 1L))
  Sigma <- stats::cov(X) + sigma_ridge * diag(p)
  Sinv <- solve(Sigma); Sinv <- (Sinv + t(Sinv)) / 2
  Z <- X %*% t(chol(Sinv))
  nn <- FNN::get.knn(Z, k = k)
  from <- rep(seq_len(n), each = k); to <- as.vector(t(nn$nn.index))
  i_e <- pmin(from, to); j_e <- pmax(from, to)
  keep <- !duplicated(cbind(i_e, j_e)); i_e <- i_e[keep]; j_e <- j_e[keep]
  d_e <- sqrt(rowSums((Z[i_e, , drop = FALSE] - Z[j_e, , drop = FALSE])^2))
  h <- if (!is.null(h_fixed)) h_fixed else unname(stats::quantile(d_e, h_quantile))
  list(i = i_e, j = j_e, w = exp(-(d_e^2) / (2 * h^2)), d = d_e, n = n, k = k, h = h,
       n_edges = length(i_e))
}
build_peer_graph <- function(F, cfg, k = cfg$k_peers) {   # as the pipeline: h from positive distances
  pg <- bfair_peer_graph(F, k = k, h_fixed = 1); pos <- pg$d > 1e-9
  pg$h <- unname(stats::quantile(pg$d[pos], 0.5)); pg$w <- exp(-(pg$d^2) / (2 * pg$h^2)); pg
}

bfair_T <- function(O, pi_v, pg, eta = 0) {
  i <- pg$i; j <- pg$j; w <- pg$w
  dO <- O[j] - O[i]; cc <- pi_v[j] - pi_v[i]
  V <- pmax(0, abs(dO) - eta); dir <- as.numeric(sign(cc) * dO > 0)
  c(T_sym = sum(w * abs(cc) * V) / sum(w), T_dir = sum(w * abs(cc) * V * dir) / sum(w))
}
bfair_T_dir <- function(O, pi_v, pg, eta = 0) unname(bfair_T(O, pi_v, pg, eta)["T_dir"])
bfair_theta_design <- function(p_true, pi_v, pg, eta = 0) {
  i <- pg$i; j <- pg$j; w <- pg$w
  pii <- pi_v[i]; pij <- pi_v[j]; pi_ <- p_true[i]; pj_ <- p_true[j]
  dir_term <- pi_ * (1 - pj_) * (pii > pij) + pj_ * (1 - pi_) * (pij > pii)
  sum(w * abs(pii - pij) * (1 - eta) * dir_term) / sum(w)
}

.gbm_fit_predict <- function(Xtr, ytr, off_tr, Xte, cfg, seed) {
  set.seed(seed)
  dtr <- data.frame(y = ytr, Xtr, off = off_tr, check.names = TRUE)
  fit <- gbm::gbm(y ~ . - off + offset(off), data = dtr, distribution = "bernoulli",
                  n.trees = cfg$gbm_trees, interaction.depth = cfg$gbm_depth,
                  shrinkage = cfg$gbm_shrink, n.minobsinnode = cfg$gbm_minobs,
                  bag.fraction = cfg$gbm_bag, keep.data = FALSE, verbose = FALSE)
  dte <- data.frame(Xte, off = 0, check.names = TRUE)
  as.numeric(suppressWarnings(gbm::predict.gbm(fit, newdata = dte, n.trees = cfg$gbm_trees,
                                               type = "link")))
}
fit_fair_world <- function(O, F, coords, r = NULL, cfg, flexible = TRUE, seed = cfg$seed, extra = NULL) {
  n <- length(O); SB <- make_spatial_basis(coords, n_axis = r); Fd <- as.data.frame(F)
  set.seed(seed); folds <- sample(rep(seq_len(cfg$fw_folds), length.out = n))
  s <- rep(0, n); g <- rep(0, n)
  for (it in seq_len(cfg$fw_backfit)) {
    for (f in seq_len(cfg$fw_folds)) { te <- folds == f
      g[te] <- .gbm_fit_predict(Fd[!te, , drop = FALSE], O[!te], s[!te], Fd[te, , drop = FALSE],
                                cfg, seed = seed + 1000L * it + f) }
    sp <- suppressWarnings(stats::glm(O ~ SB, family = stats::binomial(), offset = g))
    s <- as.numeric(stats::predict(sp, type = "link")) - g
  }
  p <- inv_logit(g + s); eps <- 1 / (4 * n)
  list(p0 = pmin(pmax(p, eps), 1 - eps))
}

## ---- a synthetic city with spatially confounded merit and place-aligned harm ----------
synthetic_city <- function(n = 1500L, seed = 7L, n_units = 120L) {
  set.seed(seed)
  units <- data.frame(x = stats::runif(n_units, 0, 30), y = stats::runif(n_units, 0, 25))
  uid <- sample.int(n_units, n, replace = TRUE)
  coords <- cbind(x = units$x[uid] + stats::rnorm(n, 0, 0.3), y = units$y[uid] + stats::rnorm(n, 0, 0.3))
  pi_s <- inv_logit(-0.5 + 1.6 * sin(coords[, 1] / 6) + 1.2 * cos(coords[, 2] / 5))
  A <- stats::rbinom(n, 1, pi_s)
  M <- matrix(stats::rnorm(n * 3), n, 3)
  loc <- cbind(1.2 * sin(coords[, 1] / 6), 0.8 * cos(coords[, 2] / 5), 0.5 * coords[, 1] / 15)
  Fc <- M + loc + matrix(stats::rnorm(n * 3, 0, 0.2), n, 3)
  colnames(Fc) <- c("log_income", "dti", "cltv")
  Fd <- cbind(gov_loan = stats::rbinom(n, 1, 0.3), first_lien = stats::rbinom(n, 1, 0.9))
  eta <- -1 + 0.8 * M[, 1] - 0.5 * M[, 2] + 1.0 * (pi_s - mean(pi_s))
  O <- stats::rbinom(n, 1, inv_logit(eta))
  list(coords = coords, A = A, Fc = Fc, Fd = Fd, O = O, pi_true = pi_s, unit = uid, units = units)
}

TEST_CFG <- list(seed = 20261128L, out_dir = "output_test", k_peers = 15L, eta = 0, B = 99L,
                 M_post = 120L, ranks = c(2L, 3L), rank_primary = 3L, fw_folds = 3L,
                 fw_backfit = 2L, gbm_trees = 150L, gbm_depth = 3L, gbm_shrink = 0.05,
                 gbm_minobs = 10L, gbm_bag = 0.8, incident_shared_uniform = TRUE,
                 outcome_primary = "frisked")
