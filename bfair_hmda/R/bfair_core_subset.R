# R/bfair_core_subset.R
# Functions copied from bfair_simulation/R/01_bfair_core.R that the audits
# need: peer graph, functionals, edge contributions, decision statistic,
# fair-null mean and the lattice basis.

BFAIR_CORE_VERSION <- "2026-08-24e"

bfair_peer_graph <- function(F_resid, k = CFG$k_peers,
                             h_quantile  = CFG$h_quantile,
                             sigma_ridge = CFG$sigma_ridge,
                             h_fixed     = NULL) {
  X <- as.matrix(F_resid)
  n <- nrow(X); p <- ncol(X)
  k <- as.integer(min(k, n - 1L))

  Sigma <- stats::cov(X) + sigma_ridge * diag(p)
  Sinv  <- tryCatch(solve(Sigma), error = function(e) MASS::ginv(Sigma))
  Sinv  <- (Sinv + t(Sinv)) / 2
  ev    <- min(eigen(Sinv, symmetric = TRUE, only.values = TRUE)$values)
  if (!is.finite(ev)) stop("Non-finite inverse feature covariance.")
  ridge_triggered <- ev <= 0
  if (ridge_triggered) Sinv <- Sinv + (abs(ev) + 1e-8) * diag(p)
  L <- chol(Sinv)
  Z <- X %*% t(L)

  nn  <- FNN::get.knn(Z, k = k)
  from <- rep(seq_len(n), each = k)
  to   <- as.vector(t(nn$nn.index))
  i_e  <- pmin(from, to)
  j_e  <- pmax(from, to)
  keep <- !duplicated(cbind(i_e, j_e))
  i_e  <- i_e[keep]; j_e <- j_e[keep]

  d_e <- sqrt(rowSums((Z[i_e, , drop = FALSE] - Z[j_e, , drop = FALSE])^2))
  h <- if (!is.null(h_fixed)) h_fixed else
    unname(stats::quantile(d_e, probs = h_quantile, names = FALSE))
  if (!is.finite(h) || h <= 0) h <- max(1e-8, stats::median(d_e))
  w_e <- exp(-(d_e^2) / (2 * h^2))

  structure(list(
    i = i_e, j = j_e, w = w_e, d = d_e,
    n = n, k = k, h = h, n_edges = length(i_e),
    ridge_triggered = ridge_triggered,
    edge_convention = "undirected_union_unique_i_lt_j"
  ), class = "bfair_peer_graph")
}

bfair_T <- function(O, pi_v, pg, eta = CFG$eta) {
  i <- pg$i; j <- pg$j; w <- pg$w
  dO <- O[j] - O[i]
  cc <- pi_v[j] - pi_v[i]
  gap <- abs(cc)
  V   <- pmax(0, abs(dO) - eta)
  dir <- as.numeric(sign(cc) * dO > 0)
  den <- sum(w)
  if (!is.finite(den) || den <= 0)
    return(c(T_sym = NA_real_, T_dir = NA_real_))
  c(T_sym = sum(w * gap * V)       / den,
    T_dir = sum(w * gap * V * dir) / den)
}
bfair_T_dir <- function(O, pi_v, pg, eta = CFG$eta)
  unname(bfair_T(O, pi_v, pg, eta)["T_dir"])
bfair_T_sym <- function(O, pi_v, pg, eta = CFG$eta)
  unname(bfair_T(O, pi_v, pg, eta)["T_sym"])

bfair_edge_contrib <- function(O, pi_v, pg, eta = CFG$eta,
                               directional = TRUE) {
  i <- pg$i; j <- pg$j; w <- pg$w
  dO  <- O[j] - O[i]
  cc  <- pi_v[j] - pi_v[i]
  V   <- pmax(0, abs(dO) - eta)
  dir <- if (directional) as.numeric(sign(cc) * dO > 0) else 1
  w * abs(cc) * V * dir
}

bfair_Q2a <- function(O, pi_v, pg, eta = CFG$eta) {
  V   <- pmax(0, abs(O[pg$j] - O[pg$i]) - eta)
  den <- sum(pg$w)
  Delta_ind <- if (den > 0) sum(pg$w * V) / den else NA_real_
  T_dir <- bfair_T_dir(O, pi_v, pg, eta)
  c(Delta_ind = Delta_ind,
    ratio_T_over_Delta = if (is.finite(Delta_ind) && Delta_ind > 0)
      T_dir / Delta_ind else NA_real_)
}

bfair_Q2b <- function(O, pi_v, pg, eta = CFG$eta,
                      gamma = CFG$gamma_conc) {
  cvec <- bfair_edge_contrib(O, pi_v, pg, eta, directional = TRUE)
  tot  <- sum(cvec)
  if (!is.finite(tot) || tot <= 0)
    return(c(lambda = NA_real_, n_star = NA_real_, mass = 0))
  ord  <- order(cvec, decreasing = TRUE)
  cum  <- cumsum(cvec[ord]) / tot
  nst  <- which(cum >= gamma)[1]
  c(lambda = nst / length(cvec), n_star = nst, mass = tot)
}

#' Index j = floor(M * alpha) + 1 of the decision order statistic. M * alpha is
#' rounded to 9 decimals first, so a product that should be an integer is one.
bfair_decision_index <- function(M, alpha) {
  stopifnot(M >= 1L, alpha > 0, alpha < 0.5)
  j <- floor(round(M * alpha, 9)) + 1
  as.integer(max(1L, min(M, j)))
}

#' Decision statistic T_dec = T_(j), the lower alpha = 1 - q_tail posterior
#' order statistic.
bfair_decision_statistic <- function(T_draws, q_tail = CFG$q_tail) {
  T_draws <- T_draws[is.finite(T_draws)]
  M <- length(T_draws)
  if (M == 0L) return(NA_real_)
  j <- bfair_decision_index(M, 1 - q_tail)
  sort(T_draws, partial = j)[j]
}

bfair_theta_design <- function(p_true, pi_v, pg, eta = 0) {
  stopifnot(length(p_true) == length(pi_v))
  if (eta >= 1) return(0)
  i <- pg$i; j <- pg$j; w <- pg$w
  pii <- pi_v[i]; pij <- pi_v[j]
  pi_ <- p_true[i]; pj_ <- p_true[j]
  dir_term <- pi_ * (1 - pj_) * (pii > pij) + pj_ * (1 - pi_) * (pij > pii)
  num <- sum(w * abs(pii - pij) * (1 - eta) * dir_term)
  num / sum(w)
}

make_spatial_basis <- function(coords, n_axis = 2L, bandwidth_mult = 1.0,
                               tol = 1e-7) {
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
