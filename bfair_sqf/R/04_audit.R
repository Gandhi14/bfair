# R/04_audit.R
# Steps 4-5: posterior of T_dir and design-conditional calibration.
# For binary O, T_dir is bilinear in O,
#     T_dir(O; pi) = (1 - eta) [ sum_k u_k(pi) O_k - sum_e c_e(pi) O_i O_j ],
# so T for all M draws and K outcome vectors is two matrix products.

tdir_matrix <- function(Ostar, Pi, pg, cfg, check = 6L) {
  Ostar <- as.matrix(Ostar); storage.mode(Ostar) <- "double"
  n <- nrow(Ostar); K <- ncol(Ostar); M <- ncol(Pi)
  i <- pg$i; j <- pg$j; E <- length(i)
  wn <- pg$w / sum(pg$w)
  Jinc <- Matrix::sparseMatrix(i = j, j = seq_len(E), x = 1, dims = c(n, E))
  Iinc <- Matrix::sparseMatrix(i = i, j = seq_len(E), x = 1, dims = c(n, E))
  out <- matrix(NA_real_, M, K)
  m_blocks <- split(seq_len(M), ceiling(seq_len(M) / cfg$chunk_M))
  k_blocks <- split(seq_len(K), ceiling(seq_len(K) / cfg$chunk_K))
  for (mb in m_blocks) {
    D <- Pi[j, mb, drop = FALSE] - Pi[i, mb, drop = FALSE]          # E x m
    U <- as.matrix(Jinc %*% (wn * pmax(D, 0)) + Iinc %*% (wn * pmax(-D, 0)))
    C <- wn * abs(D); rm(D)
    for (kb in k_blocks) {
      Ok <- Ostar[, kb, drop = FALSE]
      P  <- Ok[i, , drop = FALSE] * Ok[j, , drop = FALSE]           # E x k
      out[mb, kb] <- (1 - cfg$eta) * (crossprod(U, Ok) - crossprod(C, P))
    }
  }
  ## exactness check against the scalar reference implementation
  set.seed(1L)
  for (t in seq_len(check)) {
    m <- sample.int(M, 1L); k <- sample.int(K, 1L)
    ref <- bfair_T_dir(Ostar[, k], Pi[, m], pg, cfg$eta)
    if (abs(out[m, k] - ref) > 1e-11)
      stop(sprintf("tdir_matrix(): entry (%d, %d) = %.17g but bfair_T_dir() = %.17g",
                   m, k, out[m, k], ref), call. = FALSE)
  }
  out
}

#' T_sym for every posterior draw at the observed outcomes.
tsym_draws <- function(O, Pi, pg) {
  V  <- abs(O[pg$j] - O[pg$i])
  wn <- pg$w / sum(pg$w)
  as.numeric(crossprod(abs(Pi[pg$j, , drop = FALSE] - Pi[pg$i, , drop = FALSE]), wn * V))
}

#' Peer graph for discrete merit features.
build_peer_graph <- function(F, cfg, k = cfg$k_peers, seed = cfg$seed) {
  X <- as.matrix(F); n <- nrow(X); p <- ncol(X)
  Sigma <- stats::cov(X) + cfg$sigma_ridge * diag(p)
  Sinv  <- tryCatch(solve(Sigma), error = function(e) MASS::ginv(Sigma))
  Sinv  <- (Sinv + t(Sinv)) / 2
  ev    <- min(eigen(Sinv, symmetric = TRUE, only.values = TRUE)$values)
  if (ev <= 0) Sinv <- Sinv + (abs(ev) + 1e-8) * diag(p)
  Z <- X %*% t(chol(Sinv))                                   # whitened
  set.seed(seed + 11L)
  Zj <- Z + matrix(stats::rnorm(n * p, 0, cfg$tie_jitter), n, p)
  # search on the perturbed coordinates (random tie-breaking) ...
  pg <- bfair_peer_graph(Zj, k = k, h_quantile = cfg$h_quantile,
                         sigma_ridge = cfg$sigma_ridge, h_fixed = 1)
  # ... distances, bandwidth and weights on the unperturbed ones (Z is already
  # whitened, so Euclidean distance in Z is the Mahalanobis distance in F).
  d <- unname(sqrt(rowSums((Z[pg$i, , drop = FALSE] - Z[pg$j, , drop = FALSE])^2)))
  pos <- d > 1e-9
  h <- unname(stats::quantile(if (isTRUE(cfg$h_positive_only)) d[pos] else d,
                              cfg$h_quantile, names = FALSE))
  pg$d <- d; pg$h <- h; pg$w <- exp(-(d^2) / (2 * h^2))
  pg$h_rule <- if (isTRUE(cfg$h_positive_only)) "quantile of positive edge distances" else
    "quantile of edge distances"
  pg$tie_break <- sprintf("seeded jitter, sd %.0e (whitened units)", cfg$tie_jitter)
  pg$share_identical_edges <- mean(!pos)
  pg
}

#' Audit one outcome: posterior summaries, then calibration under every
#' declared fair world on common random numbers.
audit_outcome <- function(O, F, coords, ctx, pg, cfg, label, U = NULL,
                          extra_worlds = list()) {
  t0 <- Sys.time()
  n <- length(O); Pi <- ctx$Pi; M <- ncol(Pi); B <- cfg$B
  pi_bar <- ctx$pi_mean

  ## ---- STEP 4: posterior of the disparity at the observed outcomes -----------
  T_obs_draws <- as.numeric(tdir_matrix(matrix(O, ncol = 1), Pi, pg, cfg))
  Ts_draws <- tsym_draws(O, Pi, pg)
  T_dec_obs <- bfair_decision_statistic(T_obs_draws, cfg$q_tail)
  q2a <- bfair_Q2a(O, pi_bar, pg, cfg$eta)
  q2b <- bfair_Q2b(O, pi_bar, pg, cfg$eta, cfg$gamma_conc)
  posterior <- data.frame(
    outcome = label, n = n, prevalence = mean(O), M = M,
    T_dir_mean = mean(T_obs_draws),
    T_dir_lo = unname(stats::quantile(T_obs_draws, 0.025)),
    T_dir_hi = unname(stats::quantile(T_obs_draws, 0.975)),
    T_dec = T_dec_obs,
    T_sym_mean = mean(Ts_draws),
    directional_share = mean(T_obs_draws) / mean(Ts_draws),
    Delta_ind = unname(q2a["Delta_ind"]),
    lambda_conc = unname(q2b["lambda"]))

  ## ---- STEP 2 / 5: fair worlds and calibration --------------------------------
  worlds <- fit_worlds(O, F, coords, cfg, extra_worlds)
  if (is.null(U)) { set.seed(cfg$seed + 7L); U <- matrix(stats::runif(n * B), n, B) }
  rows <- list(); nulls <- list()
  for (wn in names(worlds)) {
    fw <- worlds[[wn]]
    Ostar <- (U < fw$p0) * 1
    Tm <- tdir_matrix(Ostar, Pi, pg, cfg)
    Tdec_null <- apply(Tm, 2L, bfair_decision_statistic, q_tail = cfg$q_tail)
    rm(Tm)
    dc <- discordance_check(O, fw$p0, pg)
    p  <- perm_pval(Tdec_null, T_dec_obs, "upper")
    rows[[wn]] <- data.frame(
      outcome = label, world = wn, r = fw$r, n_basis = fw$n_basis,
      flexible = fw$flexible, B = B,
      T_dec = T_dec_obs, benchmark = mean(Tdec_null), sd = stats::sd(Tdec_null),
      threshold = unname(stats::quantile(Tdec_null, 1 - cfg$alpha)),
      p_value = p, z = (T_dec_obs - mean(Tdec_null)) / stats::sd(Tdec_null),
      flagged = p <= cfg$alpha,
      disc_observed = unname(dc["observed"]), disc_expected = unname(dc["expected"]),
      pedestal_at_pi_mean = bfair_theta_design(fw$p0, pi_bar, pg, cfg$eta),
      brier = fw$brier, n_clipped = fw$n_clipped, glm_converged = fw$converged)
    nulls[[wn]] <- Tdec_null
    msg("  %-8s %-32s T_dec %.5f  bench %.5f  thr %.5f  p %.3f  disc %.3f/%.3f",
        label, wn, T_dec_obs, mean(Tdec_null), rows[[wn]]$threshold, p,
        dc["observed"], dc["expected"])
  }
  list(posterior = posterior, calibration = do.call(rbind, rows),
       nulls = nulls, T_draws = T_obs_draws,
       p0 = lapply(worlds, `[[`, "p0"),
       secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

#' Descriptive Step-6 output: where the excess discordance sits.
local_excess <- function(O, p0, pi_bar, pg, group) {
  i <- pg$i; j <- pg$j; w <- pg$w / sum(pg$w)
  d <- pi_bar[j] - pi_bar[i]
  obs <- w * abs(d) * ((d > 0) * O[j] * (1 - O[i]) + (d < 0) * O[i] * (1 - O[j]))
  exp <- w * abs(d) * ((d > 0) * p0[j] * (1 - p0[i]) + (d < 0) * p0[i] * (1 - p0[j]))
  ex <- obs - exp
  per_stop <- numeric(length(O))
  per_stop <- per_stop + tabulate_sum(i, ex / 2, length(O)) + tabulate_sum(j, ex / 2, length(O))
  agg <- stats::aggregate(per_stop, by = list(group = group), FUN = sum)
  names(agg)[2] <- "excess"
  agg$n <- as.numeric(table(group)[as.character(agg$group)])
  agg[order(-agg$excess), ]
}
tabulate_sum <- function(idx, val, n) {
  out <- numeric(n); s <- rowsum(val, idx); out[as.integer(rownames(s))] <- s[, 1]; out
}
