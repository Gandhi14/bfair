#!/usr/bin/env Rscript
# R/01_bfair_core.R
# B-Fair core: peer graph, the symmetric and directional disparity
# functionals, SPDE fits of the protected context and of the merit features,
# fair-world (reference) models, the decision statistic and calibration.

BFAIR_CORE_VERSION <- "2026-08-24e"

matern_cor <- function(h, range, nu = 1) {
  kappa <- sqrt(8 * nu) / range
  kh    <- kappa * h
  out   <- rep(1, length(kh))                    # C(0) = 1 by continuity
  pos   <- kh > 0
  out[pos] <- (1 / (2^(nu - 1) * gamma(nu))) *
    (kh[pos])^nu * besselK(kh[pos], nu = nu)
  out
}

#' Simulate one exact Matern GRF, standardised to unit empirical variance.
#' @param coords n x 2 matrix of locations.
#' @param range  SPDE practical range. range <= 0 is a DECLARED SPECIAL CASE
#'               meaning "no spatial component": it returns i.i.d. N(0,1)
#'               noise (spatially unstructured heterogeneity), NOT zeros and
#'               NOT a degenerate 0/0 kernel. Scenario S0 relies on this.
#' @param sigma  marginal standard deviation.
#' @param nu     Matern smoothness (nu = 1 is the SPDE default in 2-D).
simulate_matern_field <- function(coords, range, sigma = 1, nu = 1,
                                  jitter = 1e-8) {
  n <- nrow(coords)
  if (!is.finite(range) || range <= 0) return(rnorm(n, sd = sigma))
  D  <- as.matrix(stats::dist(coords))
  Sg <- sigma^2 * matrix(matern_cor(as.vector(D), range, nu), n, n)
  Sg <- Sg + diag(jitter * sigma^2, n)           # numerical PD safeguard
  L  <- tryCatch(chol(Sg), error = function(e) {
    # Rare: heavy near-duplicate locations. Inflate the nugget once, loudly.
    warning("Matern Cholesky failed; inflating jitter to 1e-6.")
    chol(Sg + diag(1e-6 * sigma^2, n))
  })
  as.vector(crossprod(L, rnorm(n)))
}

spatial_residualise <- function(F_raw, coords,
                                backend  = c("spde", "gam"),
                                n_draws  = 0L,
                                mesh     = NULL,
                                cfg      = CFG) {
  backend <- match.arg(backend)
  F_raw   <- as.matrix(F_raw)
  n <- nrow(F_raw); p <- ncol(F_raw)

  if (backend == "gam" || !HAS_INLA) {
    if (backend == "spde")
      warning("INLA unavailable: residualisation falling back to mgcv GAM. ",
              "Any Part II result produced this way is a PLUG-IN audit.")
    F_res <- matrix(NA_real_, n, p, dimnames = list(NULL, colnames(F_raw)))
    for (j in seq_len(p)) {
      df  <- data.frame(y = F_raw[, j], x1 = coords[, 1], x2 = coords[, 2])
      # Thin-plate regression spline; k capped so the smoother cannot consume
      # the residual d.f. and thereby residualise away genuine merit signal.
      fit <- mgcv::gam(y ~ s(x1, x2, bs = "tp", k = min(60L, max(10L, n %/% 8L))),
                       data = df, method = "REML")
      F_res[, j] <- F_raw[, j] - as.vector(stats::predict(fit, type = "link"))
    }
    return(list(F_resid = F_res, draws = NULL, backend = "gam"))
  }

  ## ---- SPDE backend ------------------------------------------------------
  if (is.null(mesh)) mesh <- make_spde_mesh(coords, cfg)
  spde <- INLA::inla.spde2.pcmatern(
    mesh          = mesh,
    prior.range   = cfg$spde_prior_range,
    prior.sigma   = cfg$spde_prior_sigma
  )
  Aproj <- INLA::inla.spde.make.A(mesh = mesh, loc = coords)

  F_res  <- matrix(NA_real_, n, p, dimnames = list(NULL, colnames(F_raw)))
  # draws[[j]] is an n x n_draws matrix of POSTERIOR DRAWS of ftilde^(j).
  draws  <- if (n_draws > 0L) vector("list", p) else NULL

  for (j in seq_len(p)) {
    stk <- INLA::inla.stack(
      data    = list(y = F_raw[, j]),
      A       = list(Aproj, 1),
      effects = list(list(field = seq_len(spde$n.spde)),
                     list(intercept = rep(1, n))),
      tag     = "est"
    )
    fit <- INLA::inla(
      y ~ 0 + intercept + f(field, model = spde),
      family            = "gaussian",
      data              = INLA::inla.stack.data(stk),
      control.predictor = list(A = INLA::inla.stack.A(stk), compute = FALSE),
      control.compute   = list(config = n_draws > 0L),
      control.inla      = list(int.strategy = "eb")   # empirical Bayes on the
                                                      # hyperparameters: the
                                                      # nuisance model must not
                                                      # dominate runtime
    )
    xi_hat     <- as.vector(Aproj %*% fit$summary.random$field$mean)
    F_res[, j] <- F_raw[, j] - xi_hat

    if (n_draws > 0L) {
      smp <- INLA::inla.posterior.sample(n = n_draws, result = fit,
                                         intern = FALSE, verbose = FALSE)
      idx <- fit$misc$configs$contents
      fld <- idx$start[match("field", idx$tag)] +
               seq_len(spde$n.spde) - 1L
      Xi  <- vapply(smp, function(s) as.vector(Aproj %*% s$latent[fld]),
                    numeric(n))
      draws[[j]] <- F_raw[, j] - Xi          # n x n_draws
    }
  }
  list(F_resid = F_res, draws = draws, backend = "spde", mesh = mesh)
}

bfair_peer_graph <- function(F_resid, k = CFG$k_peers,
                             h_quantile  = CFG$h_quantile,
                             sigma_ridge = CFG$sigma_ridge,
                             h_fixed     = NULL) {
  X <- as.matrix(F_resid)
  n <- nrow(X); p <- ncol(X)
  k <- as.integer(min(k, n - 1L))

  ## ---- (a) Mahalanobis geometry via whitening ---------------------------
  Sigma <- stats::cov(X) + sigma_ridge * diag(p)
  Sinv  <- tryCatch(solve(Sigma), error = function(e) MASS::ginv(Sigma))
  Sinv  <- (Sinv + t(Sinv)) / 2                       # enforce symmetry
  ev    <- min(eigen(Sinv, symmetric = TRUE, only.values = TRUE)$values)
  if (!is.finite(ev)) stop("Non-finite inverse feature covariance.")
  ridge_triggered <- ev <= 0
  if (ridge_triggered) Sinv <- Sinv + (abs(ev) + 1e-8) * diag(p)
  L <- chol(Sinv)                                     # Sinv = L'L
  Z <- X %*% t(L)                                     # whitened coordinates

  ## ---- (b) directed k-NN, then symmetric union -------------------------
  nn  <- FNN::get.knn(Z, k = k)
  from <- rep(seq_len(n), each = k)
  to   <- as.vector(t(nn$nn.index))
  # Canonical ordering + de-duplication implements the union symmetrisation
  # and the "each unordered pair once" convention simultaneously.
  i_e  <- pmin(from, to)
  j_e  <- pmax(from, to)
  keep <- !duplicated(cbind(i_e, j_e))
  i_e  <- i_e[keep]; j_e <- j_e[keep]

  ## ---- edge distances and RBF bandwidth --------------------------------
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

#' Jaccard overlap of two peer-edge sets. Used by the peer-graph stability
#' scenario: a fairness diagnostic that measures a stable local comparison
#' relation must not be an artefact of one graph realisation.
bfair_peer_overlap <- function(pg1, pg2) {
  key <- function(pg) paste(pg$i, pg$j, sep = "-")
  e1 <- key(pg1); e2 <- key(pg2)
  length(intersect(e1, e2)) / length(union(e1, e2))
}

bfair_T <- function(O, pi_v, pg, eta = CFG$eta) {
  i <- pg$i; j <- pg$j; w <- pg$w
  dO <- O[j] - O[i]
  cc <- pi_v[j] - pi_v[i]
  gap <- abs(cc)                                  # |pi(s_i) - pi(s_j)|
  V   <- pmax(0, abs(dO) - eta)                   # symmetric hinge
  dir <- as.numeric(sign(cc) * dO > 0)            # delta_ij
  den <- sum(w)
  if (!is.finite(den) || den <= 0)
    return(c(T_sym = NA_real_, T_dir = NA_real_))
  c(T_sym = sum(w * gap * V)       / den,
    T_dir = sum(w * gap * V * dir) / den)
}

# Convenience wrappers (the directional statistic is the primary one).
bfair_T_dir <- function(O, pi_v, pg, eta = CFG$eta)
  unname(bfair_T(O, pi_v, pg, eta)["T_dir"])
bfair_T_sym <- function(O, pi_v, pg, eta = CFG$eta)
  unname(bfair_T(O, pi_v, pg, eta)["T_sym"])

# Per-edge contribution c_ij = w_ij |Dpi_ij| V_eta delta_ij. Returned
# separately because Q2b operates on the contribution vector, not on T.
bfair_edge_contrib <- function(O, pi_v, pg, eta = CFG$eta,
                               directional = TRUE) {
  i <- pg$i; j <- pg$j; w <- pg$w
  dO  <- O[j] - O[i]
  cc  <- pi_v[j] - pi_v[i]
  V   <- pmax(0, abs(dO) - eta)
  dir <- if (directional) as.numeric(sign(cc) * dO > 0) else 1
  w * abs(cc) * V * dir
}

# Q2a -- per-edge violation density and the disparity ratio.
bfair_Q2a <- function(O, pi_v, pg, eta = CFG$eta) {
  V   <- pmax(0, abs(O[pg$j] - O[pg$i]) - eta)
  den <- sum(pg$w)
  Delta_ind <- if (den > 0) sum(pg$w * V) / den else NA_real_
  T_dir <- bfair_T_dir(O, pi_v, pg, eta)
  c(Delta_ind = Delta_ind,
    ratio_T_over_Delta = if (is.finite(Delta_ind) && Delta_ind > 0)
      T_dir / Delta_ind else NA_real_)
}

# Q2b -- concentration.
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

# Q2c -- outcome-encoding sensitivity.
bfair_Q2c <- function(O_prob, O_bin, pi_v, pg, eta = CFG$eta) {
  T_prob <- bfair_T_dir(O_prob, pi_v, pg, eta)
  T_bin  <- bfair_T_dir(O_bin,  pi_v, pg, eta)
  c(T_prob = T_prob, T_bin = T_bin,
    beta = if (is.finite(T_prob) && T_prob > 0) T_bin / T_prob else NA_real_)
}

make_spde_mesh <- function(coords, cfg = CFG) {
  stopifnot(HAS_INLA)
  bnd <- INLA::inla.nonconvex.hull(as.matrix(coords), convex = 0.08)
  INLA::inla.mesh.2d(loc = as.matrix(coords), boundary = bnd,
                     max.edge = cfg$mesh_max_edge,
                     cutoff   = cfg$mesh_cutoff,
                     offset   = cfg$mesh_offset)
}

fit_pi_spde <- function(A, coords, n_draws = CFG$M_post,
                        mesh = NULL, cfg = CFG) {
  stopifnot(HAS_INLA)
  if (is.null(mesh)) mesh <- make_spde_mesh(coords, cfg)
  spde  <- INLA::inla.spde2.pcmatern(mesh,
                                     prior.range = cfg$spde_prior_range,
                                     prior.sigma = cfg$spde_prior_sigma)
  Aproj <- INLA::inla.spde.make.A(mesh = mesh, loc = as.matrix(coords))
  n     <- length(A)

  stk <- INLA::inla.stack(
    data    = list(y = A, Ntrials = rep(1, n)),
    A       = list(Aproj, 1),
    effects = list(list(field = seq_len(spde$n.spde)),
                   list(intercept = rep(1, n))),
    tag     = "est"
  )
  fit <- INLA::inla(
    y ~ 0 + intercept + f(field, model = spde),
    family            = "binomial",
    Ntrials           = INLA::inla.stack.data(stk)$Ntrials,
    data              = INLA::inla.stack.data(stk),
    control.predictor = list(A = INLA::inla.stack.A(stk), compute = FALSE),
    control.compute   = list(config = TRUE),
    control.inla      = list(int.strategy = "eb")
  )

  ## ---- posterior draws of pi at the observation locations ---------------
  smp <- INLA::inla.posterior.sample(n = n_draws, result = fit,
                                     intern = FALSE, verbose = FALSE)
  cont <- fit$misc$configs$contents
  i_f  <- cont$start[match("field",     cont$tag)] + seq_len(spde$n.spde) - 1L
  i_b  <- cont$start[match("intercept", cont$tag)]
  Pi <- vapply(smp, function(s) {
    inv_logit(as.vector(s$latent[i_b]) + as.vector(Aproj %*% s$latent[i_f]))
  }, numeric(n))                                   # n x n_draws

  list(pi_draws = Pi,
       pi_mean  = rowMeans(Pi),
       range_post = fit$summary.hyperpar["Range for field", "mean"],
       sd_post    = fit$summary.hyperpar["Stdev for field", "mean"],
       mesh = mesh, fit = fit)
}

posterior_fsif <- function(O, feat, pi_obj,
                           eta         = CFG$eta,
                           k           = CFG$k_peers,
                           h_quantile  = CFG$h_quantile,
                           rebuild_graph = TRUE,
                           O_bin       = NULL,
                           gamma       = CFG$gamma_conc,
                           progress    = FALSE) {
  Pi <- pi_obj$pi_draws
  M  <- ncol(Pi)

  has_fdraws <- !is.null(feat$draws)
  M_f <- if (has_fdraws) ncol(feat$draws[[1]]) else 0L
  M   <- if (has_fdraws) min(M, M_f) else M

  ## Plug-in graph at the posterior-mean features: reused when
  ## rebuild_graph = FALSE, and always reported as a comparator.
  pg_plug <- bfair_peer_graph(feat$F_resid, k = k, h_quantile = h_quantile)

  out <- matrix(NA_real_, M, 8,
                dimnames = list(NULL, c("T_sym", "T_dir", "Delta_ind",
                                        "ratio", "lambda", "n_star",
                                        "beta", "n_edges")))
  for (m in seq_len(M)) {
    if (has_fdraws && rebuild_graph) {
      Ftm <- do.call(cbind, lapply(feat$draws, function(Dm) Dm[, m]))
      pg  <- bfair_peer_graph(Ftm, k = k, h_quantile = h_quantile)
    } else {
      pg  <- pg_plug
    }
    pv  <- Pi[, m]
    tt  <- bfair_T(O, pv, pg, eta)
    q2a <- bfair_Q2a(O, pv, pg, eta)
    q2b <- bfair_Q2b(O, pv, pg, eta, gamma)
    bta <- if (!is.null(O_bin))
      unname(bfair_Q2c(O, O_bin, pv, pg, eta)["beta"]) else NA_real_
    out[m, ] <- c(tt["T_sym"], tt["T_dir"], q2a["Delta_ind"],
                  q2a["ratio_T_over_Delta"], q2b["lambda"], q2b["n_star"],
                  bta, pg$n_edges)
    if (progress && m %% 50L == 0L) msg("    posterior draw %d / %d", m, M)
  }

  list(draws = out, M = M,
       fully_bayesian = has_fdraws && rebuild_graph,
       graph_rebuilt  = has_fdraws && rebuild_graph,
       pg_plugin = pg_plug)
}

# ' Q1 decision from a posterior sample of T.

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

#' Decision from a posterior sample of T: reject iff T_dec > tau, which holds
#' iff #{T <= tau} <= j - 1, checked on integer counts.
bfair_decision <- function(T_draws, tau, q_tail = CFG$q_tail,
                           tau_pmean = NA_real_) {
  T_draws <- T_draws[is.finite(T_draws)]
  M       <- length(T_draws)
  j       <- bfair_decision_index(M, 1 - q_tail)
  n_le    <- sum(T_draws <= tau)
  pi_tail <- (M - n_le) / M
  T_dec   <- bfair_decision_statistic(T_draws, q_tail)
  reject  <- as.numeric(T_dec > tau)
  if (is.finite(tau) && !identical(reject, as.numeric(n_le <= j - 1L)))
    stop("bfair_decision(): 1{T_dec > tau} disagrees with 1{#(T <= tau) <= j - 1}. ",
         sprintf("M = %d, j = %d, tau = %.6g, T_dec = %.6g, n_le = %d",
                 M, j, tau, T_dec, n_le), call. = FALSE)
  c(T_pmean = mean(T_draws),
    T_dec   = T_dec,
    T_qtail = unname(stats::quantile(T_draws, q_tail, names = FALSE)),
    T_lo    = unname(stats::quantile(T_draws, 0.025, names = FALSE)),
    T_hi    = unname(stats::quantile(T_draws, 0.975, names = FALSE)),
    pi_tail = pi_tail,
    reject  = reject,
    reject_pmean = if (is.finite(tau_pmean))
      as.numeric(mean(T_draws) > tau_pmean) else NA_real_)
}

# --- The exact finite-design estimand ---
#' Exact conditional expectation of T_dir given the realised design.
#' @param p_true Outcome probability vector (the DGP's p_full, not a fitted
#'   value). Passing fitted probabilities gives a plug-in estimate of the
#'   estimand, not the estimand.
#' @param pi_v Protected-context surface used in the statistic.
#' @param pg Peer graph as returned by bfair_peer_graph(), with components i, j, w.
#' @param eta Indifference tolerance; must match the value used for T_dir.
#' @return Scalar theta_n.
bfair_theta_design <- function(p_true, pi_v, pg, eta = 0) {
  stopifnot(length(p_true) == length(pi_v))
  if (eta >= 1) return(0)
  i <- pg$i; j <- pg$j; w <- pg$w
  pii <- pi_v[i]; pij <- pi_v[j]
  pi_ <- p_true[i]; pj_ <- p_true[j]
  # Directional term: only the ordering that matches the protected-context gap
  # contributes, so exactly one of the two indicators can be non-zero per edge.
  dir_term <- pi_ * (1 - pj_) * (pii > pij) + pj_ * (1 - pi_) * (pij > pii)
  num <- sum(w * abs(pii - pij) * (1 - eta) * dir_term)
  num / sum(w)
}

#' Prespecified 4x4 coordinate-quantile strata. Depends on coordinates only.
make_spatial_strata <- function(coords, n_axis = 4L) {
  cut_q <- function(v) {
    br <- unique(stats::quantile(v, probs = seq(0, 1, length.out = n_axis + 1L),
                                 names = FALSE))
    as.integer(cut(v, breaks = br, include.lowest = TRUE, labels = FALSE))
  }
  as.integer(interaction(cut_q(coords[, 1]), cut_q(coords[, 2]), drop = TRUE))
}

#' Low-rank radial basis in the coordinates, for the spatial null model.
make_spatial_basis <- function(coords, n_axis = 2L, bandwidth_mult = 1.0,
                               tol = 1e-7) {
  n_axis <- as.integer(n_axis)
  if (n_axis < 2L) return(matrix(numeric(0), nrow = nrow(coords), ncol = 0L))

  rx <- range(coords[, 1]); ry <- range(coords[, 2])
  kx <- seq(rx[1], rx[2], length.out = n_axis)
  ky <- seq(ry[1], ry[2], length.out = n_axis)
  knots <- as.matrix(expand.grid(x = kx, y = ky))

  # Knot spacing on the larger axis sets a single isotropic bandwidth.
  spacing <- max(diff(rx), diff(ry)) / (n_axis - 1L)
  b <- bandwidth_mult * spacing

  B <- matrix(0, nrow = nrow(coords), ncol = nrow(knots))
  for (j in seq_len(nrow(knots))) {
    d2 <- (coords[, 1] - knots[j, 1])^2 + (coords[, 2] - knots[j, 2])^2
    B[, j] <- exp(-d2 / (2 * b^2))
  }
  B <- scale(B, center = TRUE, scale = FALSE)
  attr(B, "scaled:center") <- NULL

  # Pivoted QR: keep only columns that add rank above tolerance.
  qrB <- qr(B, tol = tol)
  keep <- sort(qrB$pivot[seq_len(qrB$rank)])
  B <- B[, keep, drop = FALSE]
  colnames(B) <- paste0("sb", seq_len(ncol(B)))
  B
}

#' Build the object describing a reference distribution (fitted once per
#' replicate, then reused for all B resamples).
#' @param spatial_rank Side length of the knot lattice for "restricted_spatial";
#'   the basis has up to spatial_rank^2 columns. Ignored by every other method.
prepare_reference <- function(method, O, F_resid, coords,
                              p0_oracle = NULL, n_merit_strata = 10L,
                              spatial_rank = 2L, spatial_bandwidth_mult = 1.0) {
  method <- match.arg(method, c("global_perm", "spatial_strata",
                                "merit_strata", "restricted_boot",
                                "restricted_spatial", "oracle_boot"))
  # Checked AFTER match.arg so that the method name is already canonical.
  if (method == "restricted_spatial" &&
      (length(spatial_rank) != 1L || is.na(spatial_rank) || spatial_rank < 2L))
    stop("prepare_reference(): 'restricted_spatial' requires spatial_rank >= 2; ",
         "received ", paste(format(spatial_rank), collapse = ", "),
         ". A scenario row is missing its spatial_rank column.", call. = FALSE)
  if (method == "global_perm")
    return(list(method = method))

  if (method == "spatial_strata")
    return(list(method = method,
                strata = make_spatial_strata(coords, n_axis = 4L)))

  if (method == "oracle_boot") {
    if (is.null(p0_oracle))
      stop("oracle_boot requires the known fair-DGP probabilities p0_oracle.")
    return(list(method = method, p_hat = p0_oracle))
  }

  if (method == "restricted_spatial") {
    SB <- make_spatial_basis(coords, n_axis = spatial_rank,
                             bandwidth_mult = spatial_bandwidth_mult)
    df <- data.frame(O = O, as.data.frame(F_resid), as.data.frame(SB))
    fit <- suppressWarnings(
      stats::glm(O ~ ., data = df, family = stats::binomial()))
    phat <- unname(stats::fitted(fit))

    eps <- 1 / (4 * length(O))
    n_clipped <- sum(phat < eps | phat > 1 - eps)
    phat <- pmin(pmax(phat, eps), 1 - eps)

    return(list(method = method, p_hat = phat, glm_fit = fit,
                spatial_rank = spatial_rank, n_basis = ncol(SB),
                n_clipped = n_clipped,
                converged = isTRUE(fit$converged)))
  }

  # Restricted merit-only logistic fit, shared by merit_strata and
  # restricted_boot. Note the ABSENCE of any pi(s) or coordinate term: that
  # absence IS the null hypothesis.
  df  <- data.frame(O = O, as.data.frame(F_resid))
  fit <- suppressWarnings(stats::glm(O ~ ., data = df, family = stats::binomial()))
  phat <- unname(stats::fitted(fit))

  if (method == "restricted_boot")
    return(list(method = method, p_hat = phat, glm_fit = fit))

  # Deterministic tie-breaking: "first", never "random".
  strata <- as.integer(cut(rank(phat, ties.method = "first"),
                           breaks = n_merit_strata, labels = FALSE,
                           include.lowest = TRUE))
  list(method = method, strata = strata, p_hat = phat)
}

#' Draw one outcome vector from a prepared reference distribution.
draw_null_outcome <- function(O, ref, seed) {
  set.seed(seed)
  m <- ref$method
  if (m == "global_perm") return(sample(O, length(O), replace = FALSE))
  if (m %in% c("restricted_boot", "restricted_spatial", "oracle_boot"))
    return(stats::rbinom(length(O), size = 1L, prob = ref$p_hat))
  # Within-stratum permutation (spatial_strata, merit_strata). Singleton
  # strata are necessarily left unchanged; this is a known, bounded loss of
  # randomisation support and is recorded as n_singleton in the drivers.
  O_star <- O
  for (s in unique(ref$strata)) {
    idx <- which(ref$strata == s)
    if (length(idx) > 1L) O_star[idx] <- sample(O[idx], length(idx))
  }
  O_star
}

zp_statistic <- function(O, pi_v, coords, n_axis) {
  gx <- pmin(n_axis, 1L + floor(coords[, 1] * n_axis))
  gy <- pmin(n_axis, 1L + floor(coords[, 2] * n_axis))
  cell <- as.integer(interaction(gx, gy, drop = TRUE))
  agg  <- tapply(seq_along(O), cell, function(idx)
    c(mean(O[idx]), mean(pi_v[idx]), length(idx)))
  M <- do.call(rbind, agg)
  keep <- M[, 3] >= 5L                        # cells with < 5 units are noise
  if (sum(keep) < 2L) return(NA_real_)
  M <- M[keep, , drop = FALSE]
  hi <- M[, 2] >= stats::median(M[, 2])
  if (all(hi) || !any(hi)) return(NA_real_)
  wm <- function(sel) sum(M[sel, 1] * M[sel, 3]) / sum(M[sel, 3])
  abs(wm(hi) - wm(!hi))
}

zp_test <- function(O, pi_v, coords, ref, B, seed_base,
                    grids = CFG$zp_grids, alpha = CFG$alpha) {
  G <- length(grids)
  T_obs <- vapply(grids, function(g) zp_statistic(O, pi_v, coords, g), numeric(1))
  T_null <- matrix(NA_real_, B, G)
  for (b in seq_len(B)) {
    O_star <- draw_null_outcome(O, ref, seed = seed_base + b)
    T_null[b, ] <- vapply(grids, function(g)
      zp_statistic(O_star, pi_v, coords, g), numeric(1))
  }
  p_raw <- vapply(seq_len(G), function(g)
    perm_pval(T_null[, g], T_obs[g]), numeric(1))
  p_bonf <- min(1, min(p_raw, na.rm = TRUE) * G)   # Bonferroni over partitions
  c(zp_p_min_raw = min(p_raw, na.rm = TRUE),
    zp_p_bonf    = p_bonf,
    zp_reject    = as.numeric(p_bonf <= alpha),
    zp_best_grid = grids[which.min(p_raw)])
}

bfair_morans_i <- function(z, coords, k = 8L) {
  n  <- length(z)
  nn <- FNN::get.knn(as.matrix(coords), k = min(k, n - 1L))
  zc <- z - mean(z)
  num <- 0; W <- 0
  for (i in seq_len(n)) {
    nb <- nn$nn.index[i, ]
    w  <- rep(1 / length(nb), length(nb))     # row-standardised
    num <- num + sum(w * zc[i] * zc[nb])
    W   <- W + sum(w)
  }
  (n / W) * num / sum(zc^2)
}
