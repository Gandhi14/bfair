#!/usr/bin/env Rscript
# R/02_dgp.R
# Data-generating process for one simulated city: protected context pi(s),
# merit features, benign spatial outcome field, and the outcome with injected
# unfairness of magnitude delta aligned with pi.

#' Deterministic nonlinear spatial trends for the three merit features.
feature_trend <- function(coords) {
  x <- coords[, 1]; y <- coords[, 2]
  cbind(
    g1 = sin(2 * pi * x) + 0.5 * cos(3 * pi * y),
    g2 = (x - 0.5)^2 * 3 - (y - 0.5)^2 * 2,
    g3 = 0.8 * sin(pi * (x + y))
  )
}

#' Simulate one B-Fair data set.
#' @param n            sample size.
#' @param delta        unfairness magnitude; delta = 0 is the fair null.
#' @param rho_pi       practical range of the protected-context field
#'                     (0 = spatially unstructured demographic heterogeneity).
#' @param rho_f        practical range of the feature fields.
#' @param rho_out      practical range of the residual outcome field.
#' @param a_out        amplitude of the residual outcome field (0 switches off
#'                     residual spatial outcome dependence entirely).
#' @param merit_effect scalar multiplier on gamma; 0 gives a merit-free
#'                     outcome (used only by the degenerate S0 check).
#' @param kappa_align  alignment of the unfairness driver with pi(s); 1 =
#'                     fully protected-context-driven, 0 = an independent
#'                     spatial field.
#' @param minority_share target mean of pi(s); the field intercept is solved so
#'                     that mean(pi) matches it. Used by the class-imbalance
#'                     robustness scenario (e.g. 0.20 vs 0.50).
#' @param feature_jitter s.d. of extra noise added to the RAW features AFTER
#'                     generation; used by the peer-graph stability scenario to
#'                     perturb the metric without changing the outcome.
#' @param merit_curv   centred curvature of the merit-outcome relationship,
#'                     eta_c = eta + merit_curv * (eta^2 - mean(eta^2)).
#'                     Applied AFTER every random draw, so merit_curv = 0 returns
#'                     data bit-identical to the generator without the argument.
#' @param seed         explicit stream seed (see seed_for()).
simulate_bfair_data <- function(n            = 800L,
                                delta        = 0,
                                rho_pi       = 0.25,
                                rho_f        = 0.25,
                                rho_out      = 0,
                                a_out        = 0,
                                merit_effect = 1,
                                kappa_align  = 1,
                                minority_share = 0.35,
                                feature_jitter = 0,
                                merit_curv   = 0,
                                sigma_f      = 0.20,
                                gamma_merit  = c(0.9, -0.6, 0.4),
                                seed         = 1L) {

  set.seed(seed)

  ## ---- locations --------------------------------------------------------
  coords <- cbind(runif(n), runif(n))

  ## ---- (1) protected-context surface -----------------------------------
  z_pi <- simulate_matern_field(coords, range = rho_pi)
  z_pi <- as.numeric(scale(z_pi))            # unit variance: makes a_pi
                                             # interpretable across ranges
  a_pi <- 0.90
  # Solve the intercept so that mean(pi) equals the requested minority share.
  # Without this, changing rho_pi or minority_share would silently change
  # prevalence and contaminate every comparison across scenarios.
  b0 <- stats::uniroot(
    function(b) mean(inv_logit(b + a_pi * z_pi)) - minority_share,
    interval = c(-12, 12), tol = 1e-8
  )$root
  pi_true <- inv_logit(b0 + a_pi * z_pi)
  A <- stats::rbinom(n, size = 1L, prob = pi_true)

  ## ---- (2) latent merit and observed features --------------------------
  M <- cbind(stats::rnorm(n), stats::rnorm(n), stats::rnorm(n))
  colnames(M) <- paste0("m", 1:3)

  z_f <- cbind(as.numeric(scale(simulate_matern_field(coords, rho_f))),
               as.numeric(scale(simulate_matern_field(coords, rho_f))),
               as.numeric(scale(simulate_matern_field(coords, rho_f))))
  a_f <- c(0.70, 0.50, 0.35)                 # decreasing spatial confounding
  G   <- feature_trend(coords)

  # The TRUE spatial component of each feature. Subtracting it defines the
  # oracle residualisation.
  spatial_part <- sweep(z_f, 2, a_f, `*`) + G
  F_raw <- M + spatial_part +
    matrix(stats::rnorm(n * 3, sd = sigma_f), n, 3)
  colnames(F_raw) <- paste0("f", 1:3)

  # Optional metric perturbation for the peer-graph stability scenario. It
  # touches ONLY the features used to build the graph, never the outcome, so
  # any change in the audit is attributable to graph instability alone.
  if (feature_jitter > 0)
    F_raw <- F_raw + matrix(stats::rnorm(n * 3, sd = feature_jitter), n, 3)

  F_resid_oracle <- F_raw - spatial_part
  colnames(F_resid_oracle) <- paste0("ftilde", 1:3)

  ## ---- (3) merit-driven fair propensity --------------------------------
  # eta uses the oracle residualised features.
  eta_merit <- merit_effect * as.vector(F_resid_oracle %*% gamma_merit)
  # Curvature term (B9, B10). Deterministic, uses no random numbers, and is
  # skipped at merit_curv = 0.
  if (merit_curv != 0)
    eta_merit <- eta_merit + merit_curv * (eta_merit^2 - mean(eta_merit^2))

  ## ---- (4) residual spatial outcome dependence -------------------------
  z_out <- if (a_out > 0)
    as.numeric(scale(simulate_matern_field(coords, range = rho_out))) else
    rep(0, n)
  eta_fair <- eta_merit + a_out * z_out

  ## ---- (5) unfairness injection ----------------------------------------
  pi_c <- pi_true - mean(pi_true)
  if (kappa_align < 1) {
    u    <- as.numeric(scale(simulate_matern_field(coords, range = rho_pi)))
    # Match the spread of u to that of pi_c so kappa_align interpolates
    # between two drivers of COMPARABLE magnitude; otherwise kappa_align
    # would confound alignment with effect size.
    u_c  <- u * (stats::sd(pi_c) / max(stats::sd(u), 1e-8))
    drive <- kappa_align * pi_c + (1 - kappa_align) * u_c
  } else {
    drive <- pi_c
    u_c   <- NULL
  }

  eta_full <- eta_fair + delta * drive
  p_full   <- inv_logit(eta_full)
  p0       <- inv_logit(eta_fair)             # delta forced to 0: the TRUE
                                              # fair-null probability
  O <- stats::rbinom(n, size = 1L, prob = p_full)

  ## ---- (6) return -------------------------------------------------------
  list(
    coords = coords,
    A = A, pi_true = pi_true,
    M = M, F_raw = F_raw, F_resid_oracle = F_resid_oracle,
    O = O,                    # binary realised outcome (1 = adverse)
    O_prob = p_full,          # outcome probability (for Q2c encoding ratio)
    p0_oracle = p0,           # fair-null probability (for the oracle bootstrap)
    eta_merit = eta_merit, z_out = z_out, drive = drive,
    params = list(n = n, delta = delta, rho_pi = rho_pi, rho_f = rho_f,
                  rho_out = rho_out, a_out = a_out,
                  merit_effect = merit_effect, kappa_align = kappa_align,
                  minority_share = minority_share,
                  feature_jitter = feature_jitter, merit_curv = merit_curv,
                  sigma_f = sigma_f, gamma_merit = gamma_merit,
                  b0_pi = b0, a_pi = a_pi, seed = seed)
  )
}

# --- MAUP / areal aggregation utility ---
areal_partition <- function(coords, n_axis, offset = 0) {
  x <- (coords[, 1] + offset) %% 1
  y <- (coords[, 2] + offset) %% 1
  gx <- pmin(n_axis, 1L + floor(x * n_axis))
  gy <- pmin(n_axis, 1L + floor(y * n_axis))
  as.integer(interaction(gx, gy, drop = TRUE))
}
