# R/00_config.R
# SQF audit: declarations (protected group, outcomes, merit indicators, fair
# worlds, functional, peer graph, M, B) and small utilities. Fixed before
# outcomes are examined and written to the run manifest.

APP_VERSION <- "sqf-2026-10-25a"

options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(MASS)        # ginv() fallback inside bfair_peer_graph()
  library(FNN)         # k-NN in whitened merit space
  library(Matrix)      # sparse incidence matrices for the vectorised functional
  library(gbm)         # flexible merit component of the fair world
  library(readxl)      # the SQF release is an .xlsx workbook
  library(ggplot2)
  library(patchwork)
  library(jsonlite)
})

HAS_INLA <- requireNamespace("INLA", quietly = TRUE) &&
            requireNamespace("fmesher", quietly = TRUE)

CFG <- list(
  ## ---- bookkeeping --------------------------------------------------------
  data_path = "sqf-2025.xlsx",          # NYPD SQF 2025 release, sheet 1
  out_dir   = "output_sqf",
  seed      = 20261025L,
  core_path = NULL,                     # path to bfair_simulation/R/01_bfair_core.R;
                                        # NULL uses bfair_core_subset.R

  ## ---- STEP 1: comparability (merit) declarations ---------------------------
  crime_min_count = 300L,               # suspected-crime categories with fewer
                                        # stops are pooled into OTHER
  # Residualisation applies to continuous features only; all SQF merit features
  # are binary, so Step 1 leaves them unchanged.
  residualise_continuous = TRUE,

  ## ---- protected attribute and outcomes ---------------------------------------
  protected_races = c("BLACK", "BLACK HISPANIC", "WHITE HISPANIC"),
  protected_races_sens = c("BLACK", "BLACK HISPANIC"),   # sensitivity analysis
  outcome_primary    = "frisked",       # declared primary outcome
  outcomes_secondary = c("searched", "force"),           # exploratory, Holm

  ## ---- functional and peer graph (as in Chapter 6) ---------------------------
  alpha       = 0.05,
  q_tail      = 0.95,                   # T_dec = 51st smallest of M = 1000
  eta         = 0,
  k_peers     = 20L,
  h_quantile  = 0.50,
  sigma_ridge = 1e-6,
  gamma_conc  = 0.80,
  # With binary merit features many peers are identical, so the median edge
  # distance can be 0. The bandwidth is then the median of the POSITIVE edge
  # distances (declared rule), otherwise every non-identical peer gets weight 0.
  h_positive_only = TRUE,
  # Ties among identical merit profiles are broken uniformly at random (seeded):
  # the k-d tree's own tie order is associated with the outcomes. See
  # build_peer_graph() in 04_audit.R.
  tie_jitter = 1e-6,
  k_sens = c(10L, 40L),                 # sensitivity analysis

  ## ---- STEP 2: the declared fair world ---------------------------------------
  ranks        = c(2L, 3L, 4L, 5L),     # the full frontier is always reported
  rank_primary = 3L,                    # operating point carried over from the
                                        # simulation study (Chapter 6), declared
                                        # before these outcomes were analysed
  fw_folds   = 5L,
  fw_backfit = 3L,                      # backfitting sweeps for g and B_r zeta
  # One fair-world uniform per incident: people stopped together (same date,
  # time and address) share their draw. Sensitivity: one stop per incident.
  incident_shared_uniform = TRUE,
  gbm_trees  = 1000L,
  gbm_depth  = 4L,
  gbm_shrink = 0.05,
  gbm_minobs = 20L,
  gbm_bag    = 0.8,
  include_linear_world = TRUE,          # Chapter-5-literal linear world, reported
                                        # as a misspecification diagnostic only

  ## ---- STEP 3: protected-context surface (SPDE-INLA), coordinates in km ------
  M_post        = 1000L,
  mesh_max_edge = c(0.4, 4),
  mesh_cutoff   = 0.1,
  mesh_offset   = c(1, 6),
  mesh_convex   = 1,
  prior_range   = c(1, 0.05),           # P(range < 1 km) = 0.05
  prior_sigma   = c(2, 0.05),           # P(sigma > 2)    = 0.05 (logit scale)
  inla_threads  = "4:1",

  ## ---- STEP 5: calibration -----------------------------------------------------
  B       = 499L,
  chunk_M = 50L,                        # posterior draws per block
  chunk_K = 50L                         # outcome vectors per block
)

## ---- quick mode for testing ---------------------------------------------------
apply_quick <- function(cfg) {
  cfg$M_post <- 100L; cfg$B <- 49L; cfg$gbm_trees <- 200L; cfg$fw_backfit <- 2L
  cfg$ranks <- c(2L, 3L); cfg$k_sens <- integer(0)
  cfg
}

## ---- utilities (as in bfair_simulation/R/00_setup.R) -----------------------------
inv_logit <- function(x) stats::plogis(pmax(pmin(x, 30), -30))
logit     <- function(p) stats::qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12))

wilson_ci <- function(x, B, level = 0.95) {
  if (B == 0L) return(c(lower = NA_real_, upper = NA_real_))
  z  <- stats::qnorm(1 - (1 - level) / 2)
  ph <- x / B
  den <- 1 + z^2 / B
  ctr <- (ph + z^2 / (2 * B)) / den
  hw  <- z * sqrt(ph * (1 - ph) / B + z^2 / (4 * B^2)) / den
  c(lower = max(0, ctr - hw), upper = min(1, ctr + hw))
}

perm_pval <- function(T_null, T_obs, tail = c("upper", "lower")) {
  tail <- match.arg(tail)
  T_null <- T_null[is.finite(T_null)]
  B <- length(T_null)
  if (B == 0L) return(NA_real_)
  hits <- if (tail == "upper") sum(T_null >= T_obs) else sum(T_null <= T_obs)
  (1 + hits) / (B + 1)
}

msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), sprintf(...), "\n", sep = "")

load_core <- function(cfg) {
  if (!is.null(cfg$core_path) && file.exists(cfg$core_path)) {
    source(cfg$core_path)
    msg("Core: sourced %s (version %s)", cfg$core_path, BFAIR_CORE_VERSION)
  } else {
    here <- if (exists("APP_DIR")) APP_DIR else "."
    source(file.path(here, "R", "bfair_core_subset.R"))
    msg("Core: bfair_core_subset.R (verbatim subset of 01_bfair_core.R %s)", BFAIR_CORE_VERSION)
  }
  invisible(TRUE)
}

