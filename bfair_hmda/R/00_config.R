# R/00_config.R
# HMDA audit: declarations (merit features, fair worlds, protected context,
# functional, peer graph, M, B) and small utilities. Fixed before outcomes
# are examined and written to the run manifest.

APP_VERSION <- "hmda-2026-10-27a"
options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(MASS); library(FNN); library(Matrix); library(gbm)
  library(ggplot2); library(patchwork); library(jsonlite)
})
HAS_INLA <- requireNamespace("INLA", quietly = TRUE) &&
            requireNamespace("fmesher", quietly = TRUE)

CFG <- list(
  data_path     = NA_character_,        # final_hdma_csv
  centroid_path = NA_character_,        # Census tract centroids for Illinois
  out_dir   = "output_hmda",
  seed      = 20261027L,
  core_path = NULL,

  ## ---- population ---------------------------------------------------------------

  ## ---- STEP 1: comparability ----------------------------------------------------
  cltv_cap = 150,
  residualise_continuous = TRUE,
  resid_prior_range = c(2, 0.05),        # km; standardised features
  resid_prior_sigma = c(1, 0.05),

  ## ---- protected context: RESIDENT composition by tract --------------------------
  prior_range = c(2, 0.05),             # km
  prior_sigma = c(3, 0.05),             # logit scale
  mesh_max_edge = c(0.7, 5), mesh_cutoff = 0.2, mesh_offset = c(2, 8),
  mesh_convex = 2,
  inla_threads = "4:1",
  M_post = 1000L,

  ## ---- functional and peer graph (as in Chapter 6 and the SQF audit) ------------
  alpha = 0.05, q_tail = 0.95, eta = 0,
  k_peers = 20L, h_quantile = 0.5, sigma_ridge = 1e-6, gamma_conc = 0.8,
  h_positive_only = TRUE, tie_jitter = 1e-6,
  k_sens = c(10L, 40L),

  ## ---- STEP 2: declared fair worlds ---------------------------------------------
  ranks = c(2L, 3L, 4L, 5L), rank_primary = 3L,
  lender_min_apps = 30L,                 # lenders below pooled into "other"
  include_lender_world = TRUE,           # secondary declaration: lender legitimate
  fw_folds = 5L, fw_backfit = 3L,
  gbm_trees = 1000L, gbm_depth = 4L, gbm_shrink = 0.05, gbm_minobs = 20L,
  gbm_bag = 0.8,
  include_linear_world = TRUE,
  incident_shared_uniform = FALSE,       # applications are independent units

  ## ---- STEP 5 ------------------------------------------------------------------------
  B = 499L, chunk_M = 50L, chunk_K = 100L
)

apply_quick <- function(cfg) {
  cfg$M_post <- 100L; cfg$B <- 49L; cfg$gbm_trees <- 200L; cfg$fw_backfit <- 2L
  cfg$ranks <- c(2L, 3L); cfg$k_sens <- integer(0); cfg
}

inv_logit <- function(x) stats::plogis(pmax(pmin(x, 30), -30))
logit     <- function(p) stats::qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12))
perm_pval <- function(T_null, T_obs, tail = c("upper", "lower")) {
  tail <- match.arg(tail); T_null <- T_null[is.finite(T_null)]; B <- length(T_null)
  if (B == 0L) return(NA_real_)
  (1 + if (tail == "upper") sum(T_null >= T_obs) else sum(T_null <= T_obs)) / (B + 1)
}
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), sprintf(...), "\n", sep = "")
load_core <- function(cfg) {
  if (!is.null(cfg$core_path) && file.exists(cfg$core_path)) source(cfg$core_path)
  else source(file.path(if (exists("APP_DIR")) APP_DIR else ".", "R", "bfair_core_subset.R"))
  msg("Core: %s", BFAIR_CORE_VERSION)
}
