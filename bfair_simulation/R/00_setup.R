#!/usr/bin/env Rscript
# R/00_setup.R
# Simulation study (Chapter 6): configuration, packages, execution modes,
# deterministic seeds (seed_for), numerical utilities and the parallel
# replicate runner shared by every other script.

options(stringsAsFactors = FALSE, warn = 1)
RNGkind("L'Ecuyer-CMRG")

BFAIR_CODE_VERSION <- "2026-08-24e"

# Turn silent partial argument matching into a visible warning.
options(warnPartialMatchArgs = TRUE, warnPartialMatchDollar = TRUE)

# --- Dependencies ---
suppressPackageStartupMessages({
  library(MASS)
  library(FNN)
  library(mgcv)
  library(parallel)
})

HAS_INLA <- requireNamespace("INLA", quietly = TRUE)
if (HAS_INLA) suppressPackageStartupMessages(library(INLA))

# --- Execution mode ---
.args <- commandArgs(trailingOnly = TRUE)
SIM_MODE <- if ("--quick" %in% .args) {
  "quick"
} else if ("--strict" %in% .args) {
  "strict"
} else {
  "standard"
}

MODE_CFG <- switch(
  SIM_MODE,
  quick    = list(n = 300L,  B_rep =  12L, B_perm =   99L, M_post =  200L,
                  B_rep_p2_null =  12L, B_rep_p2_power =  12L,
                  B_cal_p1 =  24L, B_cal_p2 =  24L),
  standard = list(n = 800L,  B_rep = 100L, B_perm =  499L, M_post = 1000L,
                  B_rep_p2_null = 200L, B_rep_p2_power = 100L,
                  B_cal_p1 = 400L, B_cal_p2 = 400L),
  strict   = list(n = 1500L, B_rep = 500L, B_perm = 1999L, M_post = 2000L,
                  B_rep_p2_null = 500L, B_rep_p2_power = 250L,
                  B_cal_p1 = 2000L, B_cal_p2 = 2000L)
)

CFG <- c(MODE_CFG, list(

  ## ---- Decision-theoretic constants -------------------------------------
  alpha       = 0.05,   # nominal level of the audit
  q_tail      = 0.95,   # Part II rejects iff T_dec > tau, i.e. iff
                        #   Pr(T > tau | D) >= q_tail (T_dec: 01_bfair_core.R)
  gamma_conc  = 0.80,   # Q2b: contribution-mass share defining the edge set
                        #   E* whose relative size is the concentration lambda

  ## ---- Fairness-functional hyperparameters ------------------------------
  eta         = 0.00,

  ## ---- Peer-graph hyperparameters ---------------------------------------
  k_peers     = 20L,    # k in the directed k-NN graph, pre-symmetrisation
  h_quantile  = 0.50,   # RBF bandwidth h set to this quantile of the
                        #   realised Mahalanobis edge distances (scale-free,
                        #   so it adapts to n and to feature dimension)
  sigma_ridge = 1e-6,   # ridge added to the feature covariance before
                        #   inversion; guards Mahalanobis whitening against
                        #   near-collinear residualised features

  ## ---- Reference-distribution hyperparameters ---------------------------
  null_spatial_rank = 2L,
  # Bandwidth of each basis bump as a multiple of the knot spacing.
  null_spatial_bandwidth_mult = 1.0,

  ## ---- Spatial model hyperparameters ------------------------------------
  spde_prior_range = c(0.10, 0.05),
  spde_prior_sigma = c(1.50, 0.05),
  mesh_max_edge    = c(0.06, 0.20),  # inner / outer mesh resolution
  mesh_cutoff      = 0.02,
  mesh_offset      = c(0.10, 0.30),

  ## ---- Zone-parity (ZP) comparator --------------------------------------
  zp_grids    = c(2L, 4L, 8L, 16L),

  ## ---- Bookkeeping -------------------------------------------------------
  seed_base   = 20260821L,
  n_cores     = max(1L, min(parallel::detectCores() - 1L, 8L)),
  out_root    = "output",
  mode        = SIM_MODE
))

CFG$dir_part1  <- file.path(CFG$out_root, "part1_oracle")
CFG$dir_part2  <- file.path(CFG$out_root, "part2_bayes")
CFG$dir_report <- file.path(CFG$out_root, "report")
for (d in c(CFG$dir_part1, CFG$dir_part2, CFG$dir_report)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# --- Deterministic seed algebra ---
#' Bitwise XOR of two unsigned 32-bit values held as doubles.
.xor32 <- function(a, b) {
  ah <- floor(a / 65536); al <- a %% 65536
  bh <- floor(b / 65536); bl <- b %% 65536
  bitwXor(ah, bh) * 65536 + bitwXor(al, bl)
}

#' 32-bit avalanche (the finaliser of Murmur3; Appleby, 2011).
.avalanche32 <- function(x) {
  M <- 4294967296                                # 2^32

  # Exact (u * C) mod 2^32 for u, C < 2^32, via 16-bit splitting of u.
  mulmod32 <- function(u, C) {
    hi <- floor(u / 65536)                       # u = hi * 2^16 + lo
    lo <- u %% 65536
    # hi * C * 2^16 mod 2^32 == ((hi * C) mod 2^16) * 2^16
    (((hi * C) %% 65536) * 65536 + (lo * C) %% M) %% M
  }

  u <- as.numeric(x) %% M                        # to unsigned 32-bit
  u <- .xor32(u, floor(u / 65536))               # u ^= u >> 16
  u <- mulmod32(u, 2246822507)                   # u *= 0x85ebca6b
  u <- .xor32(u, floor(u / 8192))                # u ^= u >> 13
  u <- mulmod32(u, 3266489909)                   # u *= 0xc2b2ae35
  u <- .xor32(u, floor(u / 65536))               # u ^= u >> 16

  s <- u - M * (u >= 2147483648)                 # to [-2^31, 2^31 - 1]
  s[s <= -2147483648] <- 0                       # the single unrepresentable word
  as.integer(s)
}

seed_for <- function(scenario_id, rep_id, stream_id = 1L) {
  scheme <- if (is.null(CFG$seed_scheme)) "hashed" else CFG$seed_scheme

  if (identical(scheme, "additive")) {
    # Additive scheme, kept only to reproduce runs made before code version 2026-08-24e.
    return(as.integer(CFG$seed_base +
                        1000000L * as.integer(scenario_id) +
                           1000L * as.integer(rep_id) +
                                   as.integer(stream_id)) %% 2147483647L)
  }

  s <- as.numeric(scenario_id); r <- as.numeric(rep_id); st <- as.numeric(stream_id)
  if (any(s < 0 | s >= 256) || any(r < 0 | r >= 16384) || any(st < 0 | st >= 1024))
    stop(sprintf(paste0(
      "seed_for(): index out of the packed range (scenario %s, rep %s, stream %s). ",
      "Widen the fields in seed_for() -- do NOT let the packed index exceed ",
      "2^32, or the avalanche will fold distinct triples onto the same seed."),
      paste(range(s), collapse = "-"), paste(range(r), collapse = "-"),
      paste(range(st), collapse = "-")), call. = FALSE)

  idx <- s * 16777216 + r * 1024 + st            # s * 2^24 + r * 2^10 + st
  .avalanche32(idx + as.numeric(CFG$seed_base))
}

#' Self-test for the seed map: uniqueness over the grid actually used, and no
#' surviving lattice structure between cells that share a design.
assert_seed_quality <- function(scen = c(1:40, 100:130), n_rep = 200L,
                                streams = c(1L, 2L, 100L, 201L, 202L, 300L)) {
  grid <- expand.grid(s = scen, r = seq_len(n_rep), st = streams)
  sd_  <- mapply(seed_for, grid$s, grid$r, grid$st)
  if (anyDuplicated(sd_))
    stop(sprintf(paste0(
      "seed_for() collides: %d duplicate seeds over %d triples. Two replicates ",
      "sharing a seed are the same data set counted twice, which biases every ",
      "Monte Carlo standard error downward."),
      sum(duplicated(sd_)), length(sd_)), call. = FALSE)

  if (!identical(CFG$seed_scheme, "additive")) {
    d <- mapply(seed_for, 1L, seq_len(n_rep), 1L) -
         mapply(seed_for, 2L, seq_len(n_rep), 1L)
    if (length(unique(d)) == 1L)
      stop(paste("seed_for() still maps two scenarios onto a fixed offset;",
                 "the avalanche is not being applied. Duplicate-design cells",
                 "would not be independent replications."), call. = FALSE)
  }
  invisible(TRUE)
}

# --- Small numerical utilities ---
inv_logit <- function(x) stats::plogis(pmax(pmin(x, 30), -30))
logit     <- function(p) stats::qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12))

# Monte Carlo standard error of a binomial proportion, and the Wilson score
# interval (preferred over Wald near 0 and 1; Brown, Cai & DasGupta, 2001,
# Statist. Sci. 16:101-133, doi:10.1214/ss/1009213286).
mcse_prop <- function(p_hat, B) sqrt(p_hat * (1 - p_hat) / B)

wilson_ci <- function(x, B, level = 0.95) {
  if (B == 0L) return(c(lower = NA_real_, upper = NA_real_))
  z  <- stats::qnorm(1 - (1 - level) / 2)
  ph <- x / B
  den <- 1 + z^2 / B
  ctr <- (ph + z^2 / (2 * B)) / den
  hw  <- z * sqrt(ph * (1 - ph) / B + z^2 / (4 * B^2)) / den
  c(lower = max(0, ctr - hw), upper = min(1, ctr + hw))
}

# --- Two-source interval for a rate with a calibrated threshold ---
two_source_ci <- function(x, B_rep, B_cal, level = 0.95) {
  if (is.null(B_cal) || !is.finite(B_cal) || B_cal <= 0L)
    return(wilson_ci(x, B_rep, level))
  B_eff <- B_rep / (1 + B_rep / B_cal)
  p_hat <- x / B_rep
  # Wilson at the effective size, but centred on the observed proportion: the
  # count x/B_rep is the estimate, B_eff only supplies the precision.
  ci <- wilson_ci(p_hat * B_eff, B_eff, level)
  c(lower = ci[["lower"]], upper = ci[["upper"]])
}

#' Standard-error inflation factor sqrt(1 + B_rep / B_cal) for a rate that
#' depends on a calibrated threshold.
cal_inflation <- function(B_rep, B_cal) {
  if (is.null(B_cal) || !is.finite(B_cal) || B_cal <= 0L) return(1)
  sqrt(1 + B_rep / B_cal)
}

# Monte Carlo randomisation p-value WITH the plus-one correction.
perm_pval <- function(T_null, T_obs, tail = c("upper", "lower")) {
  tail <- match.arg(tail)
  T_null <- T_null[is.finite(T_null)]
  B <- length(T_null)
  if (B == 0L) return(NA_real_)
  hits <- if (tail == "upper") sum(T_null >= T_obs) else sum(T_null <= T_obs)
  (1 + hits) / (B + 1)
}

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# --- Replicate execution with legible failure ---
run_replicates <- function(B, fun, n_cores = CFG$n_cores, label = "") {
  wrapped <- function(r) {
    tryCatch(
      withCallingHandlers(
        fun(r),
        warning = function(w) {
          message(sprintf("  [%s rep%d] warning: %s", label, r,
                          conditionMessage(w)))
          invokeRestart("muffleWarning")
        }),
      error = function(e) structure(conditionMessage(e),
                                    class = "bfair_failed_rep"))
  }

  res <- if (n_cores <= 1L) {
    lapply(seq_len(B), wrapped)
  } else {
    parallel::mclapply(seq_len(B), wrapped,
                       mc.cores = n_cores, mc.set.seed = FALSE)
  }

  # Anything that is not a data.frame with at least one row is a failure.
  is_ok  <- vapply(res, function(x) is.data.frame(x) && nrow(x) >= 1L,
                   logical(1))
  errs   <- vapply(res[!is_ok], function(x) {
    if (inherits(x, "bfair_failed_rep")) as.character(x)
    else if (inherits(x, "try-error"))   as.character(x)
    else if (is.null(x))                 "replicate returned NULL"
    else sprintf("replicate returned a %s, not a one-row data.frame",
                 paste(class(x), collapse = "/"))
  }, character(1))

  rows <- if (any(is_ok)) do.call(rbind, res[is_ok]) else NULL
  list(rows = rows, n_ok = sum(is_ok), n_fail = sum(!is_ok), errors = errs)
}

#' Print the distinct failure messages from a cell, most frequent first.
report_failures <- function(res, label, max_show = 3L) {
  if (res$n_fail == 0L) return(invisible(NULL))
  tab <- sort(table(res$errors), decreasing = TRUE)
  msg("    !! %s: %d/%d replicates FAILED. Distinct causes:",
      label, res$n_fail, res$n_ok + res$n_fail)
  for (i in seq_len(min(max_show, length(tab))))
    msg("       [%dx] %s", tab[[i]], names(tab)[i])
  if (length(tab) > max_show)
    msg("       ... and %d further distinct message(s)", length(tab) - max_show)
  invisible(NULL)
}

#' Stop with an explanation when a stage produced no successful replicates.
stop_if_no_replications <- function(replications, layer) {
  if (is.data.frame(replications) && nrow(replications) > 0L)
    return(invisible(TRUE))
  stop(sprintf(paste0(
    "%s produced no usable replicates, so there is nothing to summarise.\n",
    "  The messages printed above give the cause. To get a full traceback,\n",
    "  re-run one replicate serially and unguarded:\n",
    "      CFG$n_cores <- 1L\n",
    "      sc <- build_part1_scenarios(CFG)[1, ]\n",
    "      run_one_part1(sc, 1L, \"restricted_boot\", CFG)\n",
    "  (for Part II: run_one_part2(build_part2_scenarios(CFG)[1, ], 1L,\n",
    "   \"calibrate\", NULL, CFG))"), layer), call. = FALSE)
}

# --- Core-library integrity check ---
assert_bfair_core <- function() {
  # Seed map first: every later check assumes independent replicate streams.
  assert_seed_quality()

  if (!exists("BFAIR_CORE_VERSION", inherits = TRUE)) {
    stop(paste0(
      "R/01_bfair_core.R carries no BFAIR_CORE_VERSION stamp, so it predates ",
      "the decision-scale correction (versions up to 2026-08-22b calibrated ",
      "tau on the UPPER posterior quantile while deciding on the LOWER one). ",
      "Copy the current R/01_bfair_core.R into place, then start a FRESH R ",
      "session: source() overwrites bindings but never removes them, so ",
      "re-sourcing into a session that already loaded the old file leaves the ",
      "old definitions of anything the new file no longer defines."),
      call. = FALSE)
  }
  if (!identical(BFAIR_CORE_VERSION, BFAIR_CODE_VERSION)) {
    stop(sprintf(paste0(
      "Version mismatch between matched files: R/01_bfair_core.R is '%s' but ",
      "R/00_setup.R is '%s'. These two must agree, because 00_setup.R fixes ",
      "the calibration protocol and 01_bfair_core.R supplies the statistic it ",
      "calibrates. Update whichever is older and restart R. Do NOT compare ",
      "results across versions: 2026-08-22c changed the decision scale, so ",
      "earlier rejection rates are not on the same footing."),
      BFAIR_CORE_VERSION, BFAIR_CODE_VERSION), call. = FALSE)
  }

  others <- c(BFAIR_DGP_VERSION    = "R/02_dgp.R",
              BFAIR_PART1_VERSION  = "R/03_part1_oracle.R",
              BFAIR_PART2_VERSION  = "R/04_part2_bayes.R",
              BFAIR_REPORT_VERSION = "R/05_report.R")
  for (v in names(others)) {
    if (!exists(v, inherits = TRUE)) next          # module not sourced: fine
    got <- get(v, inherits = TRUE)
    if (!identical(got, BFAIR_CODE_VERSION))
      stop(sprintf(paste0(
        "Version mismatch: %s is '%s' but R/00_setup.R is '%s'. Copy the ",
        "current %s into place and start a FRESH R session. Then DELETE the ",
        "stale output directory for the affected Part before re-running -- a ",
        "results.rds written by an older driver has an older schema, and the ",
        "reporting module will refuse to build tables from it."),
        others[[v]], got, BFAIR_CODE_VERSION, others[[v]]), call. = FALSE)
  }

  # A stamp that is absent when its file should have been sourced is reported by
  # the caller, not here, since which modules a given entry point needs is the
  # caller's business.

  need <- c(bfair_peer_graph         = "F_resid",
            bfair_peer_overlap       = "pg1",
            bfair_morans_i           = "z",
            bfair_decision_statistic = "T_draws",
            bfair_theta_design       = "p_true",
            make_spatial_basis       = "coords")
  renamed <- c(bfair_peer_graph   = "build_peer_graph",
               bfair_peer_overlap = "peer_graph_overlap",
               bfair_morans_i     = "quick_morans_i")
  for (fn in names(need)) {
    if (!exists(fn, mode = "function")) {
      why <- if (fn %in% names(renamed)) sprintf(paste0(
        "an old copy that still defines %s() under its pre-rename name %s()"),
        fn, renamed[[fn]]) else paste0(
        if (fn %in% c("bfair_theta_design", "make_spatial_basis"))
          paste0(
            "a copy that predates version 2026-08-24e, which added the exact ",
            "finite-design estimand and the spatial null model")
        else paste0(
          "a copy that predates the decision-scale correction, in which the ",
          "lower-quantile decision statistic did not yet exist as a separate ",
          "function"))
      stop(sprintf(paste0(
        "%s() not found: R/01_bfair_core.R is missing, was never sourced, or ",
        "is %s. Replace the file and restart R -- source() does not remove ",
        "definitions that are already bound, so re-sourcing alone cannot ",
        "clear a stale session."), fn, why), call. = FALSE)
    }
    fm <- names(formals(get(fn)))
    if (!identical(fm[1], need[[fn]]))
      stop(sprintf(paste0(
        "%s() has first formal '%s' but should have '%s'. Another definition ",
        "is masking R/01_bfair_core.R -- almost always because ",
        "R/fsif_core_v3_2.R was sourced into the same session. Source exactly ",
        "one core library per session and restart R."), fn, fm[1], need[[fn]]),
        call. = FALSE)
  }
  # The decision rule and its calibration scale must agree.
  had_seed <- exists(".Random.seed", envir = globalenv())
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv()))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(1L)
  Td  <- stats::rnorm(4000L, 0.05, 0.004)
  q   <- CFG$q_tail
  dec <- bfair_decision_statistic(Td, q)
  # Probed either side of the threshold, since agreement at a single point can
  # occur by accident.
  for (tt in c(dec - 1e-3, dec + 1e-3)) {
    if (!identical(as.numeric(mean(Td > tt) > q), as.numeric(dec > tt)))
      stop(paste("bfair_decision_statistic() is not the statistic the decision",
                 "rule uses: 1{Pr(T > tau) > q} disagrees with 1{T_dec > tau}.",
                 "The two must be the same event by the quantile identity."),
           call. = FALSE)
  }

  if (exists("bfair_theta_design", mode = "function") &&
      exists("bfair_peer_graph", mode = "function") &&
      exists("bfair_T_dir", mode = "function")) {
    set.seed(20260824L)
    n_c  <- 120L
    Fc   <- matrix(stats::rnorm(n_c * 2L), n_c, 2L)
    pic  <- stats::runif(n_c, 0.15, 0.85)
    pc   <- stats::runif(n_c, 0.20, 0.80)
    pgc  <- bfair_peer_graph(Fc, k = 8L, h_quantile = 0.5)
    th   <- bfair_theta_design(pc, pic, pgc, eta = 0)
    M_c  <- 3000L
    vals <- vapply(seq_len(M_c), function(m) {
      bfair_T_dir(as.numeric(stats::runif(n_c) < pc), pic, pgc, 0)
    }, numeric(1L))
    mc   <- mean(vals)
    se_c <- stats::sd(vals) / sqrt(M_c)
    if (abs(mc - th) > 4 * se_c)
      stop(sprintf(paste(
        "bfair_theta_design() does not return E[T_dir | design]: closed form",
        "%.6g against a Monte Carlo mean of %.6g (MCSE %.2g), a discrepancy of",
        "%.1f standard errors. Every bias, empirical-SE and coverage figure",
        "depends on this identity, so the run is halted rather than allowed to",
        "produce plausible but incorrect performance measures."),
        th, mc, se_c, abs(mc - th) / se_c), call. = FALSE)
  }
  invisible(TRUE)
}

