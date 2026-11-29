#!/usr/bin/env Rscript
# R/04_part2_bayes.R
# Part II (feasible layer): pi(s) and the residualised features are estimated
# by SPDE-INLA; the functional is computed over posterior draws (plugin and
# full variants), thresholds are calibrated on B1 and applied to every cell.

BFAIR_PART2_VERSION <- "2026-08-24e"

if (!exists("CFG"))                  source("R/00_setup.R")
if (!exists("bfair_T_dir"))          source("R/01_bfair_core.R")
if (!exists("simulate_bfair_data"))  source("R/02_dgp.R")

PART2_VARIANTS <- c("oracle", "naive", "plugin", "full")

PART2_PROTOCOL <- list(
  layer           = "Part II -- estimated Bayesian audit",
  pi_source       = "binomial SPDE/INLA posterior of pi(s), M draws",
  feature_source  = "per-feature Gaussian SPDE/INLA residualisation, M draws",
  independence    = paste("the feature posterior and the protected-context",
                          "posterior are treated as INDEPENDENT; draw m pairs",
                          "the m-th feature draw with the m-th pi draw. This",
                          "is a stated modelling assumption, not a theorem."),
  statistic       = "posterior distribution of T_dir",
  decision        = paste("reject iff Pr(T_dir > tau | D) > q_tail, equivalently",
                          "iff T_dec := Q_{1-q_tail}(T_dir | D) > tau"),
  tau_calibration = paste("per VARIANT, once, as the (1-alpha) quantile of the",
                          "replicate-level T_dec = LOWER (1-q_tail) quantile of",
                          "the posterior of T_dir under the primary fair null;",
                          "calibration and evaluation use disjoint replicate",
                          "seed streams; held fixed thereafter"),
  secondary_rule  = paste("point test on the posterior MEAN against its own",
                          "separately calibrated tau_pmean, so that all four",
                          "variants are compared as point tests and the cost of",
                          "nuisance ESTIMATION is separated from the cost of",
                          "uncertainty PROPAGATION"),
  M_posterior     = CFG$M_post,
  q_tail          = CFG$q_tail,
  alpha           = CFG$alpha,
  variants        = PART2_VARIANTS
)

# --- Scenario grid ---
build_part2_scenarios <- function(cfg = CFG) {
  base <- function(label, role = "null", ...) {
    d <- list(scenario = label, role = role,
              n = min(cfg$n, 800L), delta = 0,
              rho_pi = 0.25, rho_f = 0.25, rho_out = 0.30, a_out = 0,
              merit_effect = 1, kappa_align = 1, minority_share = 0.35,
              feature_jitter = 0,
              # Misspecification of the merit-outcome relationship (0 = none).
              merit_curv = 0,
              # PC-prior medians for the SPDE.
              prior_range_med = NA_real_, prior_sigma_med = NA_real_)
    ov <- list(...)                       # named overrides of the defaults
    if (length(ov)) d[names(ov)] <- ov    # guard: d[NULL] <- list() errors
    as.data.frame(d, stringsAsFactors = FALSE)
  }
  sc <- list(
    # Q(i)   calibration under an estimated, spatially structured fair null
    base("B1_fair_spatial", role = "null"),
    # Q(iii) fair null with STRONG spatial confounding of merit features: this
    #        is where "naive" should fail and residualisation should hold
    base("B2_fair_confounded", role = "null", rho_f = 0.15),
    # Q(i)   fair null with unexplained residual spatial outcome dependence
    base("B3_fair_spatial_outcome", role = "null", a_out = 0.80),
    # Q(ii)  ordered alternative for the power comparison against the oracle
    base("B4_power_delta1.0", role = "power", delta = 1.0),
    base("B5_power_delta2.0", role = "power", delta = 2.0),
    # Q(ii)  power under the residual-spatial-outcome stressor
    base("B6_power_spatial_outcome", role = "power", delta = 1.5, a_out = 0.80),

    # Q(ii) IDENTIFIABILITY DIAGNOSTICS.
    base("B7_power_delta2.0_n1600", role = "diagnostic", delta = 2.0, n = 1600L),
    base("B8_power_delta2.0_rhopi0.50", role = "diagnostic", delta = 2.0,
         rho_pi = 0.50),

    # Q(i) MISSPECIFIED FAIR NULL.
    base("B9_fair_misspec_merit", role = "null", merit_curv = 0.35),
    base("B10_fair_misspec_merit_spatial", role = "null",
         merit_curv = 0.35, a_out = 0.80),

    # Q(iv) PRIOR SENSITIVITY OF THE SPDE PC PRIORS.
    base("B11_prior_range0.03", role = "null", prior_range_med = 0.03),
    base("B12_prior_range0.30", role = "null", prior_range_med = 0.30),
    base("B13_prior_sigma0.75", role = "null", prior_sigma_med = 0.75),
    # Power under the extreme prior settings: a prior that improves the level by
    # shrinking the fitted field towards nothing would also destroy sensitivity,
    # and a level-only sweep would report that as a success.
    base("B14_prior_range0.03_power", role = "power", delta = 2.0,
         prior_range_med = 0.03),
    base("B15_prior_range0.30_power", role = "power", delta = 2.0,
         prior_range_med = 0.30)
  )
  out <- do.call(rbind, sc)
  # Offset the scenario ids clear of Part I's so that no seed stream collides.
  out$id <- 100L + seq_len(nrow(out))
  stopifnot(max(out$id) < 256L)
  out
}

# --- One replicate: fit the posteriors once, answer all four questions ---
run_one_part2 <- function(sc, rep_id, stage = c("calibrate", "evaluate"),
                          tau_map = NULL, tau_pmean_map = NULL, cfg = CFG) {
  stage <- match.arg(stage)
  # Disjoint seed streams for calibration and evaluation.
  stream <- if (stage == "calibrate") 1L else 2L
  t_rep0 <- Sys.time()

  dat <- simulate_bfair_data(
    n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_f = sc$rho_f,
    rho_out = sc$rho_out, a_out = sc$a_out,
    merit_effect = sc$merit_effect, kappa_align = sc$kappa_align,
    minority_share = sc$minority_share, feature_jitter = sc$feature_jitter,
    merit_curv = if (is.null(sc$merit_curv) || !is.finite(sc$merit_curv)) 0
                 else sc$merit_curv,
    seed = seed_for(sc$id, rep_id, stream)
  )

  if (!is.null(sc$prior_range_med) && is.finite(sc$prior_range_med))
    cfg$spde_prior_range <- c(sc$prior_range_med, cfg$spde_prior_range[2])
  if (!is.null(sc$prior_sigma_med) && is.finite(sc$prior_sigma_med))
    cfg$spde_prior_sigma <- c(sc$prior_sigma_med, cfg$spde_prior_sigma[2])
  set.seed(seed_for(sc$id, rep_id, 200L + stream))   # posterior-sampling stream

  M <- cfg$M_post

  ## ---- (a) one mesh, reused by every SPDE model -----------------------
  mesh <- if (HAS_INLA) make_spde_mesh(dat$coords, cfg) else NULL

  ## ---- (b) protected-context posterior: pi(s) from the LABELS A -------
  pi_obj <- if (HAS_INLA) {
    fit_pi_spde(dat$A, dat$coords, n_draws = M, mesh = mesh, cfg = cfg)
  } else {
    gam_fit <- mgcv::gam(A ~ s(x1, x2, bs = "tp"),
                         data = data.frame(A = dat$A,
                                           x1 = dat$coords[, 1],
                                           x2 = dat$coords[, 2]),
                         family = stats::binomial(), method = "REML")
    pi_pt <- as.vector(stats::predict(gam_fit, type = "response"))
    list(pi_draws = matrix(rep(pi_pt, M), ncol = M),
         pi_mean = pi_pt, range_post = NA_real_, sd_post = NA_real_)
  }
  pi_obj$pi_mean <- rowMeans(pi_obj$pi_draws)

  ## ---- (c) feature posterior: spatial residualisation -----------------
  feat <- spatial_residualise(dat$F_raw, dat$coords,
                              backend = if (HAS_INLA) "spde" else "gam",
                              n_draws = if (HAS_INLA) M else 0L,
                              mesh = mesh, cfg = cfg)

  ## ---- (d) the four audit variants ------------------------------------
  rows <- list()

  ## -- "oracle": Part I benchmark on THIS data set ----------------------
  t0 <- Sys.time()
  pg_or <- bfair_peer_graph(dat$F_resid_oracle, k = cfg$k_peers,
                            h_quantile = cfg$h_quantile)
  T_or  <- bfair_T_dir(dat$O, dat$pi_true, pg_or, cfg$eta)
  rows$oracle <- list(T_draws = rep(T_or, M), extra = c(n_edges = pg_or$n_edges),
                      secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))

  ## -- "naive": raw features, realised label A --------------------------
  t0 <- Sys.time()
  pg_nv <- bfair_peer_graph(dat$F_raw, k = cfg$k_peers,
                            h_quantile = cfg$h_quantile)
  T_nv  <- bfair_T_dir(dat$O, as.numeric(dat$A), pg_nv, cfg$eta)
  rows$naive <- list(T_draws = rep(T_nv, M), extra = c(n_edges = pg_nv$n_edges),
                     secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))

  t0 <- Sys.time()
  pf_pl <- posterior_fsif(dat$O, feat, pi_obj, eta = cfg$eta,
                          k = cfg$k_peers, h_quantile = cfg$h_quantile,
                          rebuild_graph = FALSE, O_bin = NULL,
                          gamma = cfg$gamma_conc)
  sec_pl <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rows$plugin <- list(T_draws = pf_pl$draws[, "T_dir"],
                      extra = c(n_edges = mean(pf_pl$draws[, "n_edges"])),
                      pf = pf_pl, secs = sec_pl)

  ## -- "full": complete double pushforward -----------------------------
  t0 <- Sys.time()
  pf_fu <- posterior_fsif(dat$O, feat, pi_obj, eta = cfg$eta,
                          k = cfg$k_peers, h_quantile = cfg$h_quantile,
                          rebuild_graph = TRUE, O_bin = dat$O,
                          gamma = cfg$gamma_conc)
  sec_fu <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rows$full <- list(T_draws = pf_fu$draws[, "T_dir"],
                    extra = c(n_edges = mean(pf_fu$draws[, "n_edges"])),
                    pf = pf_fu, secs = sec_fu)

  ## ---- (e) assemble one row per variant --------------------------------
  out <- do.call(rbind, lapply(PART2_VARIANTS, function(v) {
    Td  <- rows[[v]]$T_draws
    tau <- if (!is.null(tau_map) && v %in% names(tau_map)) tau_map[[v]] else NA_real_
    tau_pm <- if (!is.null(tau_pmean_map) && v %in% names(tau_pmean_map))
      tau_pmean_map[[v]] else NA_real_
    dec <- if (is.finite(tau)) bfair_decision(Td, tau, cfg$q_tail, tau_pm) else
      c(T_pmean = mean(Td, na.rm = TRUE),
        T_dec = bfair_decision_statistic(Td, cfg$q_tail),
        T_qtail = unname(stats::quantile(Td, cfg$q_tail, na.rm = TRUE,
                                         names = FALSE)),
        T_lo = unname(stats::quantile(Td, 0.025, na.rm = TRUE, names = FALSE)),
        T_hi = unname(stats::quantile(Td, 0.975, na.rm = TRUE, names = FALSE)),
        pi_tail = NA_real_, reject = NA_real_, reject_pmean = NA_real_)
    pf <- rows[[v]]$pf
    # Variants with a degenerate posterior have no credible interval and no
    # posterior severity descriptors. Those fields are NA, never 0: a zero would
    # be averaged into the reported column means and read as a real width.
    has_post <- !is.null(pf)
    data.frame(
      scenario = sc$scenario, scenario_id = sc$id, replication = rep_id,
      stage = stage, variant = v,
      n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_f = sc$rho_f,
      a_out = sc$a_out,
      role = if (!is.null(sc$role)) sc$role else NA_character_,
      tau_used = tau, tau_pmean_used = tau_pm,
      T_pmean = unname(dec["T_pmean"]),
      T_dec = unname(dec["T_dec"]),       # THE calibration / decision statistic
      T_qtail = unname(dec["T_qtail"]),   # reporting only; never a target
      T_lo = unname(dec["T_lo"]), T_hi = unname(dec["T_hi"]),
      T_post_sd = stats::sd(Td, na.rm = TRUE),
      ci_width = if (has_post)
        unname(dec["T_hi"]) - unname(dec["T_lo"]) else NA_real_,
      pi_tail = unname(dec["pi_tail"]), reject = unname(dec["reject"]),
      reject_pmean = unname(dec["reject_pmean"]),
      runtime_sec = rows[[v]]$secs,
      # Q2 severity descriptors, posterior means, from the SAME draws
      Delta_ind = if (!is.null(pf)) mean(pf$draws[, "Delta_ind"], na.rm = TRUE) else NA_real_,
      ratio_T_over_Delta = if (!is.null(pf)) mean(pf$draws[, "ratio"], na.rm = TRUE) else NA_real_,
      lambda_conc = if (!is.null(pf)) mean(pf$draws[, "lambda"], na.rm = TRUE) else NA_real_,
      beta_encoding = if (!is.null(pf)) mean(pf$draws[, "beta"], na.rm = TRUE) else NA_real_,
      graph_rebuilt = if (!is.null(pf)) as.numeric(pf$graph_rebuilt) else 0,
      fully_bayesian = if (!is.null(pf)) as.numeric(pf$fully_bayesian) else 0,
      mean_n_edges = unname(rows[[v]]$extra["n_edges"]),
      # Recovery of the spatial hyperparameters: a fit diagnostic. If the
      # estimated range is far from rho_pi, a calibration failure may be a
      # nuisance-model failure rather than a functional failure.
      pi_range_post = pi_obj$range_post, pi_sd_post = pi_obj$sd_post,
      pi_rmse = if (v %in% c("plugin", "full"))
        sqrt(mean((pi_obj$pi_mean - dat$pi_true)^2)) else NA_real_,
      resid_rmse = if (v %in% c("plugin", "full"))
        sqrt(mean((feat$F_resid - dat$F_resid_oracle)^2)) else NA_real_,
      pi_rmse_over_range = if (v %in% c("plugin", "full"))
        sqrt(mean((pi_obj$pi_mean - dat$pi_true)^2)) /
          diff(range(dat$pi_true)) else NA_real_,
      M_post = M, inla_available = as.numeric(HAS_INLA),
      prevalence = mean(dat$O),
      replicate_sec = as.numeric(difftime(Sys.time(), t_rep0, units = "secs")),
      dgp_seed = seed_for(sc$id, rep_id, stream), mode = cfg$mode,
      stringsAsFactors = FALSE
    )
  }))
  out
}

# --- Driver: stage 1 calibrate, stage 2 evaluate ---
run_part2 <- function(cfg = CFG, scenarios = NULL,
                      primary_null = "B1_fair_spatial",
                      B_rep_cal = NULL, B_rep_eval = NULL) {

  assert_bfair_core()
  if (is.null(scenarios)) scenarios <- build_part2_scenarios(cfg)
  if (is.null(B_rep_cal))
    B_rep_cal  <- if (!is.null(cfg$B_cal_p2)) cfg$B_cal_p2 else cfg$B_rep_p2_null
  if (is.null(B_rep_eval)) B_rep_eval <- cfg$B_rep_p2_null
  B_rep_for <- function(role) switch(as.character(role),
    null = cfg$B_rep_p2_null, power = cfg$B_rep_p2_power,
    diagnostic = cfg$B_rep_p2_power, B_rep_eval)

  if (!HAS_INLA)
    warning("INLA not installed. Part II will run in DEGRADED plug-in mode; ",
            "results must not be described as a Bayesian audit.")

  msg("=== PART II (Bayesian audit) | mode=%s M=%d cal=%d eval=%d ===",
      cfg$mode, cfg$M_post, B_rep_cal, B_rep_eval)

  ## ---- STAGE 1: calibrate tau per variant on the primary fair null ----
  sc_null <- scenarios[scenarios$scenario == primary_null, ]
  if (nrow(sc_null) != 1L) stop("Primary fair-null scenario not uniquely found.")
  msg("  [stage 1] calibrating tau on %s ...", primary_null)

  cal_res <- run_replicates(
    B_rep_cal,
    function(r) run_one_part2(sc_null, r, stage = "calibrate",
                              tau_map = NULL, tau_pmean_map = NULL, cfg = cfg),
    n_cores = cfg$n_cores, label = "calibrate")
  report_failures(cal_res, "calibrate")
  cal <- cal_res$rows
  stop_if_no_replications(cal, "Part II calibration stage")

  calib_one <- function(v, statistic) {
    x <- cal[[statistic]][cal$variant == v]; x <- x[is.finite(x)]
    if (!length(x)) return(NULL)
    list(th = unname(stats::quantile(x, 1 - cfg$alpha, names = FALSE)),
         se = stats::sd(replicate(1000, unname(
           stats::quantile(sample(x, length(x), replace = TRUE),
                           1 - cfg$alpha, names = FALSE)))),
         n = length(x))
  }
  tau_tab <- do.call(rbind, lapply(PART2_VARIANTS, function(v) {
    a <- calib_one(v, "T_dec")
    b <- calib_one(v, "T_pmean")
    if (is.null(a)) return(NULL)
    data.frame(layer = "part2_bayes", variant = v,
               calibration_statistic = sprintf(
                 paste("replicate-level (1-alpha) quantile of T_dec = lower",
                       "%.3f-quantile of the posterior of T_dir"),
                 1 - cfg$q_tail),
               calibrated_on_scenario = primary_null,
               n_replicates_used = a$n,
               quantile = 1 - cfg$alpha,
               tau = a$th, tau_boot_se = a$se,
               tau_pmean = if (is.null(b)) NA_real_ else b$th,
               tau_pmean_boot_se = if (is.null(b)) NA_real_ else b$se,
               q_tail = cfg$q_tail, alpha = cfg$alpha, M_post = cfg$M_post,
               note = paste("calibrated once on a disjoint seed stream and held",
                            "fixed; tau is on the DECISION statistic",
                            "Q_{1-q_tail}, NOT the upper quantile"),
               stringsAsFactors = FALSE)
  }))
  tau_map       <- as.list(stats::setNames(tau_tab$tau, tau_tab$variant))
  tau_pmean_map <- as.list(stats::setNames(tau_tab$tau_pmean, tau_tab$variant))
  print(tau_tab[, c("variant", "tau", "tau_boot_se", "tau_pmean",
                    "n_replicates_used")], row.names = FALSE)

  ## ---- STAGE 2: evaluate every scenario with tau HELD FIXED -----------
  msg("  [stage 2] evaluating %d scenarios ...", nrow(scenarios))
  eval_rows <- list()
  for (s in seq_len(nrow(scenarios))) {
    sc  <- scenarios[s, ]
    B_s <- B_rep_for(sc$role)
    t0  <- Sys.time()
    res <- run_replicates(
      B_s,
      function(r) run_one_part2(sc, r, stage = "evaluate",
                                tau_map = tau_map,
                                tau_pmean_map = tau_pmean_map, cfg = cfg),
      n_cores = cfg$n_cores, label = sc$scenario)
    eval_rows[[length(eval_rows) + 1L]] <- res$rows
    msg("    %-30s %4d/%4d ok  (%.1f min)", sc$scenario, res$n_ok, B_s,
        as.numeric(difftime(Sys.time(), t0, units = "mins")))
    report_failures(res, sc$scenario)
  }
  eval_rows    <- eval_rows[vapply(eval_rows, is.data.frame, logical(1))]
  replications <- if (length(eval_rows)) do.call(rbind, eval_rows) else NULL
  stop_if_no_replications(replications, "Part II evaluation stage")
  B_cal_used <- {
    nv <- vapply(PART2_VARIANTS, function(v)
      sum(cal$variant == v & is.finite(cal$T_dec)), integer(1))
    nv <- nv[nv > 0L]
    if (length(nv)) min(nv) else NULL
  }
  summ  <- summarise_part2(replications, B_cal = B_cal_used)
  gaps  <- oracle_gap_part2(replications, primary_null, cfg)
  paird <- paired_full_vs_plugin(replications)

  write.csv(tau_tab,      file.path(cfg$dir_part2, "tau_calibration.csv"),
            row.names = FALSE)
  write.csv(replications, file.path(cfg$dir_part2, "replications.csv"),
            row.names = FALSE)
  write.csv(summ,         file.path(cfg$dir_part2, "summary.csv"),
            row.names = FALSE)
  if (is.data.frame(gaps))
    write.csv(gaps,  file.path(cfg$dir_part2, "oracle_gap.csv"),
              row.names = FALSE)
  if (is.data.frame(paird))
    write.csv(paird, file.path(cfg$dir_part2, "paired_full_vs_plugin.csv"),
              row.names = FALSE)
  saveRDS(list(config = cfg, protocol = PART2_PROTOCOL, scenarios = scenarios,
               calibration = cal, tau = tau_tab,
               replications = replications, summary = summ,
               oracle_gap = gaps, paired = paird),
          file.path(cfg$dir_part2, "results.rds"))

  msg("=== PART II complete -> %s ===", cfg$dir_part2)
  invisible(list(replications = replications, summary = summ, tau = tau_tab,
                 calibration = cal, scenarios = scenarios,
                 oracle_gap = gaps, paired = paird))
}

# --- Decomposing the oracle gap ---
oracle_gap_part2 <- function(rep_df, primary_null = "B1_fair_spatial",
                             cfg = CFG) {
  ev <- rep_df[rep_df$stage == "evaluate", , drop = FALSE]
  if (!nrow(ev)) return(NULL)

  nullstats <- lapply(PART2_VARIANTS, function(v) {
    x <- ev$T_dec[ev$variant == v & ev$scenario == primary_null]
    x <- x[is.finite(x)]
    if (length(x) < 2L) return(NULL)
    c(mean = mean(x), sd = stats::sd(x))
  })
  names(nullstats) <- PART2_VARIANTS

  out <- list()
  for (sc in unique(ev$scenario)) {
    for (v in PART2_VARIANTS) {
      ns  <- nullstats[[v]]
      sel <- ev$variant == v & ev$scenario == sc
      x   <- ev$T_dec[sel]; x <- x[is.finite(x)]
      ok  <- !is.null(ns) && length(x) > 0L &&
             is.finite(ns[["sd"]]) && ns[["sd"]] > 0
      if (!ok) next
      z  <- (mean(x) - ns[["mean"]]) / ns[["sd"]]
      rj <- ev$reject[sel]
      out[[length(out) + 1L]] <- data.frame(
        scenario = sc, variant = v,
        null_mean_T_dec = ns[["mean"]], null_sd_T_dec = ns[["sd"]],
        mean_T_dec = mean(x),
        signal_in_null_sd = z,
        realised_reject_rate = mean(rj, na.rm = TRUE),
        B_rep = sum(is.finite(rj)),
        stringsAsFactors = FALSE)
    }
  }
  if (!length(out)) return(NULL)
  out <- do.call(rbind, out)

  # Fraction of the oracle's standardised signal each variant retains.
  out$signal_retained_vs_oracle <- NA_real_
  for (sc in unique(out$scenario)) {
    sel <- out$scenario == sc
    zo  <- out$signal_in_null_sd[sel & out$variant == "oracle"]
    if (length(zo) == 1L && is.finite(zo) && abs(zo) > 1e-8)
      out$signal_retained_vs_oracle[sel] <- out$signal_in_null_sd[sel] / zo
  }
  out
}

# --- Is the second pushforward worth its cost? ---
paired_full_vs_plugin <- function(rep_df) {
  ev <- rep_df[rep_df$stage == "evaluate", , drop = FALSE]
  if (!nrow(ev)) return(NULL)
  out <- list()
  for (sc in unique(ev$scenario)) {
    a <- ev[ev$scenario == sc & ev$variant == "plugin", , drop = FALSE]
    b <- ev[ev$scenario == sc & ev$variant == "full",   , drop = FALSE]
    if (!nrow(a) || !nrow(b)) next
    m <- merge(a, b, by = "replication", suffixes = c("_pl", "_fu"))
    if (!nrow(m)) next
    d <- m$T_dec_fu - m$T_dec_pl
    d <- d[is.finite(d)]
    if (length(d) < 3L) next
    se <- stats::sd(d) / sqrt(length(d))
    tt <- if (is.finite(se) && se > 0) mean(d) / se else NA_real_
    sd_pl <- mean(m$T_post_sd_pl, na.rm = TRUE)
    sd_fu <- mean(m$T_post_sd_fu, na.rm = TRUE)
    rt_pl <- mean(m$runtime_sec_pl, na.rm = TRUE)
    rt_fu <- mean(m$runtime_sec_fu, na.rm = TRUE)
    out[[length(out) + 1L]] <- data.frame(
      scenario = sc, n_pairs = length(d),
      mean_diff_T_dec = mean(d), sd_diff_T_dec = stats::sd(d),
      t_paired = tt, df = length(d) - 1L,
      p_paired = if (is.finite(tt))
        2 * stats::pt(-abs(tt), df = length(d) - 1L) else NA_real_,
      post_sd_plugin = sd_pl, post_sd_full = sd_fu,
      post_sd_inflation_pct = 100 * (sd_fu / sd_pl - 1),
      # Discordant DECISIONS: the quantity that matters to a regulator, as
      # distinct from a discernible shift in the statistic.
      n_discordant = sum(m$reject_pl != m$reject_fu, na.rm = TRUE),
      reject_plugin = mean(m$reject_pl, na.rm = TRUE),
      reject_full   = mean(m$reject_fu, na.rm = TRUE),
      runtime_sec_plugin = rt_pl, runtime_sec_full = rt_fu,
      runtime_ratio_full_over_plugin = rt_fu / rt_pl,
      stringsAsFactors = FALSE)
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

#' B_cal is the number of CALIBRATION replicates behind tau.
summarise_part2 <- function(rep_df, B_cal = NULL) {
  if (!is.data.frame(rep_df) || nrow(rep_df) == 0L)
    stop("summarise_part2() needs a non-empty data.frame of replications; got ",
         if (is.null(rep_df)) "NULL" else paste(class(rep_df), collapse = "/"),
         ". See stop_if_no_replications() in 00_setup.R.", call. = FALSE)
  key <- interaction(rep_df$scenario, rep_df$variant, drop = TRUE)
  mean_or_na <- function(z) {
    z <- z[is.finite(z)]
    if (!length(z)) NA_real_ else mean(z)
  }
  do.call(rbind, lapply(split(rep_df, key), function(x) {
    B   <- sum(is.finite(x$reject))
    pr  <- mean(x$reject, na.rm = TRUE)
    ci  <- two_source_ci(sum(x$reject, na.rm = TRUE), B, B_cal)
    # Secondary common-statistic rule, reported alongside the primary rule so
    # that the cost of nuisance ESTIMATION and the cost of uncertainty
    # PROPAGATION are visible separately rather than confounded in one number.
    Bp  <- sum(is.finite(x$reject_pmean))
    prp <- if (Bp) mean(x$reject_pmean, na.rm = TRUE) else NA_real_
    # The posterior-mean rule has its OWN calibrated threshold, estimated from
    # the same calibration replicates, so it carries the same inflation.
    cip <- if (Bp) two_source_ci(sum(x$reject_pmean, na.rm = TRUE), Bp, B_cal) else
      c(lower = NA_real_, upper = NA_real_)
    data.frame(
      scenario = x$scenario[1], variant = x$variant[1],
      role = x$role[1],
      n = x$n[1], delta = x$delta[1], rho_pi = x$rho_pi[1],
      rho_f = x$rho_f[1], a_out = x$a_out[1],
      B_rep = B, tau_used = x$tau_used[1],
      # B_cal and the calibration inflation factor of the standard error.
      B_cal = if (is.null(B_cal)) NA_integer_ else as.integer(B_cal),
      se_inflation = if (is.null(B_cal)) 1 else cal_inflation(B, B_cal),
      reject_rate = pr, mcse = mcse_prop(pr, B) *
        (if (is.null(B_cal)) 1 else cal_inflation(B, B_cal)),
      ci_lo = ci[["lower"]], ci_hi = ci[["upper"]],
      # Secondary rule: point test on the posterior mean, own threshold.
      tau_pmean_used = x$tau_pmean_used[1],
      reject_rate_pmean = prp, mcse_pmean = mcse_prop(prp, max(Bp, 1L)),
      ci_lo_pmean = cip[["lower"]], ci_hi_pmean = cip[["upper"]],
      mean_pi_tail = mean(x$pi_tail, na.rm = TRUE),
      mean_T_pmean = mean(x$T_pmean, na.rm = TRUE),
      # T_dec is compared with tau_used; T_qtail is descriptive.
      mean_T_dec = mean(x$T_dec, na.rm = TRUE),
      mean_T_qtail = mean(x$T_qtail, na.rm = TRUE),
      mean_T_post_sd = mean(x$T_post_sd, na.rm = TRUE),
      mean_ci_width = mean_or_na(x$ci_width),
      mean_runtime_sec = mean_or_na(x$runtime_sec),
      mean_replicate_sec = mean_or_na(x$replicate_sec),
      mean_Delta_ind = mean_or_na(x$Delta_ind),
      mean_ratio = mean_or_na(x$ratio_T_over_Delta),
      mean_lambda = mean_or_na(x$lambda_conc),
      mean_beta = mean_or_na(x$beta_encoding),
      # NA for oracle and naive, which do not consume the fitted nuisance
      # objects. See the column definitions in run_one_part2().
      mean_pi_rmse = mean_or_na(x$pi_rmse),
      mean_resid_rmse = mean_or_na(x$resid_rmse),
      mean_pi_rmse_over_range = mean_or_na(x$pi_rmse_over_range),
      mean_pi_range_post = mean(x$pi_range_post, na.rm = TRUE),
      mean_n_edges = mean(x$mean_n_edges, na.rm = TRUE),
      graph_rebuilt = x$graph_rebuilt[1],
      fully_bayesian = x$fully_bayesian[1],
      inla_available = x$inla_available[1],
      stringsAsFactors = FALSE
    )
  }))
}

if (sys.nframe() == 0L) run_part2()
