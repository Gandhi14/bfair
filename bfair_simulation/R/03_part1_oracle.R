#!/usr/bin/env Rscript
# R/03_part1_oracle.R
# Part I (oracle layer): pi(s), the residualised features and the fair
# probabilities are known. Builds the Part I scenarios, runs each reference
# distribution and records Monte Carlo p-values and decisions.

BFAIR_PART1_VERSION <- "2026-08-24e"

if (!exists("CFG"))                  source("R/00_setup.R")
if (!exists("bfair_T_dir"))          source("R/01_bfair_core.R")
if (!exists("simulate_bfair_data"))  source("R/02_dgp.R")

# --- Scenario grid (ADEMP "D") ---
build_part1_scenarios <- function(cfg = CFG) {
  n0 <- cfg$n
  base <- function(label, family, ...) {
    d <- list(scenario = label, family = family,
              n = n0, delta = 0, rho_pi = 0.25, rho_f = 0.25,
              rho_out = 0.20, a_out = 0, merit_effect = 1,
              kappa_align = 1, minority_share = 0.35,
              feature_jitter = 0, h_quantile = cfg$h_quantile,
              # Rank of the spatial basis in the restricted_spatial null model.
              # A DESIGN variable, not a tuning constant: it sets which spatial
              # scales the null absorbs, and R7 sweeps it deliberately.
              spatial_rank = cfg$null_spatial_rank)
    ov <- list(...)                       # named overrides of the defaults
    if (length(ov)) d[names(ov)] <- ov    # guard: d[NULL] <- list() errors
    as.data.frame(d, stringsAsFactors = FALSE)
  }

  sc <- list()

  ## ---- PRINCIPAL --------------------------------------------------------
  sc[[length(sc) + 1L]] <- base("P1_fair_spatial", "principal")
  for (dl in c(0.5, 1.0, 1.5, 2.0))
    sc[[length(sc) + 1L]] <- base(sprintf("P2_power_delta%.1f", dl),
                                  "principal", delta = dl)
  sc[[length(sc) + 1L]] <- base("P3_fair_spatial_outcome", "principal",
                                a_out = 0.80, rho_out = 0.30)
  sc[[length(sc) + 1L]] <- base("P4_unfair_spatial_outcome", "principal",
                                delta = 1.25, a_out = 0.80, rho_out = 0.30)

  ## ---- ROBUSTNESS -------------------------------------------------------
  sc[[length(sc) + 1L]] <- base("R0_degenerate_nonspatial_pi", "robustness",
                                rho_pi = 0, merit_effect = 0)
  for (nn in unique(c(max(200L, n0 %/% 2L), n0, 2L * n0)))
    sc[[length(sc) + 1L]] <- base(sprintf("R1_n%d", nn), "robustness", n = nn)
  for (rp in c(0.10, 0.25, 0.50))
    sc[[length(sc) + 1L]] <- base(sprintf("R2_rhopi%.2f", rp), "robustness",
                                  rho_pi = rp)
  for (hq in c(0.25, 0.50, 0.75))
    sc[[length(sc) + 1L]] <- base(sprintf("R3_h%.2f", hq), "robustness",
                                  h_quantile = hq, delta = 1.25)
  for (jt in c(0.10, 0.25))
    sc[[length(sc) + 1L]] <- base(sprintf("R4_jitter%.2f", jt), "robustness",
                                  feature_jitter = jt, delta = 1.25)
  for (ka in c(0.00, 0.50, 1.00))
    sc[[length(sc) + 1L]] <- base(sprintf("R5_align%.2f", ka), "robustness",
                                  kappa_align = ka, delta = 1.25)
  for (ms in c(0.20, 0.35, 0.50))
    sc[[length(sc) + 1L]] <- base(sprintf("R6_share%.2f", ms), "robustness",
                                  minority_share = ms, delta = 1.25)

  for (rk in c(2L, 3L, 4L, 6L)) {
    sc[[length(sc) + 1L]] <- base(sprintf("R7_nullrank%d_level", rk),
                                  "robustness", a_out = 0.80, rho_out = 0.30,
                                  spatial_rank = rk)
    sc[[length(sc) + 1L]] <- base(sprintf("R7_nullrank%d_power", rk),
                                  "robustness", delta = 1.25, a_out = 0.80,
                                  rho_out = 0.30, spatial_rank = rk)
  }

  out <- do.call(rbind, sc)
  out$id <- seq_len(nrow(out))

  dgp_cols <- c("n", "delta", "rho_pi", "rho_f", "rho_out", "a_out",
                "merit_effect", "kappa_align", "minority_share",
                "feature_jitter", "h_quantile", "spatial_rank")
  design_key <- apply(out[, dgp_cols, drop = FALSE], 1L,
                      function(r) paste(format(r, digits = 12), collapse = "|"))
  first_id   <- out$id[match(design_key, design_key)]
  out$design_key  <- design_key
  # NA for the first (canonical) cell of each design; the canonical id otherwise.
  out$duplicate_of <- ifelse(first_id == out$id, NA_integer_, first_id)
  out
}

# The six reference distributions.
PART1_REFS <- c("restricted_spatial", # 1: PRIMARY (deployable, spatial null)
                "restricted_boot",    # 2: merit-only null; the cautionary case
                "oracle_boot",        # 3: scientific benchmark
                "spatial_strata",     # 4: prespecified 4x4 coordinate strata
                "merit_strata",       # 5: fitted-propensity strata
                "global_perm")        # 6: deliberately naive baseline

# Protocol record for Part I, written to the run manifest.
PART1_PROTOCOL <- list(
  layer                 = "Part I -- oracle functional",
  pi_source             = "oracle pi_true (no estimation)",
  feature_source        = "oracle F_resid_oracle (no residualisation error)",
  statistic             = "T_dir (directional B-Fair functional)",
  eta_tolerance         = CFG$eta,
  peer_graph            = "Mahalanobis k-NN on oracle residualised features, undirected union, unique i<j",
  k_peers               = CFG$k_peers,
  bandwidth             = "RBF, h = quantile(edge Mahalanobis distances, h_quantile)",
  regenerated_per_resample = "outcome vector O only",
  fixed_per_resample    = c("coordinates", "A", "pi_true",
                            "F_resid_oracle", "peer_graph", "peer_weights",
                            "bandwidth_h"),
  B_resamples           = CFG$B_perm,
  p_value               = "plus-one Monte Carlo: (1 + #{T_b >= T_obs}) / (B + 1)",
  tail                  = "upper",
  alpha                 = CFG$alpha,
  reference_primary     = "restricted_boot",
  comparator            = "zone parity, best of grids {2,4,8,16}, Bonferroni over grids, SAME reference distribution",
  tau_calibration       = paste("tau calibrated ONCE on the primary fair null",
                                "P1_fair_spatial, as the (1-alpha) quantile of",
                                "the replicate-level T_dir values under the",
                                "primary reference distribution; held FIXED",
                                "for every other scenario. Reported for",
                                "descriptive comparability with Part II; the",
                                "Part I decision is the plus-one p-value.")
)

# --- One replicate ---
run_one_part1 <- function(sc, rep_id, ref_method, cfg = CFG) {

  ## ---- (i) generate one data set ---------------------------------------
  dat <- simulate_bfair_data(
    n = sc$n, delta = sc$delta,
    rho_pi = sc$rho_pi, rho_f = sc$rho_f,
    rho_out = sc$rho_out, a_out = sc$a_out,
    merit_effect = sc$merit_effect, kappa_align = sc$kappa_align,
    minority_share = sc$minority_share,
    feature_jitter = sc$feature_jitter,
    seed = seed_for(sc$id, rep_id, 1L)
  )

  ## ---- (ii) ORACLE nuisance objects ------------------------------------
  # This is the defining feature of Part I. pi is exact; residualised features
  # are exact. The peer graph is therefore the exact merit-comparability graph.
  pi_v <- dat$pi_true
  Ft   <- dat$F_resid_oracle
  pg   <- bfair_peer_graph(Ft, k = cfg$k_peers, h_quantile = sc$h_quantile)

  ## ---- (iii) observed statistic and severity descriptors ---------------
  Tobs <- bfair_T(dat$O, pi_v, pg, cfg$eta)
  q2a  <- bfair_Q2a(dat$O, pi_v, pg, cfg$eta)
  q2b  <- bfair_Q2b(dat$O, pi_v, pg, cfg$eta, cfg$gamma_conc)
  q2c  <- bfair_Q2c(dat$O_prob, dat$O, pi_v, pg, cfg$eta)

  ## ---- (iv) reference distribution ------------------------------------
  ref <- prepare_reference(ref_method, O = dat$O, F_resid = Ft,
                           coords = dat$coords,
                           p0_oracle = dat$p0_oracle,
                           spatial_rank = sc$spatial_rank)
  seed_ref   <- seed_for(sc$id, rep_id, 100L)

  T_null <- numeric(cfg$B_perm)
  for (b in seq_len(cfg$B_perm)) {
    O_star    <- draw_null_outcome(dat$O, ref, seed = seed_ref + b)
    T_null[b] <- bfair_T_dir(O_star, pi_v, pg, cfg$eta)
  }
  p_val  <- perm_pval(T_null, Tobs["T_dir"], tail = "upper")
  tau_95 <- unname(stats::quantile(T_null, 1 - cfg$alpha, names = FALSE))

  ## ---- (v) ZP comparator, SAME reference distribution -----------------
  zp <- zp_test(dat$O, pi_v, dat$coords, ref, B = cfg$B_perm,
                seed_base = seed_ref + 500000L,
                grids = cfg$zp_grids, alpha = cfg$alpha)

  ## ---- (vi) peer-graph stability (R4) ---------------------------------
  # Rebuild the graph on independently re-jittered features and report the
  # Jaccard overlap of the two edge sets. Computed only where it is meaningful.
  overlap <- NA_real_
  if (sc$feature_jitter > 0) {
    set.seed(seed_for(sc$id, rep_id, 300L))
    Ft2 <- Ft + matrix(stats::rnorm(length(Ft), sd = sc$feature_jitter),
                       nrow(Ft), ncol(Ft))
    pg2 <- bfair_peer_graph(Ft2, k = cfg$k_peers, h_quantile = sc$h_quantile)
    overlap <- bfair_peer_overlap(pg, pg2)
  }

  ## ---- (vii) scenario-difficulty diagnostic ---------------------------
  res_merit <- dat$O - inv_logit(dat$eta_merit)
  moran <- bfair_morans_i(res_merit, dat$coords, k = 8L)

  ## ---- (viii) the exact finite-design estimand -------------------------
  theta_n      <- bfair_theta_design(dat$O_prob,    pi_v, pg, cfg$eta)
  theta_null_n <- bfair_theta_design(dat$p0_oracle, pi_v, pg, cfg$eta)

  ref_converged <- if (is.null(ref$converged)) NA else as.numeric(ref$converged)
  ref_n_clipped <- if (is.null(ref$n_clipped)) NA_real_ else as.numeric(ref$n_clipped)
  ref_n_basis   <- if (is.null(ref$n_basis))   NA_real_ else as.numeric(ref$n_basis)

  data.frame(
    scenario = sc$scenario, family = sc$family, scenario_id = sc$id,
    # Carried through so that 05_report.R can pool declared duplicate design
    # points; NA for a canonical cell. See build_part1_scenarios().
    duplicate_of = if (!is.null(sc$duplicate_of))
      as.integer(sc$duplicate_of) else NA_integer_,
    design_key = if (!is.null(sc$design_key))
      as.character(sc$design_key) else NA_character_,
    replication = rep_id, reference = ref_method,
    n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_out = sc$rho_out,
    a_out = sc$a_out, kappa_align = sc$kappa_align,
    minority_share = sc$minority_share, feature_jitter = sc$feature_jitter,
    h_quantile = sc$h_quantile,
    spatial_rank = sc$spatial_rank,
    T_dir = unname(Tobs["T_dir"]), T_sym = unname(Tobs["T_sym"]),
    # Exact conditional expectation of T_dir given the realised design, and the
    # same under the fair null. bias = T_dir - theta_true.
    theta_true = theta_n, theta_true_null = theta_null_n,
    theta_signal = theta_n - theta_null_n,
    ref_converged = ref_converged, ref_n_clipped = ref_n_clipped,
    ref_n_basis = ref_n_basis,
    tau_95_ref = tau_95, p_value = p_val,
    reject = as.numeric(p_val <= cfg$alpha),
    Delta_ind = unname(q2a["Delta_ind"]),
    ratio_T_over_Delta = unname(q2a["ratio_T_over_Delta"]),
    lambda_conc = unname(q2b["lambda"]),
    beta_encoding = unname(q2c["beta"]),
    zp_p_bonf = unname(zp["zp_p_bonf"]),
    zp_reject = unname(zp["zp_reject"]),
    zp_best_grid = unname(zp["zp_best_grid"]),
    peer_overlap = overlap,
    morans_i_resid = moran,
    n_edges = pg$n_edges, bandwidth_h = pg$h,
    ridge_triggered = as.numeric(pg$ridge_triggered),
    prevalence = mean(dat$O), mean_pi = mean(pi_v),
    dgp_seed = seed_for(sc$id, rep_id, 1L), ref_seed = seed_ref,
    B_perm = cfg$B_perm, mode = cfg$mode,
    stringsAsFactors = FALSE
  )
}

# --- Driver ---
run_part1 <- function(cfg = CFG, scenarios = NULL, refs = PART1_REFS) {
  assert_bfair_core()
  if (is.null(scenarios)) scenarios <- build_part1_scenarios(cfg)

  msg("=== PART I (oracle functional) | mode=%s n=%d reps=%d B=%d ===",
      cfg$mode, cfg$n, cfg$B_rep, cfg$B_perm)
  msg("    %d scenarios x %d references x %d replicates = %d fits",
      nrow(scenarios), length(refs), cfg$B_rep,
      nrow(scenarios) * length(refs) * cfg$B_rep)

  all_rows <- list()
  for (s in seq_len(nrow(scenarios))) {
    sc <- scenarios[s, ]
    for (ref_method in refs) {
      t0    <- Sys.time()
      label <- sprintf("%s|%s", sc$scenario, ref_method)
      res   <- run_replicates(cfg$B_rep,
                              function(r) run_one_part1(sc, r, ref_method, cfg),
                              n_cores = cfg$n_cores, label = label)
      all_rows[[length(all_rows) + 1L]] <- res$rows
      msg("    %-28s %-16s %3d/%3d ok  (%.1fs)", sc$scenario, ref_method,
          res$n_ok, cfg$B_rep,
          as.numeric(difftime(Sys.time(), t0, units = "secs")))
      report_failures(res, label)
    }
  }
  all_rows     <- all_rows[vapply(all_rows, is.data.frame, logical(1))]
  replications <- if (length(all_rows)) do.call(rbind, all_rows) else NULL
  stop_if_no_replications(replications, "Part I")

  ## ---- summary with Monte Carlo uncertainty ---------------------------
  summ <- summarise_part1(replications)

  ## ---- tau calibrated ONCE on the primary fair null -------------------
  tau_tab <- calibrate_tau_part1(replications, cfg)

  write.csv(replications, file.path(cfg$dir_part1, "replications.csv"),
            row.names = FALSE)
  write.csv(summ,         file.path(cfg$dir_part1, "summary.csv"),
            row.names = FALSE)
  write.csv(tau_tab,      file.path(cfg$dir_part1, "tau_calibration.csv"),
            row.names = FALSE)
  pooled <- pool_duplicate_designs_part1(replications)
  if (is.data.frame(pooled))
    write.csv(pooled, file.path(cfg$dir_part1, "pooled_duplicate_designs.csv"),
              row.names = FALSE)
  saveRDS(list(config = cfg, protocol = PART1_PROTOCOL,
               scenarios = scenarios, references = refs,
               replications = replications, summary = summ, tau = tau_tab,
               pooled_duplicates = pooled),
          file.path(cfg$dir_part1, "results.rds"))

  msg("=== PART I complete -> %s ===", cfg$dir_part1)
  invisible(list(replications = replications, summary = summ, tau = tau_tab,
                 scenarios = scenarios, pooled_duplicates = pooled))
}

#' Scenario x reference summary. Every rate carries an MCSE and a Wilson
#' interval; no rate is ever reported bare.
summarise_part1 <- function(rep_df) {
  # Guard the split: split() dispatches to split.default() for anything that is
  # not a data.frame, and its error message ("first argument must be a vector")
  # names neither the real cause nor this function.
  if (!is.data.frame(rep_df) || nrow(rep_df) == 0L)
    stop("summarise_part1() needs a non-empty data.frame of replications; got ",
         if (is.null(rep_df)) "NULL" else paste(class(rep_df), collapse = "/"),
         ". See stop_if_no_replications() in 00_setup.R.", call. = FALSE)
  key <- interaction(rep_df$scenario, rep_df$reference, drop = TRUE)
  do.call(rbind, lapply(split(rep_df, key), function(x) {
    B  <- nrow(x)
    pr <- mean(x$reject); pz <- mean(x$zp_reject, na.rm = TRUE)
    ci  <- wilson_ci(sum(x$reject), B)
    ciz <- wilson_ci(sum(x$zp_reject, na.rm = TRUE), sum(!is.na(x$zp_reject)))
    data.frame(
      scenario = x$scenario[1], family = x$family[1],
      reference = x$reference[1],
      duplicate_of = x$duplicate_of[1], design_key = x$design_key[1],
      n = x$n[1], delta = x$delta[1], rho_pi = x$rho_pi[1],
      a_out = x$a_out[1], kappa_align = x$kappa_align[1],
      minority_share = x$minority_share[1], h_quantile = x$h_quantile[1],
      B_rep = B,
      reject_rate = pr, mcse = mcse_prop(pr, B),
      ci_lo = ci[["lower"]], ci_hi = ci[["upper"]],
      zp_reject_rate = pz, zp_ci_lo = ciz[["lower"]], zp_ci_hi = ciz[["upper"]],
      mean_T_dir = mean(x$T_dir, na.rm = TRUE),
      sd_T_dir   = stats::sd(x$T_dir, na.rm = TRUE),
      mean_T_sym = mean(x$T_sym, na.rm = TRUE),
      mean_tau95_ref = mean(x$tau_95_ref, na.rm = TRUE),
      mean_p_value = mean(x$p_value, na.rm = TRUE),
      mean_Delta_ind = mean(x$Delta_ind, na.rm = TRUE),
      mean_ratio = mean(x$ratio_T_over_Delta, na.rm = TRUE),
      mean_lambda = mean(x$lambda_conc, na.rm = TRUE),
      mean_beta = mean(x$beta_encoding, na.rm = TRUE),
      mean_peer_overlap = mean(x$peer_overlap, na.rm = TRUE),
      mean_morans_i = mean(x$morans_i_resid, na.rm = TRUE),
      mean_prevalence = mean(x$prevalence),
      mean_n_edges = mean(x$n_edges), mean_h = mean(x$bandwidth_h),
      pct_ridge_triggered = 100 * mean(x$ridge_triggered),
      stringsAsFactors = FALSE
    )
  }))
}

# --- Pooling the declared duplicate design points ---
#' Exact conditional test that k cells sharing one design point have a common
#' rejection probability.
exact_homogeneity <- function(counts, sizes, mc_limit = 2e5, mc_draws = 2e4) {
  counts <- as.integer(round(counts)); sizes <- as.integer(round(sizes))
  k <- length(counts)
  if (k < 2L || any(!is.finite(counts)) || any(sizes <= 0L)) return(NA_real_)
  # Equal cell sizes are required for the dispersion statistic below to be a
  # like-for-like comparison; unequal sizes are a design change, not noise.
  if (length(unique(sizes)) != 1L) return(NA_real_)
  n <- sizes[1]; R <- sum(counts)
  if (R == 0L || R == n * k) return(NA_real_)   # no dispersion is possible
  disp <- function(cc) sum((cc - R / k)^2)
  obs  <- disp(counts)
  # log multivariate-hypergeometric weight, up to the constant lchoose(n*k, R)
  lw <- function(cc) sum(lchoose(n, cc))
  n_terms  <- choose(R + k - 1, k - 1)          # size of the actual support
  grid_rows <- (R + 1)^(k - 1)                  # enumeration size before filtering
  if (is.finite(n_terms) && n_terms <= mc_limit &&
      is.finite(grid_rows) && grid_rows <= 4L * mc_limit) {
    # Exact: enumerate every composition of R into k parts.
    grid <- as.matrix(expand.grid(rep(list(0:R), k - 1L)))
    last <- R - rowSums(grid)
    keep <- last >= 0L & last <= n & apply(grid <= n, 1L, all)
    if (!any(keep)) return(NA_real_)
    cand <- cbind(grid[keep, , drop = FALSE], last[keep])
    lws  <- apply(cand, 1L, lw)
    w    <- exp(lws - max(lws)); w <- w / sum(w)   # normalise on the support
    return(sum(w[apply(cand, 1L, disp) >= obs - 1e-9]))
  }
  # Monte Carlo fallback: draw allocations by sampling which of the n*k
  # replicate slots hold the R rejections, which is the conditional law.
  hits <- vapply(seq_len(mc_draws), function(i) {
    slot <- sample.int(n * k, R, replace = FALSE)
    cc   <- tabulate(((slot - 1L) %/% n) + 1L, nbins = k)
    disp(cc) >= obs - 1e-9
  }, logical(1))
  (1 + sum(hits)) / (1 + mc_draws)              # plus-one, as everywhere else
}

pool_duplicate_designs_part1 <- function(rep_df) {
  if (!is.data.frame(rep_df) || !"design_key" %in% names(rep_df)) return(NULL)
  out <- list()
  for (ref in unique(rep_df$reference)) {
    sub <- rep_df[rep_df$reference == ref, , drop = FALSE]
    for (dk in unique(sub$design_key)) {
      x   <- sub[sub$design_key == dk, , drop = FALSE]
      cells <- unique(x$scenario)
      if (length(cells) < 2L) next          # nothing to pool
      B  <- sum(is.finite(x$reject))
      r  <- sum(x$reject, na.rm = TRUE)
      pr <- r / B
      ci <- wilson_ci(r, B)
      # Per-cell rates, for the agreement check.
      per <- vapply(cells, function(s)
        mean(x$reject[x$scenario == s], na.rm = TRUE), numeric(1))
      nper <- vapply(cells, function(s)
        sum(is.finite(x$reject[x$scenario == s])), numeric(1))
      # Exact conditional homogeneity test (see exact_homogeneity() above).
      chi <- if (pr > 0 && pr < 1)
        sum(nper * (per - pr)^2) / (pr * (1 - pr)) else NA_real_
      p_exact <- exact_homogeneity(round(per * nper), nper)
      out[[length(out) + 1L]] <- data.frame(
        reference = ref, design_key = dk,
        pooled_cells = paste(cells, collapse = " + "),
        n_cells = length(cells),
        n = x$n[1], delta = x$delta[1], rho_pi = x$rho_pi[1],
        a_out = x$a_out[1], h_quantile = x$h_quantile[1],
        B_rep_pooled = B,
        reject_rate_pooled = pr, mcse = mcse_prop(pr, B),
        ci_lo = ci[["lower"]], ci_hi = ci[["upper"]],
        per_cell_rates = paste(sprintf("%.3f", per), collapse = ", "),
        homogeneity_chisq = chi, homogeneity_df = length(cells) - 1L,
        # Descriptive only.
        homogeneity_p_chisq_approx = if (is.finite(chi))
          stats::pchisq(chi, df = length(cells) - 1L, lower.tail = FALSE) else
            NA_real_,
        homogeneity_p_exact = p_exact,
        overdispersion_ratio = if (length(cells) > 1L && pr > 0 && pr < 1)
          stats::var(round(per * nper)) / (nper[1] * pr * (1 - pr)) else NA_real_,
        note = paste("independent replications of one design point on disjoint",
                     "seed streams; homogeneity is a machinery diagnostic, not",
                     "a scientific test"),
        stringsAsFactors = FALSE)
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

#' Calibrate tau ONCE, on the primary fair null, on the Part I statistic.
calibrate_tau_part1 <- function(rep_df, cfg = CFG,
                                primary_scenario = "P1_fair_spatial",
                                primary_ref = "restricted_boot") {
  sel <- rep_df$scenario == primary_scenario & rep_df$reference == primary_ref
  if (!any(sel)) {
    warning("Primary fair-null scenario absent; tau not calibrated.")
    return(data.frame())
  }
  dk <- if ("design_key" %in% names(rep_df)) rep_df$design_key[sel][1] else NA
  pool_sel <- if (!is.na(dk))
    rep_df$design_key == dk & rep_df$reference == primary_ref else sel
  pooled_cells <- paste(sort(unique(rep_df$scenario[pool_sel])), collapse = " + ")
  Tv <- rep_df$T_dir[pool_sel]
  Tv <- Tv[is.finite(Tv)]
  tau <- unname(stats::quantile(Tv, 1 - cfg$alpha, names = FALSE))
  data.frame(
    layer = "part1_oracle",
    statistic = "T_dir",
    calibrated_on_scenario = primary_scenario,
    calibrated_on_reference = primary_ref,
    pooled_design_equivalent_cells = pooled_cells,
    n_replicates_used = length(Tv),
    quantile = 1 - cfg$alpha,
    tau = tau,
    # Bootstrap standard error of the calibrated quantile.
    tau_boot_se = stats::sd(replicate(1000, {
      unname(stats::quantile(sample(Tv, length(Tv), replace = TRUE),
                             1 - cfg$alpha, names = FALSE))
    })),
    note = paste("Calibrated once and held fixed; NOT re-estimated per",
                 "scenario. Pooled over cells sharing the primary fair-null",
                 "design point, which are independent replications of it."),
    stringsAsFactors = FALSE
  )
}

# Executed only when this file is run directly (Rscript R/03_part1_oracle.R).
if (sys.nframe() == 0L) run_part1()
