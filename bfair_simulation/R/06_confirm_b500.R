# R/06_confirm_b500.R
# Confirmatory run with pre-specified cells, budgets and decision rules.
#   C1  Part I cells at B_rep = 500 and the rank frontier r = 2..6 (rule D1)
#   C2  closed-form sweep of the fair-null pedestal theta_0
#   C3  Part II cells at B_rep = 500, thresholds from B_cal = 2000 (rule D2)
#   C4  paired prior-sensitivity cells
#   C5  zone-parity comparator

BFAIR_CONFIRM_VERSION <- "confirm-1"

CONFIRM_ARCHIVE_CODE_VERSION <- "2026-08-22e"

# Basis ranks the frontier must cover.
CONFIRM_P1_RANKS <- c(2L, 3L, 4L, 5L, 6L)

## ---- thresholds from the exploratory run ------------------------------------
# Part I, T_dir, pooled over P1_fair_spatial + R1_n800 + R2_rhopi0.25, n = 300.
TAU_RUN_E          <- 0.0482809524
TAU_RUN_E_BOOT_SE  <- 0.0004848
# Part I centred rule: 95th percentile of (T_dir - theta_true_null) on the same
# pooled primary fair null.
TAU_CENTRED_RUN_E  <- 0.0055560
# Part II, T_dec, calibrated on B1_fair_spatial at B_cal = 400.
TAU_P2_RUN_E <- c(oracle = 0.0487014770669468, naive = 0.12105320641258,
                  plugin = 0.0442498265863628, full = 0.0442599210455654)
# Companion thresholds for the posterior-mean decision rule.
TAU_P2_PMEAN_RUN_E <- c(oracle = 0.0487014770669468, naive = 0.12105320641258,
                        plugin = 0.0499880, full = 0.0505055)

# Non-R7 confirmatory cells.
CONFIRM_P1_CELLS_REQUIRED <- c("P1_fair_spatial",
                               "P3_fair_spatial_outcome",
                               "P4_unfair_spatial_outcome")
CONFIRM_P1_CELLS_OPTIONAL <- c("R1_n800", "R2_rhopi0.25")

CONFIRM_P1_CELLS <- c(CONFIRM_P1_CELLS_REQUIRED, CONFIRM_P1_CELLS_OPTIONAL,
                      sprintf("R7_nullrank%d_level", CONFIRM_P1_RANKS),
                      sprintf("R7_nullrank%d_power", CONFIRM_P1_RANKS))

CONFIRM_P1_REFS <- c("restricted_spatial", "restricted_boot",
                     "oracle_boot", "merit_strata")

CONFIRM_P2_CELLS <- c("B1_fair_spatial", "B3_fair_spatial_outcome",
                      "B10_fair_misspec_merit_spatial")

# C2 sweep grid. Deliberately crossed rather than one-factor-at-a-time, because
# the exploratory evidence is that a_out acts on the SCALE of theta_0 and the
# question is whether rho_out and n modulate that scale effect.
CONFIRM_THETA_GRID <- expand.grid(
  a_out   = c(0, 0.2, 0.4, 0.8),
  rho_out = c(0.15, 0.30, 0.60),
  n       = c(400L, 1600L),
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
CONFIRM_THETA_R <- 200L

# Scenario-id block for the C2 sweep.
CONFIRM_THETA_ID0 <- 150L

confirm_cfg <- function(cfg = CFG, out_root = "output_confirm") {
  if (!identical(as.integer(cfg$n), 800L))
    stop("The confirmatory run requires n = 800 so that replicates 1..100 ",
         "reproduce the exploratory run. Ambient cfg$n is ", cfg$n,
         ". Run in the default (standard) mode, NOT --quick or --strict.",
         call. = FALSE)
  if (!identical(as.integer(cfg$M_post), 1000L))
    stop("The confirmatory run requires M_post = 1000; ambient value is ",
         cfg$M_post, ".", call. = FALSE)

  cc <- cfg
  cc$mode           <- paste0(cfg$mode, "+confirm")
  cc$B_rep          <- 500L    # Part I evaluation budget
  cc$B_perm         <- 499L
  cc$B_cal_p1       <- 1500L   # three pooled duplicate cells x 500
  cc$B_rep_p2_null  <- 500L
  cc$B_rep_p2_power <- 500L
  cc$B_cal_p2       <- 2000L
  cc$out_root       <- out_root
  cc$dir_part1      <- file.path(out_root, "part1_oracle")
  cc$dir_part2      <- file.path(out_root, "part2_bayes")
  cc$dir_report     <- file.path(out_root, "report")
  cc$dir_theta      <- file.path(out_root, "theta_sweep")
  cc$dir_zp         <- file.path(out_root, "zp_diagnostic")
  for (d in c(cc$dir_part1, cc$dir_part2, cc$dir_report,
              cc$dir_theta, cc$dir_zp))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  cc
}

#' Monte Carlo standard error of a proportion, with the two-source inflation
#' that a finite calibration sample induces. Printed at the head of every stage
#' so that the reader of the log knows the resolution before seeing the numbers.
confirm_resolution <- function(B_rep, B_cal = NA_integer_, p = 0.05) {
  se <- sqrt(p * (1 - p) / B_rep)
  inf <- if (is.na(B_cal)) 1 else sqrt(1 + B_rep / B_cal)
  msg("    resolution: B_rep=%d B_cal=%s  SE(p=%.2f)=%.4f (inflation %.3f)",
      B_rep, if (is.na(B_cal)) "-" else format(B_cal), p, se * inf, inf)
  invisible(se * inf)
}

#' Append the condition messages of failed replicates to failures.csv.
confirm_log_failures <- function(res, stage, scenario, arm, path) {
  if (res$n_fail == 0L) return(invisible(NULL))
  df <- data.frame(stage = stage, scenario = scenario, arm = arm,
                   n_fail = res$n_fail, n_ok = res$n_ok,
                   message = as.character(res$errors),
                   stringsAsFactors = FALSE)
  write.table(df, path, sep = ",", row.names = FALSE,
              col.names = !file.exists(path), append = file.exists(path))
  invisible(df)
}

confirm_r7_inventory <- function(full) {
  m  <- regmatches(full$scenario,
                   regexec("^R7_nullrank([0-9]+)_(level|power)$", full$scenario))
  ok <- vapply(m, length, integer(1)) == 3L
  if (!any(ok)) return(NULL)
  data.frame(scenario = full$scenario[ok],
             id   = full$id[ok],
             rank = as.integer(vapply(m[ok], `[`, character(1), 2L)),
             arm  = vapply(m[ok], `[`, character(1), 3L),
             stringsAsFactors = FALSE)
}

build_confirm_scenarios_part1 <- function(cfg = CFG,
                                          ranks = CONFIRM_P1_RANKS,
                                          verbose = TRUE) {
  full <- build_part1_scenarios(cfg)
  stopifnot(max(full$id) == nrow(full), !any(duplicated(full$scenario)))

  inv <- confirm_r7_inventory(full)
  if (is.null(inv))
    stop("build_part1_scenarios() contains no R7_nullrank<k>_{level,power} arms, ",
         "so there is no basis-rank frontier to confirm and no template to ",
         "clone. Scenarios present:\n  ",
         paste(full$scenario, collapse = "\n  "), call. = FALSE)

  have <- sort(intersect(inv$rank[inv$arm == "level"],
                         inv$rank[inv$arm == "power"]))
  if (!length(have))
    stop("No R7 rank has BOTH a level and a power arm. A rank can only be ",
         "judged on the pair. Arms present: ",
         paste(inv$scenario, collapse = ", "), call. = FALSE)
  need <- setdiff(ranks, have)

  if (verbose) {
    msg("    R7 arms in build_part1_scenarios(): ranks {%s}",
        paste(have, collapse = ","))
    if (length(need))
      msg("    synthesising missing ranks {%s} from the rank-%d template",
          paste(need, collapse = ","), max(have))
  }

  # Clone the highest complete existing pair.
  ext <- full
  if (length(need)) {
    tmpl_rank <- max(have)
    tl <- full[full$scenario == sprintf("R7_nullrank%d_level", tmpl_rank), ]
    tp <- full[full$scenario == sprintf("R7_nullrank%d_power", tmpl_rank), ]
    stopifnot(nrow(tl) == 1L, nrow(tp) == 1L)
    add <- list()
    for (rk in sort(need)) {
      a <- tl; a$scenario <- sprintf("R7_nullrank%d_level", rk)
      a$spatial_rank <- as.integer(rk)
      b <- tp; b$scenario <- sprintf("R7_nullrank%d_power", rk)
      b$spatial_rank <- as.integer(rk)
      add[[length(add) + 1L]] <- a
      add[[length(add) + 1L]] <- b
    }
    # APPENDED, never interleaved: pre-existing ids must not move.
    ext <- rbind(full, do.call(rbind, add))
  }
  ext$id <- seq_len(nrow(ext))
  stopifnot(max(ext$id) < 256L)   # seed_for() packs scenario < 256
  stopifnot(identical(ext$id[seq_len(nrow(full))], full$id))

  dgp_cols <- c("n", "delta", "rho_pi", "rho_f", "rho_out", "a_out",
                "merit_effect", "kappa_align", "minority_share",
                "feature_jitter", "h_quantile", "spatial_rank")
  dgp_cols <- intersect(dgp_cols, names(ext))
  design_key <- apply(ext[, dgp_cols, drop = FALSE], 1L,
                      function(r) paste(format(r, digits = 12), collapse = "|"))
  first_id <- ext$id[match(design_key, design_key)]
  ext$design_key   <- design_key
  ext$duplicate_of <- ifelse(first_id == ext$id, NA_integer_, first_id)

  missing_req <- setdiff(CONFIRM_P1_CELLS_REQUIRED, ext$scenario)
  if (length(missing_req))
    stop("Required confirmatory cells absent from the scenario frame: ",
         paste(missing_req, collapse = ", "), ".\nScenarios present:\n  ",
         paste(ext$scenario, collapse = "\n  "), call. = FALSE)

  opt <- intersect(CONFIRM_P1_CELLS_OPTIONAL, ext$scenario)
  if (verbose && length(opt) < length(CONFIRM_P1_CELLS_OPTIONAL))
    msg(paste("    !! calibration duplicate(s) {%s} absent from this code",
              "version; the tau pool shrinks accordingly and the two-source",
              "inflation factor rises. Reported by confirm_stage_C1()."),
        paste(setdiff(CONFIRM_P1_CELLS_OPTIONAL, opt), collapse = ","))

  cells <- c(CONFIRM_P1_CELLS_REQUIRED, opt,
             sprintf("R7_nullrank%d_level", ranks),
             sprintf("R7_nullrank%d_power", ranks))
  cells <- intersect(unique(cells), ext$scenario)
  # Record what is actually being run, for the manifest.
  CONFIRM_P1_CELLS <<- cells

  keep <- ext[ext$scenario %in% cells, , drop = FALSE]
  keep[order(keep$id), , drop = FALSE]
}

#' Scenario ids drive the seed streams, so the confirmatory frame must assign
#' every archived scenario the id it had in the archive.
check_scenario_ids <- function(scenarios, archive_csv) {
  if (!file.exists(archive_csv)) {
    msg("    !! scenario-id check SKIPPED: %s not found.", archive_csv)
    return(invisible(NULL))
  }
  old <- utils::read.csv(archive_csv, stringsAsFactors = FALSE)
  if (!all(c("scenario", "scenario_id") %in% names(old))) {
    msg("    !! scenario-id check SKIPPED: archive lacks scenario/scenario_id.")
    return(invisible(NULL))
  }
  map_old <- unique(old[, c("scenario", "scenario_id")])
  i <- match(scenarios$scenario, map_old$scenario)
  shared <- !is.na(i)
  if (!any(shared)) {
    msg("    !! scenario-id check: no confirmatory cell appears in the archive.")
    return(invisible(NULL))
  }
  bad <- shared & scenarios$id != map_old$scenario_id[i]
  msg("    scenario-id check: %d of %d cells present in the archive, %d shifted",
      sum(shared), nrow(scenarios), sum(bad))
  if (any(bad)) {
    print(data.frame(scenario = scenarios$scenario[bad],
                     id_now = scenarios$id[bad],
                     id_archive = map_old$scenario_id[i[bad]]),
          row.names = FALSE)
    stop("Scenario ids have shifted relative to the archived run, so these ",
         "cells would be simulated on DIFFERENT data than the exploratory run ",
         "and the two are not comparable. This normally means the running code ",
         "version defines a different scenario set from the version that ",
         "produced the archive (archive: ", CONFIRM_ARCHIVE_CODE_VERSION,
         ", running: ", BFAIR_CODE_VERSION, "). Check out the archive's code ",
         "version, or delete the archive and re-run the exploratory study ",
         "under the current one.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Regression test: replicates 1..100 of the confirmatory run must reproduce the
#' exploratory run exactly, because neither B_rep nor B_perm enters seed_for().
check_reproduction <- function(new_rows, archive_csv, tol = 1e-10) {
  if (!file.exists(archive_csv)) {
    msg("    !! reproduction check SKIPPED: %s not found. Copy the exploratory ",
        archive_csv)
    msg("       replications.csv there to enable the check.")
    return(invisible(NULL))
  }
  old <- utils::read.csv(archive_csv, stringsAsFactors = FALSE)
  key <- function(d) paste(d$scenario, d$reference, d$replication, sep = "|")
  m <- match(key(old), key(new_rows))
  ok <- !is.na(m)
  if (!any(ok)) {
    msg("    !! reproduction check: no overlapping (scenario, reference, rep).")
    return(invisible(NULL))
  }
  d <- abs(old$T_dir[ok] - new_rows$T_dir[m[ok]])
  n_bad <- sum(d > tol, na.rm = TRUE)
  msg("    reproduction check: %d overlapping audits, max |dT_dir| = %.3e, %d mismatches",
      sum(ok), max(d, na.rm = TRUE), n_bad)
  if (n_bad > 0L) {
    bad <- head(old[ok, c("scenario", "reference", "replication")][d > tol, ], 5)
    print(bad, row.names = FALSE)
    stop("Confirmatory run does NOT reproduce the exploratory run on shared ",
         "replicates. Resolve this before interpreting any confirmatory ",
         "number.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Stage C1.
confirm_stage_C1 <- function(cc, archive_csv = "output_part1/replications.csv") {
  msg("=== C1: Part I confirmatory cells ===")
  sc <- build_confirm_scenarios_part1(cc)
  check_scenario_ids(sc, archive_csv)
  # B_cal is the pooled size of the primary fair-null design point, which is
  # however many cells share P1's design key -- not a constant.
  n_pool <- sum(sc$design_key ==
                  sc$design_key[match("P1_fair_spatial", sc$scenario)])
  cc$B_cal_p1 <- n_pool * cc$B_rep
  msg("    tau pooled over %d design-equivalent cell(s) => B_cal = %d",
      n_pool, cc$B_cal_p1)
  confirm_resolution(cc$B_rep, cc$B_cal_p1)
  msg("    %d cells x %d references x %d replicates = %d audits",
      nrow(sc), length(CONFIRM_P1_REFS), cc$B_rep,
      nrow(sc) * length(CONFIRM_P1_REFS) * cc$B_rep)

  res <- run_part1(cc, scenarios = sc, refs = CONFIRM_P1_REFS)
  rep_df <- res$replications

  check_reproduction(rep_df, archive_csv)

  # Rule F and Rule C, evaluated at the OUT-OF-SAMPLE exploratory thresholds.
  rep_df$reject_fixed   <- as.numeric(rep_df$T_dir > TAU_RUN_E)
  rep_df$reject_centred <- as.numeric(
    rep_df$T_dir - rep_df$theta_true_null > TAU_CENTRED_RUN_E)
  write.csv(rep_df, file.path(cc$dir_part1, "replications_with_rules.csv"),
            row.names = FALSE)

  # Threshold drift: is the confirmatory tau consistent with the exploratory one?
  tau_new <- res$tau$tau[1]
  se_new  <- res$tau$tau_boot_se[1]
  z <- (tau_new - TAU_RUN_E) / sqrt(se_new^2 + TAU_RUN_E_BOOT_SE^2)
  msg("    tau: run e = %.7f (se %.7f), confirmatory = %.7f (se %.7f), z = %.2f",
      TAU_RUN_E, TAU_RUN_E_BOOT_SE, tau_new, se_new, z)
  if (abs(z) > 2) msg("    !! thresholds differ by more than 2 SE: report both.")

  invisible(res)
}

#' D1: the pre-specified rank decision.
confirm_decide_rank <- function(rep_df, ref = "restricted_spatial",
                                alpha = 0.05, p_gate = 0.10,
                                sens_slack = 0.05) {
  d <- rep_df[rep_df$reference == ref &
                grepl("^R7_nullrank", rep_df$scenario), , drop = FALSE]
  if (!nrow(d)) return(list(frontier = NULL, adopted = NA_integer_))
  d$rank <- as.integer(sub("^R7_nullrank(\\d+)_.*$", "\\1", d$scenario))
  d$arm  <- sub("^.*_(level|power)$", "\\1", d$scenario)

  fr <- do.call(rbind, lapply(sort(unique(d$rank)), function(rk) {
    lv <- d[d$rank == rk & d$arm == "level",  ]
    pw <- d[d$rank == rk & d$arm == "power",  ]
    x <- sum(lv$reject); B <- nrow(lv)
    ci <- wilson_ci(x, B)
    # Exact one-sided test of H0: p <= alpha.
    pe <- if (B > 0L) stats::binom.test(x, B, alpha, alternative = "greater")$p.value
          else NA_real_
    data.frame(rank = rk, B_level = B, level = x / B,
               level_lo = ci[1], level_hi = ci[2], exact_p_gt_alpha = pe,
               B_power = nrow(pw), sensitivity = mean(pw$reject),
               stringsAsFactors = FALSE)
  }))

  best <- max(fr$sensitivity, na.rm = TRUE)
  elig <- fr$exact_p_gt_alpha > p_gate & fr$sensitivity >= best - sens_slack
  adopted <- if (any(elig, na.rm = TRUE)) min(fr$rank[which(elig)]) else NA_integer_
  msg("    D1 rank decision: best sensitivity %.3f; eligible ranks {%s}; adopted %s",
      best, paste(fr$rank[which(elig)], collapse = ","),
      if (is.na(adopted)) "NONE -- report the frontier only" else adopted)
  list(frontier = fr, adopted = adopted)
}

confirm_stage_C2 <- function(cc, grid = CONFIRM_THETA_GRID,
                            R = CONFIRM_THETA_R) {
  msg("=== C2: pedestal sweep (closed form, no resampling) ===")
  msg("    %d grid cells x %d draws = %d simulations",
      nrow(grid), R, nrow(grid) * R)
  fail_path <- file.path(cc$dir_theta, "failures.csv")

  one <- function(gid, g, r) {
    sid <- CONFIRM_THETA_ID0 + gid
    dat <- simulate_bfair_data(
      n = g$n, delta = 0,
      rho_pi = 0.25, rho_f = 0.25,
      rho_out = g$rho_out, a_out = g$a_out,
      merit_effect = 1, kappa_align = 1, minority_share = 0.35,
      feature_jitter = 0, seed = seed_for(sid, r, 1L))
    pg <- bfair_peer_graph(dat$F_resid_oracle, k = cc$k_peers,
                           h_quantile = cc$h_quantile)
    th0 <- bfair_theta_design(dat$p0_oracle, dat$pi_true, pg, cc$eta)
    th  <- bfair_theta_design(dat$O_prob,    dat$pi_true, pg, cc$eta)
    res_merit <- dat$O - inv_logit(dat$eta_merit)
    data.frame(
      grid_id = gid, scenario_id = sid, replication = r,
      n = g$n, a_out = g$a_out, rho_out = g$rho_out,
      theta_null = th0, theta_realised = th, theta_signal = th - th0,
      prevalence = mean(dat$O), mean_pi = mean(dat$pi_true),
      var_bernoulli = mean(dat$O) * (1 - mean(dat$O)),
      morans_i_resid = bfair_morans_i(res_merit, dat$coords, k = 8L),
      n_edges = pg$n_edges, bandwidth_h = pg$h,
      dgp_seed = seed_for(sid, r, 1L),
      stringsAsFactors = FALSE)
  }

  rows <- list()
  for (gid in seq_len(nrow(grid))) {
    g  <- grid[gid, ]
    t0 <- Sys.time()
    res <- run_replicates(R, function(r) one(gid, g, r),
                          n_cores = cc$n_cores,
                          label = sprintf("theta|a%.1f|r%.2f|n%d",
                                          g$a_out, g$rho_out, g$n))
    rows[[length(rows) + 1L]] <- res$rows
    report_failures(res, "theta_sweep")
    confirm_log_failures(res, "C2",
                         sprintf("a%.1f_r%.2f_n%d", g$a_out, g$rho_out, g$n),
                         "-", fail_path)
    msg("    a_out=%.1f rho_out=%.2f n=%4d  %3d/%3d ok (%.1fs)",
        g$a_out, g$rho_out, g$n, res$n_ok, R,
        as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }
  rows <- rows[vapply(rows, is.data.frame, logical(1))]
  sweep <- do.call(rbind, rows)
  stop_if_no_replications(sweep, "C2 pedestal sweep")

  key <- interaction(sweep$a_out, sweep$rho_out, sweep$n, drop = TRUE)
  summ <- do.call(rbind, lapply(split(sweep, key), function(x) data.frame(
    n = x$n[1], a_out = x$a_out[1], rho_out = x$rho_out[1], R = nrow(x),
    mean_theta_null = mean(x$theta_null),
    sd_theta_null   = stats::sd(x$theta_null),
    var_theta_null  = stats::var(x$theta_null),
    mcse_mean       = stats::sd(x$theta_null) / sqrt(nrow(x)),
    mean_prevalence = mean(x$prevalence),
    # theta_0 scaled by the Bernoulli variance of the decision rate.
    ratio_theta_over_pq = mean(x$theta_null / x$var_bernoulli),
    mean_morans_i   = mean(x$morans_i_resid),
    stringsAsFactors = FALSE)))
  summ <- summ[order(summ$n, summ$rho_out, summ$a_out), ]

  # D4: descriptive variance model. Reported with its diagnostics; no
  # confirmatory threshold is attached.
  fit <- try(stats::lm(log(var_theta_null) ~ log1p(a_out^2) + log(rho_out) +
                         log(n), data = summ), silent = TRUE)
  if (!inherits(fit, "try-error")) {
    msg("    D4 variance model, log Var(theta_0) ~ log1p(a_out^2) + log(rho_out) + log(n):")
    print(summary(fit)$coefficients)
    msg("    adjusted R^2 = %.3f", summary(fit)$adj.r.squared)
    utils::capture.output(summary(fit),
      file = file.path(cc$dir_theta, "variance_model.txt"))
  }

  write.csv(sweep, file.path(cc$dir_theta, "theta_sweep_draws.csv"),
            row.names = FALSE)
  write.csv(summ,  file.path(cc$dir_theta, "theta_sweep_summary.csv"),
            row.names = FALSE)
  print(summ, row.names = FALSE)
  invisible(list(draws = sweep, summary = summ, fit = fit))
}

# --- C3.  Part II confirmatory cells at B_rep = 500, B_cal = 2000 ---
confirm_stage_C3 <- function(cc) {
  msg("=== C3: Part II confirmatory cells ===")
  all_sc <- build_part2_scenarios(cc)
  sc <- all_sc[all_sc$scenario %in% CONFIRM_P2_CELLS, , drop = FALSE]
  missing <- setdiff(CONFIRM_P2_CELLS, sc$scenario)
  if (length(missing))
    stop("Confirmatory Part II cells absent: ", paste(missing, collapse = ", "),
         call. = FALSE)
  if (!"B1_fair_spatial" %in% sc$scenario)
    stop("B1_fair_spatial must be retained: it is the calibration anchor.",
         call. = FALSE)
  confirm_resolution(cc$B_rep_p2_null, cc$B_cal_p2)
  msg("    %d cells x %d variants x %d replicates, plus %d calibration replicates",
      nrow(sc), length(PART2_VARIANTS), cc$B_rep_p2_null, cc$B_cal_p2)

  res <- run_part2(cc, scenarios = sc, primary_null = "B1_fair_spatial",
                   B_rep_cal = cc$B_cal_p2, B_rep_eval = cc$B_rep_p2_null)

  # Threshold drift against the exploratory calibration.
  if (is.data.frame(res$tau)) {
    for (v in names(TAU_P2_RUN_E)) {
      i <- match(v, res$tau$variant)
      if (!is.na(i))
        msg("    tau[%s]: run e = %.6f, confirmatory = %.6f (se %.6f)",
            v, TAU_P2_RUN_E[[v]], res$tau$tau[i], res$tau$tau_boot_se[i])
    }
  }
  invisible(res)
}

#' D2: the pre-specified paired test of H1. Applied to the C3 replication frame.
confirm_test_H1 <- function(rep_df, cells = c("B3_fair_spatial_outcome",
                                              "B10_fair_misspec_merit_spatial")) {
  out <- do.call(rbind, lapply(cells, function(s) {
    x <- rep_df[rep_df$scenario == s, , drop = FALSE]
    w <- stats::reshape(x[, c("replication", "variant", "reject")],
                        idvar = "replication", timevar = "variant",
                        direction = "wide")
    pg <- w[["reject.plugin"]]; or <- w[["reject.oracle"]]
    keep <- !is.na(pg) & !is.na(or)
    pg <- pg[keep]; or <- or[keep]
    n10 <- sum(pg == 1 & or == 0); n01 <- sum(pg == 0 & or == 1)
    p <- if (n10 + n01 > 0L)
      stats::binom.test(n10, n10 + n01, 0.5)$p.value else NA_real_
    data.frame(scenario = s, n_pairs = length(pg),
               level_plugin = mean(pg), level_oracle = mean(or),
               n10 = n10, n01 = n01, mcnemar_p = p,
               D2_confirmed = !is.na(p) && p < 0.01 && mean(or) > mean(pg),
               stringsAsFactors = FALSE)
  }))
  msg("    D2 (oracle worse than plug-in): confirmed in %d of %d cells",
      sum(out$D2_confirmed), nrow(out))
  print(out, row.names = FALSE)
  out
}

confirm_stage_C4 <- function(cc, B_rep = 300L) {
  msg("=== C4: paired prior-sensitivity cells ===")
  all_sc <- build_part2_scenarios(cc)
  anchor <- function(nm) {
    a <- all_sc[all_sc$scenario == nm, , drop = FALSE]
    if (nrow(a) != 1L) stop("anchor cell not found: ", nm, call. = FALSE)
    a
  }
  b1 <- anchor("B1_fair_spatial")
  b5 <- anchor("B5_power_delta2.0")

  # Prior medians taken verbatim from the exploratory prior cells, so that the
  # paired run answers the same question the unpaired one asked.
  pri <- rbind(
    data.frame(tag = "range0.03", prior_range_med = 0.03,
               prior_sigma_med = NA_real_, stringsAsFactors = FALSE),
    data.frame(tag = "range0.30", prior_range_med = 0.30,
               prior_sigma_med = NA_real_, stringsAsFactors = FALSE),
    data.frame(tag = "sigma0.75", prior_range_med = NA_real_,
               prior_sigma_med = 0.75, stringsAsFactors = FALSE))

  cells <- list()
  for (base_row in list(b1, b5)) {
    # The anchor itself, re-run on the same ids so that the paired comparison
    # has a same-run baseline rather than one borrowed from C3.
    a <- base_row; a$scenario_label <- paste0(base_row$scenario, "|prior_default")
    cells[[length(cells) + 1L]] <- a
    for (k in seq_len(nrow(pri))) {
      z <- base_row
      z$prior_range_med <- pri$prior_range_med[k]
      z$prior_sigma_med <- pri$prior_sigma_med[k]
      z$scenario_label  <- paste0(base_row$scenario, "|prior_", pri$tag[k])
      cells[[length(cells) + 1L]] <- z    # id deliberately UNCHANGED
    }
  }

  fail_path <- file.path(cc$dir_part2, "failures_C4.csv")
  # Exploratory thresholds, so that every prior cell is judged out of sample
  # against a threshold no prior cell helped to set.
  tau_map       <- as.list(TAU_P2_RUN_E)
  tau_pmean_map <- as.list(TAU_P2_PMEAN_RUN_E)
  rows <- list()
  for (cl in cells) {
    t0 <- Sys.time()
    res <- run_replicates(
      B_rep,
      function(r) {
        d <- run_one_part2(cl, r, stage = "evaluate",
                           tau_map = tau_map, tau_pmean_map = tau_pmean_map,
                           cfg = cc)
        d$scenario_label <- cl$scenario_label
        d
      },
      n_cores = cc$n_cores, label = cl$scenario_label)
    rows[[length(rows) + 1L]] <- res$rows
    report_failures(res, cl$scenario_label)
    confirm_log_failures(res, "C4", cl$scenario_label, "-", fail_path)
    msg("    %-34s %3d/%3d ok (%.1fs)", cl$scenario_label, res$n_ok, B_rep,
        as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }
  rows <- rows[vapply(rows, is.data.frame, logical(1))]
  out <- do.call(rbind, rows)
  stop_if_no_replications(out, "C4 paired prior cells")
  write.csv(out, file.path(cc$dir_part2, "prior_paired_replications.csv"),
            row.names = FALSE)

  # Paired McNemar of each prior cell against its own default, per variant.
  base_of <- sub("\\|prior_.*$", "", out$scenario_label)
  tag_of  <- sub("^.*\\|prior_", "", out$scenario_label)
  cmp <- list()
  for (b in unique(base_of)) for (v in unique(out$variant)) {
    d0 <- out[base_of == b & tag_of == "default" & out$variant == v, ]
    for (tg in setdiff(unique(tag_of[base_of == b]), "default")) {
      d1 <- out[base_of == b & tag_of == tg & out$variant == v, ]
      m <- match(d0$replication, d1$replication)
      ok <- !is.na(m)
      a <- d0$reject[ok]; bb <- d1$reject[m[ok]]
      n10 <- sum(bb == 1 & a == 0); n01 <- sum(bb == 0 & a == 1)
      p <- if (n10 + n01 > 0L)
        stats::binom.test(n10, n10 + n01, 0.5)$p.value else NA_real_
      cmp[[length(cmp) + 1L]] <- data.frame(
        base = b, variant = v, prior = tg, n_pairs = sum(ok),
        rate_default = mean(a), rate_prior = mean(bb),
        n10 = n10, n01 = n01, mcnemar_p = p, stringsAsFactors = FALSE)
    }
  }
  cmp <- do.call(rbind, cmp)
  write.csv(cmp, file.path(cc$dir_part2, "prior_paired_mcnemar.csv"),
            row.names = FALSE)
  print(cmp, row.names = FALSE)
  invisible(list(replications = out, mcnemar = cmp))
}

confirm_stage_C5 <- function(cc, cells = c("P1_fair_spatial",
                                           "P3_fair_spatial_outcome",
                                           "P4_unfair_spatial_outcome"),
                             reps = 1:40,
                             refs = c("restricted_spatial", "restricted_boot",
                                      "oracle_boot", "merit_strata",
                                      "spatial_strata", "global_perm")) {
  msg("=== C5: zone-parity seed diagnostic ===")
  sc_all <- build_confirm_scenarios_part1(cc, verbose = FALSE)
  rows <- list()
  for (nm in cells) {
    sc <- sc_all[sc_all$scenario == nm, , drop = FALSE]
    if (!nrow(sc)) { msg("    skipping absent cell %s", nm); next }
    for (r in reps) {
      dat <- simulate_bfair_data(
        n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_f = sc$rho_f,
        rho_out = sc$rho_out, a_out = sc$a_out,
        merit_effect = sc$merit_effect, kappa_align = sc$kappa_align,
        minority_share = sc$minority_share,
        feature_jitter = sc$feature_jitter,
        seed = seed_for(sc$id, r, 1L))
      # Reference-free observed statistics, computed ONCE.
      T_obs <- vapply(cc$zp_grids,
                      function(g) zp_statistic(dat$O, dat$pi_true,
                                               dat$coords, g), numeric(1))
      seed_ref <- seed_for(sc$id, r, 100L)
      for (rf in refs) {
        ref <- prepare_reference(rf, O = dat$O,
                                 F_resid = dat$F_resid_oracle,
                                 coords = dat$coords,
                                 p0_oracle = dat$p0_oracle,
                                 spatial_rank = sc$spatial_rank)
        # Per-grid null statistics, on the SAME seed base the audit uses.
        G <- length(cc$zp_grids)
        Tn <- matrix(NA_real_, cc$B_perm, G)
        for (b in seq_len(cc$B_perm)) {
          Ostar <- draw_null_outcome(dat$O, ref, seed = seed_ref + 500000L + b)
          Tn[b, ] <- vapply(cc$zp_grids,
                            function(g) zp_statistic(Ostar, dat$pi_true,
                                                     dat$coords, g), numeric(1))
        }
        p_raw <- vapply(seq_len(G),
                        function(g) perm_pval(Tn[, g], T_obs[g]), numeric(1))
        rows[[length(rows) + 1L]] <- data.frame(
          scenario = nm, scenario_id = sc$id, replication = r, reference = rf,
          grid = cc$zp_grids, T_obs = T_obs, p_raw = p_raw,
          T_null_mean = colMeans(Tn, na.rm = TRUE),
          T_null_sd = apply(Tn, 2L, stats::sd, na.rm = TRUE),
          p_bonf = min(1, min(p_raw, na.rm = TRUE) * G),
          best_grid = cc$zp_grids[which.min(p_raw)],
          zp_reject = as.numeric(min(1, min(p_raw, na.rm = TRUE) * G)
                                 <= cc$alpha),
          stringsAsFactors = FALSE)
      }
    }
    msg("    %s: %d replicates x %d references done", nm, length(reps),
        length(refs))
  }
  d <- do.call(rbind, rows)
  stop_if_no_replications(d, "C5 zone-parity diagnostic")

  # ASSERTION: the observed statistic is reference-free.
  key <- interaction(d$scenario, d$replication, d$grid, drop = TRUE)
  spread <- vapply(split(d$T_obs, key),
                   function(x) diff(range(x, na.rm = TRUE)), numeric(1))
  msg("    max across-reference spread of the OBSERVED zp statistic: %.3e",
      max(spread, na.rm = TRUE))
  if (max(spread, na.rm = TRUE) > 1e-12)
    stop("zp_statistic() differs across references on identical data. This is ",
         "a bug, not a calibration effect. Do not report the comparator until ",
         "it is fixed.", call. = FALSE)

  # Attribution: how much of the decision disagreement comes from grid
  # selection, and how much from the p-value scale at a fixed grid?
  w <- d[d$grid == d$best_grid, ]
  bykey <- interaction(w$scenario, w$replication, drop = TRUE)
  agg <- do.call(rbind, lapply(split(w, bykey), function(x) data.frame(
    scenario = x$scenario[1], replication = x$replication[1],
    n_distinct_decision = length(unique(x$zp_reject)),
    n_distinct_best_grid = length(unique(x$best_grid)),
    p_bonf_spread = diff(range(x$p_bonf, na.rm = TRUE)),
    stringsAsFactors = FALSE)))
  msg("    datasets with a split decision: %d/%d (%.1f%%)",
      sum(agg$n_distinct_decision > 1L), nrow(agg),
      100 * mean(agg$n_distinct_decision > 1L))
  msg("    datasets with a split selected grid: %d/%d (%.1f%%)",
      sum(agg$n_distinct_best_grid > 1L), nrow(agg),
      100 * mean(agg$n_distinct_best_grid > 1L))

  write.csv(d,   file.path(cc$dir_zp, "zp_per_grid.csv"), row.names = FALSE)
  write.csv(agg, file.path(cc$dir_zp, "zp_attribution.csv"), row.names = FALSE)
  invisible(list(per_grid = d, attribution = agg))
}

# --- Orchestration ---
run_confirmatory <- function(cfg = CFG, stages = c("C1", "C2", "C3", "C4", "C5"),
                            out_root = "output_confirm",
                            archive_csv = "output_part1/replications.csv") {
  assert_bfair_core()
  cc <- confirm_cfg(cfg, out_root)
  t_start <- Sys.time()

  msg("###############################################################")
  msg("#  B-FAIR CONFIRMATORY RUN                                     ")
  msg("#  code version   : %s", BFAIR_CODE_VERSION)
  msg("#  confirm version: %s", BFAIR_CONFIRM_VERSION)
  if (!identical(BFAIR_CODE_VERSION, CONFIRM_ARCHIVE_CODE_VERSION))
    msg("#  !! WARNING: the archived exploratory run was produced by %s. The\n#     reproduction and scenario-id checks will only pass under that version.",
        CONFIRM_ARCHIVE_CODE_VERSION)
  msg("#  mode           : %s", cc$mode)
  msg("#  stages         : %s", paste(stages, collapse = ", "))
  msg("#  output          : %s", normalizePath(out_root, mustWork = FALSE))
  msg("###############################################################")

  out <- list()
  if ("C1" %in% stages) {
    out$C1 <- confirm_stage_C1(cc, archive_csv = archive_csv)
    out$D1 <- confirm_decide_rank(out$C1$replications)
    if (is.data.frame(out$D1$frontier))
      write.csv(out$D1$frontier,
                file.path(cc$dir_part1, "rank_frontier_confirm.csv"),
                row.names = FALSE)
  }
  if ("C2" %in% stages) out$C2 <- confirm_stage_C2(cc)
  if ("C3" %in% stages) {
    out$C3 <- confirm_stage_C3(cc)
    out$D2 <- confirm_test_H1(out$C3$replications)
    write.csv(out$D2, file.path(cc$dir_part2, "H1_paired_confirm.csv"),
              row.names = FALSE)
  }
  if ("C4" %in% stages) out$C4 <- confirm_stage_C4(cc)
  if ("C5" %in% stages) out$C5 <- confirm_stage_C5(cc)

  manifest <- c(
    sprintf("B-FAIR confirmatory run"),
    sprintf("started              : %s", format(t_start, "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("finished             : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("elapsed (min)        : %.1f",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))),
    sprintf("BFAIR_CODE_VERSION   : %s", BFAIR_CODE_VERSION),
    sprintf("BFAIR_CONFIRM_VERSION: %s", BFAIR_CONFIRM_VERSION),
    sprintf("mode                 : %s", cc$mode),
    sprintf("stages               : %s", paste(stages, collapse = ", ")),
    sprintf("n                    : %d", cc$n),
    sprintf("B_rep (Part I)       : %d", cc$B_rep),
    sprintf("B_perm               : %d", cc$B_perm),
    sprintf("B_cal_p1 (pooled)    : %d", cc$B_cal_p1),
    sprintf("B_rep_p2_null        : %d", cc$B_rep_p2_null),
    sprintf("B_cal_p2             : %d", cc$B_cal_p2),
    sprintf("M_post               : %d", cc$M_post),
    sprintf("n_cores              : %d", cc$n_cores),
    sprintf("Part I references    : %s", paste(CONFIRM_P1_REFS, collapse = ", ")),
    sprintf("Part I cells         : %s", paste(CONFIRM_P1_CELLS, collapse = ", ")),
    sprintf("Part II cells        : %s", paste(CONFIRM_P2_CELLS, collapse = ", ")),
    sprintf("TAU_RUN_E            : %.10f", TAU_RUN_E),
    sprintf("TAU_CENTRED_RUN_E    : %.10f", TAU_CENTRED_RUN_E),
    sprintf("TAU_P2_RUN_E         : %s",
            paste(sprintf("%s=%.7f", names(TAU_P2_RUN_E), TAU_P2_RUN_E),
                  collapse = ", ")),
    sprintf("INLA available       : %s", if (exists("HAS_INLA")) HAS_INLA else NA),
    "",
    "--- sessionInfo() ---",
    utils::capture.output(utils::sessionInfo()))
  writeLines(manifest, file.path(out_root, "confirm_manifest.txt"))
  saveRDS(list(cfg = cc, stages = stages, results = out),
          file.path(out_root, "confirm_results.rds"))

  msg("=== CONFIRMATORY RUN COMPLETE -> %s (%.1f min) ===", out_root,
      as.numeric(difftime(Sys.time(), t_start, units = "mins")))
  invisible(out)
}
