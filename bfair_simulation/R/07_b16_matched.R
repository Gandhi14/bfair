# R/07_b16_matched.R
# B16: the feasible-layer audit run on the P4 data sets themselves
# (same seeds), with the C3 thresholds held fixed, so that P4 and B16 are
# compared replicate by replicate.

BFAIR_B16_VERSION <- "b16-1"

# Confirmatory Part II thresholds (C3, B_cal = 2000).
# The file on disk must agree with these; a disagreement means the wrong
# tau_calibration.csv is being read.
B16_TAU_EXPECTED <- c(oracle = 0.0483186211767943, naive = 0.120670231206251,
                      plugin = 0.044068804319817,  full  = 0.043934581057743)
B16_TAU_PMEAN_EXPECTED <- c(oracle = 0.0483186211767943,
                            naive  = 0.120670231206251,
                            plugin = 0.0498471454258647,
                            full   = 0.050323834651379)

B16_DGP_COLS <- c("n", "delta", "rho_pi", "rho_f", "rho_out", "a_out",
                  "merit_effect", "kappa_align", "minority_share",
                  "feature_jitter")

# --- Thresholds ---
b16_load_tau <- function(path, tol = 1e-12) {
  if (!file.exists(path)) {
    msg("    tau file %s not found; using the Table 6.6 constants.", path)
    return(list(tau = B16_TAU_EXPECTED, tau_pmean = B16_TAU_PMEAN_EXPECTED,
                B_cal = 2000L, source = "constants (Table 6.6)"))
  }
  tt <- utils::read.csv(path, stringsAsFactors = FALSE)
  need <- c("variant", "tau", "tau_pmean", "n_replicates_used",
            "calibrated_on_scenario")
  miss <- setdiff(need, names(tt))
  if (length(miss)) stop("tau file lacks column(s): ", paste(miss, collapse = ", "),
                         call. = FALSE)
  if (any(tt$calibrated_on_scenario != "B1_fair_spatial"))
    stop("tau file was not calibrated on B1_fair_spatial.", call. = FALSE)
  tau  <- stats::setNames(tt$tau, tt$variant)[names(B16_TAU_EXPECTED)]
  taup <- stats::setNames(tt$tau_pmean, tt$variant)[names(B16_TAU_EXPECTED)]
  if (anyNA(tau))
    stop("tau file is missing a variant; need ",
         paste(names(B16_TAU_EXPECTED), collapse = ", "), call. = FALSE)
  d <- abs(tau - B16_TAU_EXPECTED)
  if (any(d > tol)) {
    print(data.frame(variant = names(tau), file = tau,
                     table_6_6 = B16_TAU_EXPECTED, abs_diff = d),
          row.names = FALSE)
    stop("The tau file does not reproduce Table 6.6. Point --tau at the C3 ",
         "confirmatory tau_calibration.csv (B_cal = 2000), not the exploratory ",
         "one (B_cal = 400).", call. = FALSE)
  }
  B_cal <- min(tt$n_replicates_used)
  if (B_cal < 2000L)
    msg("    !! tau file reports B_cal = %d (< 2000).", B_cal)
  list(tau = tau, tau_pmean = taup, B_cal = as.integer(B_cal),
       source = normalizePath(path))
}

# --- The B16 scenario row ---
b16_scenario <- function(cc) {
  p2 <- build_part2_scenarios(cc)
  b3 <- p2[p2$scenario == "B3_fair_spatial_outcome", , drop = FALSE]
  if (nrow(b3) != 1L) stop("B3_fair_spatial_outcome not found.", call. = FALSE)
  if (!identical(as.integer(b3$id), 103L))
    stop("B3 has id ", b3$id, ", not 103: build_part2_scenarios() is not the ",
         "2026-08-24e version that produced C3.", call. = FALSE)

  p1 <- build_confirm_scenarios_part1(cc, verbose = FALSE)
  p4 <- p1[p1$scenario == "P4_unfair_spatial_outcome", , drop = FALSE]
  if (nrow(p4) != 1L) stop("P4_unfair_spatial_outcome not found.", call. = FALSE)

  sc <- b3
  sc$scenario <- "B16_matched_P4"
  sc$role     <- "power"
  sc$delta    <- p4$delta

  for (col in B16_DGP_COLS) {
    a <- sc[[col]]; b <- p4[[col]]
    if (is.null(a) || is.null(b) || !isTRUE(all.equal(as.numeric(a), as.numeric(b))))
      stop(sprintf("B16 and P4 differ in %s (B16 = %s, P4 = %s).", col,
                   format(a), format(b)), call. = FALSE)
  }
  if (!is.null(sc$merit_curv) && is.finite(sc$merit_curv) && sc$merit_curv != 0)
    stop("B16 inherited merit_curv != 0 from B3.", call. = FALSE)
  if ((!is.null(sc$prior_range_med) && is.finite(sc$prior_range_med)) ||
      (!is.null(sc$prior_sigma_med) && is.finite(sc$prior_sigma_med)))
    stop("B16 inherited a non-default prior from B3.", call. = FALSE)

  # The pairing: B16 takes P4's id, and is run on stream 1.
  sc$id <- as.integer(p4$id)
  sc$paired_with <- p4$scenario
  sc
}

# --- One replicate ---
b16_one <- function(sc, r, taus, cc) {
  d <- run_one_part2(sc, r, stage = "calibrate", tau_map = NULL,
                     tau_pmean_map = NULL, cfg = cc)
  d$stage <- "evaluate_paired_P4"
  d$scenario <- sc$scenario
  d$paired_with <- sc$paired_with
  d$tau_used       <- unname(taus$tau[d$variant])
  d$tau_pmean_used <- unname(taus$tau_pmean[d$variant])
  d$reject         <- as.numeric(d$T_dec   > d$tau_used)
  d$reject_pmean   <- as.numeric(d$T_pmean > d$tau_pmean_used)
  d
}

# --- Pairing check against the Part I P4 replicates ---
b16_load_p4 <- function(path) {
  if (!file.exists(path)) return(NULL)
  p <- utils::read.csv(path, stringsAsFactors = FALSE)
  p[p$scenario == "P4_unfair_spatial_outcome", , drop = FALSE]
}

b16_check_pairing <- function(rows, p4, tol = 1e-10, stop_on_fail = TRUE) {
  if (is.null(p4) || !nrow(p4)) {
    msg("    !! pairing check SKIPPED: no Part I P4 replicates available.")
    return(invisible(NA))
  }
  or <- rows[rows$variant == "oracle", c("replication", "T_dec")]
  t1 <- p4[!duplicated(p4$replication), c("replication", "T_dir")]
  m  <- merge(or, t1, by = "replication")
  if (!nrow(m)) {
    msg("    !! pairing check: no overlapping replicates.")
    return(invisible(NA))
  }
  dd <- abs(m$T_dec - m$T_dir)
  n_bad <- sum(dd > tol)
  msg("    pairing check: %d replicates, max |T_dec(oracle) - T_dir(P4)| = %.3e, %d mismatches",
      nrow(m), max(dd), n_bad)
  if (n_bad && stop_on_fail)
    stop("B16 is NOT running on the P4 data sets. Check that the same ",
         "02_dgp.R, 00_setup.R (seed scheme) and k_peers/h_quantile were used ",
         "for C1.", call. = FALSE)
  invisible(n_bad == 0L)
}

# --- Summaries ---
b16_summary <- function(rows, B_cal) {
  do.call(rbind, lapply(split(rows, rows$variant), function(x) {
    B <- sum(is.finite(x$reject)); k <- sum(x$reject, na.rm = TRUE)
    ci <- two_source_ci(k, B, B_cal)
    Bp <- sum(is.finite(x$reject_pmean)); kp <- sum(x$reject_pmean, na.rm = TRUE)
    cip <- two_source_ci(kp, Bp, B_cal)
    data.frame(scenario = x$scenario[1], variant = x$variant[1],
               B_rep = B, B_cal = B_cal, n_reject = k, reject_rate = k / B,
               mcse = mcse_prop(k / B, B) * cal_inflation(B, B_cal),
               ci_lo = ci[["lower"]], ci_hi = ci[["upper"]],
               tau_used = x$tau_used[1],
               reject_rate_pmean = kp / Bp,
               ci_lo_pmean = cip[["lower"]], ci_hi_pmean = cip[["upper"]],
               mean_T_dec = mean(x$T_dec), sd_T_dec = stats::sd(x$T_dec),
               mean_T_pmean = mean(x$T_pmean),
               mean_T_post_sd = mean(x$T_post_sd, na.rm = TRUE),
               mean_replicate_sec = mean(x$replicate_sec, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
}

#' Exact McNemar on two paired 0/1 vectors. Reports the two-sided p-value, which
#' is what confirm_test_H1() computes (binom.test default), and the one-sided
#' p-value in the direction a > b, so that neither has to be derived by hand.
b16_mcnemar <- function(a, b, label_a, label_b, context) {
  ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]
  n_ab <- sum(a == 1 & b == 0); n_ba <- sum(a == 0 & b == 1); N <- n_ab + n_ba
  data.frame(context = context, a = label_a, b = label_b, n_pairs = length(a),
             rate_a = mean(a), rate_b = mean(b),
             n_a_not_b = n_ab, n_b_not_a = n_ba,
             p_two_sided = if (N) stats::binom.test(n_ab, N, 0.5)$p.value else NA_real_,
             p_one_sided_a_gt_b = if (N) stats::binom.test(n_ab, N, 0.5,
                                    alternative = "greater")$p.value else NA_real_,
             stringsAsFactors = FALSE)
}

b16_paired_tests <- function(rows, p4) {
  w <- stats::reshape(rows[, c("replication", "variant", "reject")],
                      idvar = "replication", timevar = "variant",
                      direction = "wide")
  out <- list(
    b16_mcnemar(w$reject.oracle, w$reject.plugin, "B16 oracle", "B16 plugin",
                "within B16 (D2 analogue)"),
    b16_mcnemar(w$reject.full, w$reject.plugin, "B16 full", "B16 plugin",
                "within B16"))
  if (!is.null(p4) && nrow(p4)) {
    for (rf in unique(p4$reference)) {
      x <- p4[p4$reference == rf, c("replication", "reject")]
      m <- merge(x, w, by = "replication")
      for (v in c("oracle", "plugin")) {
        out[[length(out) + 1L]] <- b16_mcnemar(
          m$reject, m[[paste0("reject.", v)]],
          paste0("P4 ", rf), paste0("B16 ", v), "P4 vs B16, same data sets")
      }
    }
    if ("reject_fixed" %in% names(p4)) {
      x <- p4[!duplicated(p4$replication), c("replication", "reject_fixed")]
      m <- merge(x, w, by = "replication")
      out[[length(out) + 1L]] <- b16_mcnemar(
        m$reject_fixed, m$reject.oracle, "P4 fixed rule (TAU_RUN_E)",
        "B16 oracle (tau_oracle)", "same statistic, two thresholds")
    }
  }
  do.call(rbind, out)
}

# --- The matched 3 x 2 table ---
b16_matched_table <- function(p1_path, p2_path, b16_rows, B_cal) {
  rows <- list()
  add <- function(row, layer, cell, method, x, B, ci) {
    rows[[length(rows) + 1L]] <<- data.frame(
      design_row = row, layer = layer, cell = cell, method = method,
      B = B, n_reject = x, rate = x / B, ci_lo = ci[["lower"]],
      ci_hi = ci[["upper"]], stringsAsFactors = FALSE)
  }
  if (file.exists(p1_path)) {
    p1 <- utils::read.csv(p1_path, stringsAsFactors = FALSE)
    P1_pool <- c("P1_fair_spatial", "R1_n800", "R2_rhopi0.25")
    spec <- list(list(row = "fair, a_out = 0",    cells = P1_pool, lab = "P1 (pooled)"),
                 list(row = "fair, a_out = 0.8",  cells = "P3_fair_spatial_outcome", lab = "P3"),
                 list(row = "unfair, a_out = 0.8", cells = "P4_unfair_spatial_outcome", lab = "P4"))
    for (s in spec) for (rf in unique(p1$reference)) {
      x <- p1[p1$scenario %in% s$cells & p1$reference == rf, ]
      if (!nrow(x)) next
      add(s$row, "Part I (oracle)", s$lab, rf, sum(x$reject), nrow(x),
          wilson_ci(sum(x$reject), nrow(x)))
    }
  } else msg("    (Part I file %s not found; Part I columns omitted.)", p1_path)

  if (file.exists(p2_path)) {
    p2 <- utils::read.csv(p2_path, stringsAsFactors = FALSE)
    spec <- list(list(row = "fair, a_out = 0",   cell = "B1_fair_spatial", lab = "B1"),
                 list(row = "fair, a_out = 0.8", cell = "B3_fair_spatial_outcome", lab = "B3"))
    for (s in spec) for (v in c("oracle", "plugin", "full")) {
      x <- p2[p2$scenario == s$cell & p2$variant == v & is.finite(p2$reject), ]
      if (!nrow(x)) next
      add(s$row, "Part II (feasible)", s$lab, v, sum(x$reject), nrow(x),
          two_source_ci(sum(x$reject), nrow(x), B_cal))
    }
  } else msg("    (Part II file %s not found; B1/B3 omitted.)", p2_path)

  for (v in c("oracle", "plugin", "full")) {
    x <- b16_rows[b16_rows$variant == v & is.finite(b16_rows$reject), ]
    if (!nrow(x)) next
    add("unfair, a_out = 0.8", "Part II (feasible)", "B16", v, sum(x$reject),
        nrow(x), two_source_ci(sum(x$reject), nrow(x), B_cal))
  }
  do.call(rbind, rows)
}

# --- Orchestration ---
run_b16 <- function(cfg = CFG, B_rep = 500L, rep_ids = seq_len(B_rep),
                    out_root = "output_confirm",
                    tau_path = file.path(out_root, "part2_bayes", "tau_calibration.csv"),
                    p1_path  = file.path(out_root, "part1_oracle", "replications_with_rules.csv"),
                    p2_path  = file.path(out_root, "part2_bayes", "replications.csv"),
                    pilot = 2L, check_only = FALSE) {
  assert_bfair_core()
  cc <- confirm_cfg(cfg, out_root)
  dir_b16 <- file.path(out_root, "b16_matched")
  dir.create(dir_b16, recursive = TRUE, showWarnings = FALSE)
  t_start <- Sys.time()

  msg("###############################################################")
  msg("#  B16: feasible-layer match to P4  (%s)", BFAIR_B16_VERSION)
  msg("#  code version : %s", BFAIR_CODE_VERSION)
  msg("#  replicates   : %d..%d (%d)   M_post: %d   cores: %d",
      min(rep_ids), max(rep_ids), length(rep_ids), cc$M_post, cc$n_cores)
  msg("###############################################################")
  if (!identical(BFAIR_CODE_VERSION, "2026-08-24e"))
    stop("B16 must run under the code version that produced C1 and C3 ",
         "(2026-08-24e); running ", BFAIR_CODE_VERSION, ".", call. = FALSE)
  if (!("merit_curv" %in% names(formals(simulate_bfair_data))))
    stop("The sourced 02_dgp.R has no merit_curv argument, so it is not the ",
         "2026-08-24e generator that run_one_part2() calls.", call. = FALSE)
  if (!check_only && !HAS_INLA)
    stop("INLA is required: without it Part II silently becomes a plug-in ",
         "audit.", call. = FALSE)

  taus <- b16_load_tau(tau_path)
  msg("    thresholds from %s (B_cal = %d)", taus$source, taus$B_cal)
  sc <- b16_scenario(cc)
  msg("    B16 clones B3 with delta = %.2f; runs on P4's seed streams (id %d, stream 1)",
      sc$delta, sc$id)
  p4 <- b16_load_p4(p1_path)
  if (is.null(p4)) {
    if (check_only)
      stop("Cannot verify the P4 pairing: ", p1_path, " not found. Copy C1's ",
           "output_confirm/part1_oracle/replications_with_rules.csv into this ",
           "folder's output_confirm/part1_oracle/, or pass --p1 <path>.",
           call. = FALSE)
    msg("    !! %s not found: the pairing cannot be verified.", p1_path)
  }

  if (!is.null(p4)) {
    chk <- do.call(rbind, lapply(head(rep_ids, 5L), function(r) {
      dat <- simulate_bfair_data(
        n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_f = sc$rho_f,
        rho_out = sc$rho_out, a_out = sc$a_out, merit_effect = sc$merit_effect,
        kappa_align = sc$kappa_align, minority_share = sc$minority_share,
        feature_jitter = sc$feature_jitter, merit_curv = 0,
        seed = seed_for(sc$id, r, 1L))
      pg <- bfair_peer_graph(dat$F_resid_oracle, k = cc$k_peers,
                             h_quantile = cc$h_quantile)
      data.frame(replication = r, variant = "oracle",
                 T_dec = bfair_T_dir(dat$O, dat$pi_true, pg, cc$eta))
    }))
    b16_check_pairing(chk, p4)
  }
  if (check_only) {
    msg("=== check-only: scenario, thresholds and pairing verified; nothing run ===")
    return(invisible(list(scenario = sc, taus = taus)))
  }

  # ---- pilot through the full Part II pipeline -----------------------------
  if (pilot > 0L) {
    msg("    pilot: %d replicate(s), serial", pilot)
    pil <- do.call(rbind, lapply(head(rep_ids, pilot),
                                 function(r) b16_one(sc, r, taus, cc)))
    b16_check_pairing(pil, p4)
  }

  # ---- full run -------------------------------------------------------------
  confirm_resolution(length(rep_ids), taus$B_cal, p = 0.5)
  # run_replicates() indexes 1..B; map that index onto the requested replicate
  # ids so that a chunk run on a second machine uses the P4 seeds of THOSE ids.
  res <- run_replicates(length(rep_ids),
                        function(k) b16_one(sc, rep_ids[k], taus, cc),
                        n_cores = cc$n_cores, label = sc$scenario)
  report_failures(res, sc$scenario)
  confirm_log_failures(res, "B16", sc$scenario, "-",
                       file.path(dir_b16, "failures.csv"))
  rows <- res$rows
  stop_if_no_replications(rows, "B16")
  b16_check_pairing(rows, p4)

  tag <- sprintf("_%03d-%03d", min(rep_ids), max(rep_ids))
  write.csv(rows, file.path(dir_b16, paste0("replications_B16", tag, ".csv")),
            row.names = FALSE)
  b16_finalise(rows, taus, p4, p1_path, p2_path, dir_b16)
  writeLines(c(
    sprintf("B16 matched run  %s", BFAIR_B16_VERSION),
    sprintf("finished      : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("elapsed (min) : %.1f", as.numeric(difftime(Sys.time(), t_start, units = "mins"))),
    sprintf("code version  : %s", BFAIR_CODE_VERSION),
    sprintf("replicates    : %d..%d (ok %d, failed %d)", min(rep_ids), max(rep_ids), res$n_ok, res$n_fail),
    sprintf("M_post        : %d", cc$M_post),
    sprintf("INLA threads  : %s", if (HAS_INLA) format(INLA::inla.getOption("num.threads")) else NA),
    sprintf("thresholds    : %s (B_cal = %d)", taus$source, taus$B_cal),
    sprintf("tau           : %s", paste(sprintf("%s=%.10f", names(taus$tau), taus$tau), collapse = ", ")),
    sprintf("DGP           : clone of B3 with delta = %.2f; seeds = P4 (id %d, stream 1)", sc$delta, sc$id),
    sprintf("decision      : reject = 1{T_dec > tau_v}, T_dec = order statistic as in 01_bfair_core.R"),
    "", "--- sessionInfo() ---", utils::capture.output(utils::sessionInfo())),
    file.path(dir_b16, paste0("b16_manifest", tag, ".txt")))
  msg("=== B16 COMPLETE -> %s (%.1f min) ===", dir_b16,
      as.numeric(difftime(Sys.time(), t_start, units = "mins")))
  invisible(rows)
}

#' Summaries, paired tests and the matched table from whatever replicate rows
#' are supplied -- one run, or several chunks bound together by b16_combine().
b16_finalise <- function(rows, taus, p4, p1_path, p2_path, dir_b16) {
  dup <- duplicated(rows[, c("replication", "variant")])
  if (any(dup)) stop("Duplicate (replication, variant) rows: chunks overlap.",
                     call. = FALSE)
  summ   <- b16_summary(rows, taus$B_cal)
  paired <- b16_paired_tests(rows, p4)
  matched <- b16_matched_table(p1_path, p2_path, rows, taus$B_cal)

  write.csv(rows,    file.path(dir_b16, "replications_B16.csv"), row.names = FALSE)
  write.csv(summ,    file.path(dir_b16, "summary_B16.csv"),      row.names = FALSE)
  write.csv(paired,  file.path(dir_b16, "paired_B16.csv"),       row.names = FALSE)
  write.csv(matched, file.path(dir_b16, "matched_design_table.csv"), row.names = FALSE)
  print(summ[, c("variant", "B_rep", "reject_rate", "ci_lo", "ci_hi")], row.names = FALSE)
  print(paired, row.names = FALSE)
  invisible(list(summary = summ, paired = paired, matched = matched))
}

#' Bind every replications_B16_*.csv chunk in the output folder and produce the
#' final tables. Needs no INLA, so it can run on any machine.
b16_combine <- function(cfg = CFG, out_root = "output_confirm",
                        tau_path = file.path(out_root, "part2_bayes", "tau_calibration.csv"),
                        p1_path  = file.path(out_root, "part1_oracle", "replications_with_rules.csv"),
                        p2_path  = file.path(out_root, "part2_bayes", "replications.csv")) {
  dir_b16 <- file.path(out_root, "b16_matched")
  fs <- list.files(dir_b16, pattern = "^replications_B16_[0-9]+-[0-9]+[.]csv$",
                   full.names = TRUE)
  if (!length(fs)) stop("No replications_B16_*.csv chunks in ", dir_b16, call. = FALSE)
  msg("    combining %d chunk(s): %s", length(fs), paste(basename(fs), collapse = ", "))
  rows <- do.call(rbind, lapply(fs, utils::read.csv, stringsAsFactors = FALSE))
  taus <- b16_load_tau(tau_path)
  p4   <- b16_load_p4(p1_path)
  b16_check_pairing(rows, p4)
  write.csv(rows, file.path(dir_b16, "replications_B16.csv"), row.names = FALSE)
  b16_finalise(rows, taus, p4, p1_path, p2_path, dir_b16)
}
