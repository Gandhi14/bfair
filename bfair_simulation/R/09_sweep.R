# R/09_sweep.R
# Oracle-layer sweeps (no INLA):
#   S1  delta with benign clustering (a_out = 0.80, rho_out = 0.30)
#   S2  delta without benign clustering (a_out = 0)
#   S3  rho_out in {0.10, 0.20, 0.50, 0.75} x delta in {0, 1.25}
#   S4  n in {400, 1600} x delta in {0, 1.25}
# References restricted_spatial (r = 2, 3), restricted_boot and oracle_boot on
# common random numbers.

BFAIR_SWEEP_VERSION <- "sweep-1"
SWEEP_ID0 <- 200L
SWEEP_REFS <- data.frame(
  label     = c("restricted_spatial_r2", "restricted_spatial_r3",
                "restricted_boot", "oracle_boot"),
  method    = c("restricted_spatial", "restricted_spatial",
                "restricted_boot", "oracle_boot"),
  rank      = c(2L, 3L, NA_integer_, NA_integer_),
  stringsAsFactors = FALSE)

# Oracle-layer transported threshold, used only if the C1 replication file is
# unavailable.
SWEEP_TAU_P1_PAPER <- 0.04841

# --- Cells ---
sweep_cells <- function(families = c("S1", "S2", "S3", "S4")) {
  bad <- setdiff(families, c("S1", "S2", "S3", "S4"))
  if (length(bad)) stop("Unknown family: ", paste(bad, collapse = ","), call. = FALSE)
  base <- function(family, ...) {
    d <- list(family = family, n = 800L, delta = 0, rho_pi = 0.25, rho_f = 0.25,
              rho_out = 0.30, a_out = 0.80, merit_effect = 1, kappa_align = 1,
              minority_share = 0.35, feature_jitter = 0, merit_curv = 0)
    ov <- list(...); if (length(ov)) d[names(ov)] <- ov
    as.data.frame(d, stringsAsFactors = FALSE)
  }
  deltas <- c(0, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00)
  sc <- list()
  # Families are always enumerated in full so that a cell keeps its id (and so
  # its seeds) whichever subset is requested; the subset is taken at the end.
  for (dl in deltas) sc[[length(sc) + 1L]] <- base("S1", delta = dl)
  for (dl in deltas) sc[[length(sc) + 1L]] <- base("S2", delta = dl, a_out = 0,
                                                   rho_out = 0)
  for (ro in c(0.10, 0.20, 0.50, 0.75)) for (dl in c(0, 1.25))
    sc[[length(sc) + 1L]] <- base("S3", delta = dl, rho_out = ro)
  for (nn in c(400L, 1600L)) for (dl in c(0, 1.25))
    sc[[length(sc) + 1L]] <- base("S4", delta = dl, n = nn)
  out <- do.call(rbind, sc)
  out$id <- SWEEP_ID0 + seq_len(nrow(out))
  stopifnot(max(out$id) < 256L)
  out$scenario <- with(out, sprintf("%s_n%d_d%.2f_aout%.2f_rout%.2f",
                                    family, n, delta, a_out, rho_out))
  out$stream <- 1L
  out[out$family %in% families, , drop = FALSE]
}

# --- One replicate: Part I machinery, every reference on common random numbers ---
sweep_one <- function(sc, r, cc, B = 499L, tau_p1 = SWEEP_TAU_P1_PAPER,
                      refs = SWEEP_REFS) {
  t0 <- Sys.time()
  dat <- simulate_bfair_data(
    n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_f = sc$rho_f,
    rho_out = sc$rho_out, a_out = sc$a_out, merit_effect = sc$merit_effect,
    kappa_align = sc$kappa_align, minority_share = sc$minority_share,
    feature_jitter = sc$feature_jitter, merit_curv = sc$merit_curv,
    seed = seed_for(sc$id, r, sc$stream))
  pg <- bfair_peer_graph(dat$F_resid_oracle, k = cc$k_peers,
                         h_quantile = cc$h_quantile)
  T_obs <- bfair_T_dir(dat$O, dat$pi_true, pg, cc$eta)
  th0 <- bfair_theta_design(dat$p0_oracle, dat$pi_true, pg, cc$eta)
  th  <- bfair_theta_design(dat$O_prob,    dat$pi_true, pg, cc$eta)
  seed_ref <- seed_for(sc$id, r, 100L)

  rows <- lapply(seq_len(nrow(refs)), function(k) {
    rf <- refs[k, ]
    ref <- prepare_reference(rf$method, O = dat$O, F_resid = dat$F_resid_oracle,
                             coords = dat$coords, p0_oracle = dat$p0_oracle,
                             spatial_rank = if (is.na(rf$rank)) 2L else rf$rank)
    T_null <- vapply(seq_len(B), function(b)
      bfair_T_dir(draw_null_outcome(dat$O, ref, seed = seed_ref + b),
                  dat$pi_true, pg, cc$eta), numeric(1))
    p <- perm_pval(T_null, T_obs, tail = "upper")
    data.frame(
      family = sc$family, scenario = sc$scenario, scenario_id = sc$id,
      replication = r, reference = rf$label, rank = rf$rank,
      n = length(dat$O), delta = sc$delta, a_out = sc$a_out,
      rho_out = sc$rho_out, rho_pi = sc$rho_pi, B_boot = B,
      T_dir = T_obs, p_value = p, reject = as.numeric(p <= cc$alpha),
      tau_p1 = tau_p1, reject_transport = as.numeric(T_obs > tau_p1),
      null_mean = mean(T_null), null_sd = stats::sd(T_null),
      theta_null = th0, theta_true = th, theta_signal = th - th0,
      n_basis = if (is.null(ref$n_basis)) NA_integer_ else ref$n_basis,
      n_clipped = if (is.null(ref$n_clipped)) NA_integer_ else ref$n_clipped,
      prevalence = mean(dat$O), n_edges = pg$n_edges, bandwidth_h = pg$h,
      dgp_seed = seed_for(sc$id, r, sc$stream), ref_seed = seed_ref,
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$replicate_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}

# --- Transported threshold from the archived C1 ensemble ---
sweep_tau_p1 <- function(p1_path, alpha = 0.05) {
  if (!file.exists(p1_path)) {
    msg("    !! %s not found: using the paper value tau_P1 = %.5f",
        p1_path, SWEEP_TAU_P1_PAPER)
    return(SWEEP_TAU_P1_PAPER)
  }
  p1 <- utils::read.csv(p1_path, stringsAsFactors = FALSE)
  x <- p1[p1$scenario %in% c("P1_fair_spatial", "R1_n800", "R2_rhopi0.25") &
            p1$reference == "restricted_spatial", c("scenario", "replication", "T_dir")]
  x <- x[!duplicated(x[, c("scenario", "replication")]), ]
  tau <- unname(stats::quantile(x$T_dir, 1 - alpha, names = FALSE))
  msg("    tau_P1 from %d pooled P1 datasets: %.5f (paper: %.5f)",
      nrow(x), tau, SWEEP_TAU_P1_PAPER)
  if (abs(tau - SWEEP_TAU_P1_PAPER) > 5e-4)
    msg("    !! differs from the paper value by more than 5e-4: check the file.")
  tau
}

# --- Regression check: reproduce C1 P4 exactly ---
sweep_check <- function(cc, p1_path, n_check = 5L, B = 499L) {
  if (!file.exists(p1_path)) {
    msg("    !! %s not found: regression check skipped.", p1_path)
    return(invisible(NA))
  }
  p1s <- build_confirm_scenarios_part1(cc, verbose = FALSE)
  p4 <- p1s[p1s$scenario == "P4_unfair_spatial_outcome", , drop = FALSE]
  if (nrow(p4) != 1L) stop("P4 not found in build_confirm_scenarios_part1().",
                           call. = FALSE)
  sc <- data.frame(family = "CHECK", scenario = "P4_unfair_spatial_outcome",
                   id = p4$id, stream = 1L, n = p4$n, delta = p4$delta,
                   rho_pi = p4$rho_pi, rho_f = p4$rho_f, rho_out = p4$rho_out,
                   a_out = p4$a_out, merit_effect = p4$merit_effect,
                   kappa_align = p4$kappa_align,
                   minority_share = p4$minority_share,
                   feature_jitter = p4$feature_jitter,
                   merit_curv = if (is.null(p4$merit_curv)) 0 else p4$merit_curv,
                   stringsAsFactors = FALSE)
  arch <- utils::read.csv(p1_path, stringsAsFactors = FALSE)
  arch <- arch[arch$scenario == "P4_unfair_spatial_outcome" &
                 arch$reference == "restricted_spatial", ]
  refs <- SWEEP_REFS[SWEEP_REFS$label == "restricted_spatial_r2", ]
  bad <- 0L
  for (r in seq_len(n_check)) {
    x <- sweep_one(sc, r, cc, B = B, refs = refs)
    a <- arch[arch$replication == r, ]
    if (nrow(a) != 1L) { msg("    rep %d: archive row missing", r); bad <- bad + 1L; next }
    okT <- abs(x$T_dir - a$T_dir) < 1e-10
    okp <- isTRUE(all.equal(x$p_value, a$p_value, tolerance = 0))
    msg("    P4 rep %d: T_dir %s (%.6f vs %.6f), p %s (%.4f vs %.4f)", r,
        if (okT) "ok" else "MISMATCH", x$T_dir, a$T_dir,
        if (okp) "ok" else "MISMATCH", x$p_value, a$p_value)
    bad <- bad + (!okT) + (!okp)
  }
  if (bad) stop(sprintf("Regression check failed (%d mismatches): the sweep does ",
                        bad), "not reproduce C1. Do not run the sweep.", call. = FALSE)
  msg("    regression check passed: C1 P4 reproduced exactly on %d replicates.",
      n_check)
  invisible(TRUE)
}

# --- Summaries ---
sweep_summary <- function(rows) {
  key <- c("family", "scenario", "n", "delta", "a_out", "rho_out", "reference")
  sp <- split(rows, interaction(rows[, key], drop = TRUE, lex.order = TRUE))
  out <- do.call(rbind, lapply(sp, function(x) {
    B <- nrow(x); k <- sum(x$reject); kt <- sum(x$reject_transport)
    ci <- wilson_ci(k, B); cit <- wilson_ci(kt, B)
    data.frame(x[1, key], B_rep = B,
               reject_rate = k / B, lo = ci[["lower"]], hi = ci[["upper"]],
               transport_rate = kt / B, transport_lo = cit[["lower"]],
               transport_hi = cit[["upper"]],
               mean_T = mean(x$T_dir), sd_T = stats::sd(x$T_dir),
               mean_theta_null = mean(x$theta_null),
               sd_theta_null = stats::sd(x$theta_null),
               mean_null_sd = mean(x$null_sd),
               mean_clipped = mean(x$n_clipped, na.rm = TRUE),
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  out[order(out$family, out$n, out$rho_out, out$reference, out$delta), ]
}

#' Size-adjusted sensitivity: within each (family, n, rho_out, reference), the
#' delta = 0 arm fixes the largest p-value cut-off with empirical level <= alpha,
#' and every delta > 0 arm is evaluated at that cut-off.
sweep_size_adjusted <- function(rows, alpha = 0.05) {
  grp <- c("family", "n", "a_out", "rho_out", "reference")
  sp <- split(rows, interaction(rows[, grp], drop = TRUE, lex.order = TRUE))
  out <- do.call(rbind, lapply(sp, function(x) {
    p0 <- x$p_value[x$delta == 0]
    if (!length(p0)) return(NULL)
    cand <- sort(unique(c(0, p0)))
    crit <- max(cand[vapply(cand, function(cc) mean(p0 <= cc) <= alpha, logical(1))])
    do.call(rbind, lapply(sort(unique(x$delta[x$delta > 0])), function(dl) {
      p1 <- x$p_value[x$delta == dl]
      k <- sum(p1 <= crit); ci <- wilson_ci(k, length(p1))
      data.frame(x[1, grp], delta = dl, crit_p = crit,
                 level_adj = mean(p0 <= crit), B_rep = length(p1),
                 power_nominal = mean(p1 <= alpha), power_adj = k / length(p1),
                 lo = ci[["lower"]], hi = ci[["upper"]],
                 stringsAsFactors = FALSE, row.names = NULL)
    }))
  }))
  out[order(out$family, out$n, out$rho_out, out$reference, out$delta), ]
}

#' Power curves for S1 and S2 (base graphics, no extra packages).
sweep_figure <- function(summ, file) {
  cols <- c(restricted_spatial_r2 = "#1b6ca8", restricted_spatial_r3 = "#2a9d8f",
            restricted_boot = "#e76f51", oracle_boot = "black")
  ltys <- c(restricted_spatial_r2 = 1, restricted_spatial_r3 = 1,
            restricted_boot = 2, oracle_boot = 3)
  grDevices::pdf(file, width = 9, height = 4)
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
  on.exit({ graphics::par(op); grDevices::dev.off() })
  for (fam in c("S1", "S2")) {
    s <- summ[summ$family == fam, ]
    if (!nrow(s)) next
    plot(NA, xlim = range(s$delta), ylim = c(0, 1), xlab = expression(delta),
         ylab = "Rejection rate",
         main = if (fam == "S1") "With benign clustering (a_out = 0.8)"
                else "Without benign clustering (a_out = 0)")
    graphics::abline(h = 0.05, col = "grey60", lty = 3)
    for (rf in names(cols)) {
      x <- s[s$reference == rf, ]; x <- x[order(x$delta), ]
      if (!nrow(x)) next
      graphics::polygon(c(x$delta, rev(x$delta)), c(x$lo, rev(x$hi)),
                        col = grDevices::adjustcolor(cols[rf], 0.15), border = NA)
      graphics::lines(x$delta, x$reject_rate, col = cols[rf], lty = ltys[rf], lwd = 2)
      graphics::points(x$delta, x$reject_rate, col = cols[rf], pch = 19, cex = 0.6)
    }
    if (fam == "S1")
      graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2,
                       col = cols, lty = ltys,
                       legend = c("restricted spatial, r = 2",
                                  "restricted spatial, r = 3",
                                  "merit-only", "oracle"))
  }
  invisible(file)
}

# --- Driver ---
run_sweep <- function(cfg = CFG, families = c("S1", "S2", "S3", "S4"),
                      rep_ids = 1:500, B = 499L, out_root = "output_confirm",
                      p1_path = file.path(out_root, "part1_oracle",
                                          "replications_with_rules.csv"),
                      check_only = FALSE, pilot = TRUE) {
  assert_bfair_core()
  cc <- confirm_cfg(cfg, out_root)
  dir_out <- file.path(out_root, "sweep")
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  t_start <- Sys.time()
  if (!identical(BFAIR_CODE_VERSION, "2026-08-24e"))
    stop("Run under code version 2026-08-24e; got ", BFAIR_CODE_VERSION, call. = FALSE)

  scs <- sweep_cells(families)
  used <- c(build_confirm_scenarios_part1(cc, verbose = FALSE)$id,
            build_part2_scenarios(cc)$id, CONFIRM_THETA_ID0 + 1:24)
  if (any(scs$id %in% used))
    stop("Sweep scenario ids overlap existing streams: ",
         paste(intersect(scs$id, used), collapse = ","), call. = FALSE)

  msg("###############################################################")
  msg("#  Oracle-layer sweeps (%s): families %s | %d cells | reps %d..%d | B = %d",
      BFAIR_SWEEP_VERSION, paste(families, collapse = ","), nrow(scs),
      min(rep_ids), max(rep_ids), B)
  msg("#  references: %s", paste(SWEEP_REFS$label, collapse = ", "))
  msg("###############################################################")

  sweep_check(cc, p1_path, n_check = if (check_only) 10L else 3L, B = 499L)
  tau_p1 <- sweep_tau_p1(p1_path, cc$alpha)
  if (check_only) {
    x <- do.call(rbind, lapply(c(1L, 6L), function(i)
      sweep_one(scs[min(i, nrow(scs)), ], 1L, cc, B, tau_p1)))
    print(x[, c("scenario", "reference", "T_dir", "p_value", "reject",
                "theta_null", "replicate_sec")], row.names = FALSE)
    msg("=== check-only complete; nothing written ===")
    return(invisible(x))
  }

  if (pilot) {
    tp <- Sys.time()
    big <- scs[which.max(scs$n), ]
    invisible(sweep_one(big, rep_ids[1], cc, B, tau_p1))
    sec_big <- as.numeric(difftime(Sys.time(), tp, units = "secs"))
    tp <- Sys.time()
    invisible(sweep_one(scs[1, ], rep_ids[1], cc, B, tau_p1))
    sec <- as.numeric(difftime(Sys.time(), tp, units = "secs"))
    tot <- sec * sum(scs$n <= 800L) + sec_big * sum(scs$n > 800L)
    msg("    pilot: %.1f s per replicate at n = 800, %.1f s at n = %d; projected wall time %.0f min on %d cores",
        sec, sec_big, max(scs$n), tot * length(rep_ids) / max(1L, cc$n_cores) / 60,
        cc$n_cores)
  }

  tag <- sprintf("_%03d-%03d", min(rep_ids), max(rep_ids))
  all_rows <- list(); n_fail <- 0L
  for (i in seq_len(nrow(scs))) {
    sc <- scs[i, ]
    res <- run_replicates(length(rep_ids),
                          function(k) sweep_one(sc, rep_ids[k], cc, B, tau_p1),
                          n_cores = cc$n_cores, label = sc$scenario)
    report_failures(res, sc$scenario)
    confirm_log_failures(res, "sweep", sc$scenario, "-",
                         file.path(dir_out, "failures.csv"))
    n_fail <- n_fail + res$n_fail
    if (!is.null(res$rows)) {
      all_rows[[sc$scenario]] <- res$rows
      write.csv(res$rows, file.path(dir_out, paste0("replications_", sc$scenario,
                                                    tag, ".csv")), row.names = FALSE)
    }
    msg("    [%d/%d] %s: %d ok, %d failed (%.1f min elapsed)", i, nrow(scs),
        sc$scenario, res$n_ok, res$n_fail,
        as.numeric(difftime(Sys.time(), t_start, units = "mins")))
  }
  rows <- do.call(rbind, all_rows)
  stop_if_no_replications(rows, "sweep")
  sweep_finalise(rows, dir_out)

  writeLines(c(
    sprintf("Oracle-layer sweeps  %s", BFAIR_SWEEP_VERSION),
    sprintf("finished      : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("elapsed (min) : %.1f", as.numeric(difftime(Sys.time(), t_start, units = "mins"))),
    sprintf("code version  : %s", BFAIR_CODE_VERSION),
    sprintf("families      : %s (%d cells, ids %d..%d)", paste(families, collapse = ","),
            nrow(scs), min(scs$id), max(scs$id)),
    sprintf("replicates    : %d..%d per cell (failed %d)", min(rep_ids), max(rep_ids), n_fail),
    sprintf("B (bootstrap) : %d", B),
    sprintf("tau_P1        : %.6f", tau_p1),
    "decision      : reject = 1{ p <= alpha }, p = (1 + #{T* >= T}) / (B + 1)",
    "", "--- sessionInfo() ---", utils::capture.output(utils::sessionInfo())),
    file.path(dir_out, paste0("sweep_manifest", tag, ".txt")))
  msg("=== SWEEP COMPLETE -> %s (%.1f min) ===", dir_out,
      as.numeric(difftime(Sys.time(), t_start, units = "mins")))
  invisible(rows)
}

sweep_finalise <- function(rows, dir_out) {
  dup <- duplicated(rows[, c("scenario", "replication", "reference")])
  if (any(dup)) stop("Duplicate (scenario, replication, reference) rows: ",
                     "chunks overlap.", call. = FALSE)
  summ <- sweep_summary(rows)
  adj  <- sweep_size_adjusted(rows)
  write.csv(rows, file.path(dir_out, "replications_sweep.csv"), row.names = FALSE)
  write.csv(summ, file.path(dir_out, "summary_sweep.csv"), row.names = FALSE)
  write.csv(adj,  file.path(dir_out, "size_adjusted_sweep.csv"), row.names = FALSE)
  sweep_figure(summ, file.path(dir_out, "fig_power_curves.pdf"))
  msg("    wrote replications_sweep.csv, summary_sweep.csv, size_adjusted_sweep.csv, fig_power_curves.pdf")
  print(summ[, c("family", "n", "delta", "rho_out", "reference", "B_rep",
                 "reject_rate", "transport_rate")], row.names = FALSE, digits = 3)
  invisible(list(summary = summ, size_adjusted = adj))
}

#' Bind chunk files written by separate --from/--to runs.
sweep_combine <- function(out_root = "output_confirm") {
  dir_out <- file.path(out_root, "sweep")
  fs <- list.files(dir_out, pattern = "^replications_S[0-9].*_[0-9]{3}-[0-9]{3}\\.csv$",
                   full.names = TRUE)
  if (!length(fs)) stop("No chunk files in ", dir_out, call. = FALSE)
  rows <- do.call(rbind, lapply(fs, utils::read.csv, stringsAsFactors = FALSE))
  msg("    combining %d chunk files, %d rows", length(fs), nrow(rows))
  sweep_finalise(rows, dir_out)
}

