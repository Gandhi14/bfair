# R/08_condref.R
# Design-conditional reference for the feasible layer. Posterior draws of pi
# and the features are held fixed; outcomes are resampled from the fair world
# (fitted without pi) and the decision statistic is recomputed on each, giving
# p = (1 + #{T_dec* >= T_dec}) / (B + 1).

BFAIR_CONDREF_VERSION <- "condref-1"
CONDREF_VARIANTS <- c("oracle", "plugin", "full")

# --- Cells ---
condref_cells <- function(cc, cells = c("B3", "B16")) {
  bad <- setdiff(cells, c("B1", "B3", "B16"))
  if (length(bad)) stop("Unknown cell(s): ", paste(bad, collapse = ", "),
                        ". Use B1, B3, B16.", call. = FALSE)
  p2 <- build_part2_scenarios(cc)
  get2 <- function(label, id) {
    s <- p2[p2$scenario == label, , drop = FALSE]
    if (nrow(s) != 1L) stop(label, " not found.", call. = FALSE)
    if (!identical(as.integer(s$id), id))
      stop(label, " has id ", s$id, ", not ", id, ": build_part2_scenarios() ",
           "is not the 2026-08-24e version that produced C3.", call. = FALSE)
    s
  }
  out <- list()
  if ("B1" %in% cells) {
    s <- get2("B1_fair_spatial", 101L)
    s$stream <- 2L; s$cell <- "B1"; s$paired_with <- "C3 B1 (evaluate)"
    out$B1 <- s
  }
  if ("B3" %in% cells) {
    s <- get2("B3_fair_spatial_outcome", 103L)
    s$stream <- 2L; s$cell <- "B3"; s$paired_with <- "C3 B3 (evaluate)"
    out$B3 <- s
  }
  if ("B16" %in% cells) {
    s <- b16_scenario(cc)                    # id = P4 id, all DGP columns = P4
    s$stream <- 1L; s$cell <- "B16"; s$paired_with <- "P4 (C1) and B16"
    out$B16 <- s
  }
  out[intersect(c("B1", "B3", "B16"), cells)]
}

condref_data <- function(sc, r) {
  simulate_bfair_data(
    n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_f = sc$rho_f,
    rho_out = sc$rho_out, a_out = sc$a_out,
    merit_effect = sc$merit_effect, kappa_align = sc$kappa_align,
    minority_share = sc$minority_share, feature_jitter = sc$feature_jitter,
    merit_curv = if (is.null(sc$merit_curv) || !is.finite(sc$merit_curv)) 0
                 else sc$merit_curv,
    seed = seed_for(sc$id, r, sc$stream))
}

condref_T_cols <- function(Ostar, pi_v, pg, eta = CFG$eta) {
  if (eta >= 1) return(rep(0, ncol(Ostar)))
  i <- pg$i; j <- pg$j; w <- pg$w
  den <- sum(w)
  if (!is.finite(den) || den <= 0) return(rep(NA_real_, ncol(Ostar)))
  n  <- nrow(Ostar)
  d  <- pi_v[j] - pi_v[i]
  cP <- w * pmax(d, 0) / den                    # pays when O_j = 1, O_i = 0
  cN <- w * pmax(-d, 0) / den                   # pays when O_i = 1, O_j = 0
  agg <- rowsum(c(cP, cN), c(j, i))
  u <- numeric(n); u[as.integer(rownames(agg))] <- agg[, 1]
  W <- Matrix::sparseMatrix(i = i, j = j, x = cP + cN, dims = c(n, n))
  quad <- colSums(Ostar * as.matrix(W %*% Ostar))
  (1 - eta) * (as.vector(crossprod(u, Ostar)) - quad)
}

#' T_dir for every (posterior draw m, column k) under ONE fixed graph: M x K.
#' The plugin variant. Two dense matrix products, so the cost is BLAS-bound.
condref_T_plugin <- function(Ostar, Pi, pg, eta = CFG$eta) {
  if (eta >= 1) return(matrix(0, ncol(Pi), ncol(Ostar)))
  i <- pg$i; j <- pg$j; E <- length(i); n <- nrow(Ostar)
  wn <- pg$w / sum(pg$w)
  D  <- Pi[j, , drop = FALSE] - Pi[i, , drop = FALSE]          # E x M
  Jinc <- Matrix::sparseMatrix(i = j, j = seq_len(E), x = 1, dims = c(n, E))
  Iinc <- Matrix::sparseMatrix(i = i, j = seq_len(E), x = 1, dims = c(n, E))
  U <- as.matrix(Jinc %*% (wn * pmax(D, 0)) + Iinc %*% (wn * pmax(-D, 0)))  # n x M
  C <- wn * abs(D); rm(D)
  P <- Ostar[i, , drop = FALSE] * Ostar[j, , drop = FALSE]     # E x K
  (1 - eta) * (crossprod(U, Ostar) - crossprod(C, P))         # M x K
}

#' Abort the replicate unless the vectorised values equal bfair_T_dir().
condref_assert_T <- function(vec, O, pi_v, pg, eta, what, tol = 1e-12) {
  ref <- bfair_T_dir(O, pi_v, pg, eta)
  if (!is.finite(vec) || abs(vec - ref) > tol)
    stop(sprintf("%s: vectorised T_dir = %.17g but bfair_T_dir = %.17g.",
                 what, vec, ref), call. = FALSE)
  invisible(TRUE)
}

# --- Resampled outcomes from the fitted fair null ---
condref_resample <- function(O, ref, seed_ref, B) {
  vapply(seq_len(B), function(b)
    as.numeric(draw_null_outcome(O, ref, seed = seed_ref + b)), numeric(length(O)))
}

condref_ref_info <- function(ref) {
  c(n_basis = ref$n_basis, n_clipped = ref$n_clipped,
    glm_converged = as.numeric(isTRUE(ref$converged)))
}

# --- One replicate ---
condref_one <- function(sc, r, cc, ranks = c(2L, 3L), B = 499L,
                        variants = CONDREF_VARIANTS, taus = NULL) {
  t0 <- Sys.time()
  dat <- condref_data(sc, r)
  n <- length(dat$O)
  seed_ref <- seed_for(sc$id, r, 100L)
  tau_fix <- function(v) if (is.null(taus)) NA_real_ else unname(taus$tau[[v]])
  rows <- list()

  row <- function(v, rk, T_obs, T_null, info) {
    p <- perm_pval(T_null, T_obs, tail = "upper")
    th <- unname(stats::quantile(T_null, 1 - cc$alpha, names = FALSE))
    tf <- tau_fix(v)
    data.frame(
      cell = sc$cell, scenario = sc$scenario, scenario_id = sc$id,
      stream = sc$stream, replication = r, variant = v, rank = rk,
      B_boot = length(T_null), n = n, delta = sc$delta, a_out = sc$a_out,
      T_dec_obs = T_obs, p_value = p, reject = as.numeric(p <= cc$alpha),
      tau_hat = th, reject_tauhat = as.numeric(T_obs > th),
      null_mean = mean(T_null), null_sd = stats::sd(T_null),
      tau_fixed = tf, reject_fixed = as.numeric(T_obs > tf),
      n_basis = unname(info["n_basis"]), n_clipped = unname(info["n_clipped"]),
      glm_converged = unname(info["glm_converged"]),
      prevalence = mean(dat$O), seed_ref = seed_ref,
      dgp_seed = seed_for(sc$id, r, sc$stream),
      stringsAsFactors = FALSE)
  }

  ## ---- oracle: Part I machinery, exactly ---------------------------------
  if ("oracle" %in% variants) {
    pg_or <- bfair_peer_graph(dat$F_resid_oracle, k = cc$k_peers,
                              h_quantile = cc$h_quantile)
    T_obs <- bfair_T_dir(dat$O, dat$pi_true, pg_or, cc$eta)
    for (rk in ranks) {
      ref <- prepare_reference("restricted_spatial", O = dat$O,
                               F_resid = dat$F_resid_oracle,
                               coords = dat$coords, p0_oracle = dat$p0_oracle,
                               spatial_rank = rk)
      T_null <- vapply(seq_len(B), function(b)
        bfair_T_dir(draw_null_outcome(dat$O, ref, seed = seed_ref + b),
                    dat$pi_true, pg_or, cc$eta), numeric(1))
      rows[[length(rows) + 1L]] <- row("oracle", rk, T_obs, T_null,
                                       condref_ref_info(ref))
    }
  }

  feas <- intersect(variants, c("plugin", "full"))
  if (length(feas)) {
    if (!HAS_INLA) stop("INLA is required for plugin/full.", call. = FALSE)
    ## ---- nuisance posterior: identical calls and seed to run_one_part2() --
    set.seed(seed_for(sc$id, r, 200L + sc$stream))
    mesh   <- make_spde_mesh(dat$coords, cc)
    pi_obj <- fit_pi_spde(dat$A, dat$coords, n_draws = cc$M_post,
                          mesh = mesh, cfg = cc)
    feat   <- spatial_residualise(dat$F_raw, dat$coords, backend = "spde",
                                  n_draws = cc$M_post, mesh = mesh, cfg = cc)
    Pi <- pi_obj$pi_draws
    has_fd <- !is.null(feat$draws)
    if (!has_fd) stop("Feature posterior draws absent: full would be plug-in.",
                      call. = FALSE)
    M  <- min(ncol(Pi), ncol(feat$draws[[1]]))
    Pi <- Pi[, seq_len(M), drop = FALSE]
    chk_m <- unique(as.integer(round(seq(1, M, length.out = 10L))))

    ## ---- null outcomes: one fitted fair null per rank, CRN seeds ----------
    refs <- lapply(ranks, function(rk)
      prepare_reference("restricted_spatial", O = dat$O, F_resid = feat$F_resid,
                        coords = dat$coords, spatial_rank = rk))
    Ostar <- cbind(as.numeric(dat$O),
                   do.call(cbind, lapply(refs, function(rf)
                     condref_resample(dat$O, rf, seed_ref, B))))
    col_of <- function(k) 1L + (k - 1L) * B + seq_len(B)       # rank index k

    finish <- function(v, Tm) {
      Tdec <- apply(Tm, 2L, bfair_decision_statistic, q_tail = cc$q_tail)
      for (k in seq_along(ranks))
        rows[[length(rows) + 1L]] <<- row(v, ranks[k], Tdec[1L],
                                          Tdec[col_of(k)],
                                          condref_ref_info(refs[[k]]))
    }

    if ("plugin" %in% feas) {
      pg_pl <- bfair_peer_graph(feat$F_resid, k = cc$k_peers,
                                h_quantile = cc$h_quantile)
      Tm <- condref_T_plugin(Ostar, Pi, pg_pl, cc$eta)
      for (m in chk_m) condref_assert_T(Tm[m, 1L], dat$O, Pi[, m], pg_pl, cc$eta,
                                        sprintf("plugin draw %d", m))
      finish("plugin", Tm); rm(Tm)
    }
    if ("full" %in% feas) {
      Tm <- matrix(NA_real_, M, ncol(Ostar))
      for (m in seq_len(M)) {
        Ftm <- do.call(cbind, lapply(feat$draws, function(Dm) Dm[, m]))
        pg  <- bfair_peer_graph(Ftm, k = cc$k_peers, h_quantile = cc$h_quantile)
        Tm[m, ] <- condref_T_cols(Ostar, Pi[, m], pg, cc$eta)
        if (m %in% chk_m) condref_assert_T(Tm[m, 1L], dat$O, Pi[, m], pg, cc$eta,
                                           sprintf("full draw %d", m))
      }
      finish("full", Tm); rm(Tm)
    }
  }

  out <- do.call(rbind, rows)
  out$replicate_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}

# --- Regression checks against the archived C1 and C3 runs ---
condref_check <- function(rows, p1_path, p2_path, stop_on_fail = TRUE,
                          tol = 1e-10) {
  bad <- 0L
  or <- rows[rows$variant == "oracle", , drop = FALSE]
  if (!nrow(or)) { msg("    checks: no oracle rows."); return(invisible(NA)) }
  p1 <- if (file.exists(p1_path)) utils::read.csv(p1_path, stringsAsFactors = FALSE) else NULL
  p2 <- if (file.exists(p2_path)) utils::read.csv(p2_path, stringsAsFactors = FALSE) else NULL

  if (any(or$cell == "B16")) {
    if (is.null(p1)) msg("    !! %s not found: B16 checks skipped.", p1_path) else {
      p4 <- p1[p1$scenario == "P4_unfair_spatial_outcome", , drop = FALSE]
      x  <- or[or$cell == "B16", ]
      t1 <- p4[!duplicated(p4$replication), c("replication", "T_dir")]
      m  <- merge(x[!duplicated(x$replication), c("replication", "T_dec_obs")], t1)
      d  <- abs(m$T_dec_obs - m$T_dir); nb <- sum(d > tol); bad <- bad + nb
      msg("    B16 oracle T_dec vs P4 T_dir     : %d reps, max diff %.2e, %d mismatches",
          nrow(m), if (nrow(m)) max(d) else NA, nb)
      rs <- p4[p4$reference == "restricted_spatial", c("replication", "spatial_rank", "p_value")]
      x2 <- x[x$rank %in% unique(rs$spatial_rank) & x$B_boot == 499L,
              c("replication", "rank", "p_value")]
      m2 <- merge(x2, rs, by.x = c("replication", "rank"),
                  by.y = c("replication", "spatial_rank"))
      if (nrow(m2)) {
        d2 <- abs(m2$p_value.x - m2$p_value.y); nb2 <- sum(d2 > 1e-12); bad <- bad + nb2
        msg("    B16 oracle p vs P4 restr_spatial : %d reps, %d mismatches",
            nrow(m2), nb2)
      } else msg("    B16 oracle p vs P4: no rank/B overlap (needs rank 2, B = 499).")
    }
  }
  for (cl in intersect(c("B1", "B3"), unique(or$cell))) {
    lab <- c(B1 = "B1_fair_spatial", B3 = "B3_fair_spatial_outcome")[[cl]]
    if (is.null(p2)) { msg("    !! %s not found: %s check skipped.", p2_path, cl); next }
    q <- p2[p2$scenario == lab & p2$variant == "oracle" &
              p2$stage == "evaluate", c("replication", "T_dec")]
    x <- or[or$cell == cl, c("replication", "T_dec_obs")]
    x <- x[!duplicated(x$replication), ]
    m <- merge(x, q)
    d <- abs(m$T_dec_obs - m$T_dec); nb <- sum(d > tol); bad <- bad + nb
    msg("    %s oracle T_dec vs C3            : %d reps, max diff %.2e, %d mismatches",
        cl, nrow(m), if (nrow(m)) max(d) else NA, nb)
  }
  if (bad && stop_on_fail)
    stop("Regression check failed: these are not the C1/C3 data sets, or the ",
         "reference machinery differs from Part I. Do not run the full stage.",
         call. = FALSE)
  invisible(bad == 0L)
}

#' Diagnostic only: feasible T_dec here vs the T_dec recorded by C3 / B16 on the
#' same data. INLA posterior sampling may not be bit-reproducible, so this is
#' reported, never enforced.
condref_feasible_agreement <- function(rows, p2_path, b16_path) {
  src <- list()
  if (file.exists(p2_path)) {
    p2 <- utils::read.csv(p2_path, stringsAsFactors = FALSE)
    p2 <- p2[p2$stage == "evaluate" & p2$variant %in% c("plugin", "full"), ]
    p2$cell <- c(B1_fair_spatial = "B1", B3_fair_spatial_outcome = "B3")[p2$scenario]
    src[[1]] <- p2[!is.na(p2$cell), c("cell", "replication", "variant", "T_dec")]
  }
  if (file.exists(b16_path)) {
    b <- utils::read.csv(b16_path, stringsAsFactors = FALSE)
    b <- b[b$variant %in% c("plugin", "full"), ]
    b$cell <- "B16"
    src[[2]] <- b[, c("cell", "replication", "variant", "T_dec")]
  }
  if (!length(src)) return(NULL)
  s <- do.call(rbind, src)
  x <- rows[rows$variant %in% c("plugin", "full"),
            c("cell", "replication", "variant", "T_dec_obs")]
  x <- x[!duplicated(x[, c("cell", "replication", "variant")]), ]
  m <- merge(x, s)
  if (!nrow(m)) return(NULL)
  do.call(rbind, lapply(split(m, list(m$cell, m$variant), drop = TRUE), function(z)
    data.frame(cell = z$cell[1], variant = z$variant[1], n = nrow(z),
               max_abs_diff = max(abs(z$T_dec_obs - z$T_dec)),
               cor = if (nrow(z) > 2) stats::cor(z$T_dec_obs, z$T_dec) else NA_real_,
               stringsAsFactors = FALSE)))
}

# --- Summaries and paired tests ---
condref_summary <- function(rows) {
  key <- interaction(rows$cell, rows$variant, rows$rank, drop = TRUE)
  out <- do.call(rbind, lapply(split(rows, key), function(x) {
    B <- sum(is.finite(x$reject)); k <- sum(x$reject, na.rm = TRUE)
    ci <- wilson_ci(k, B)
    kf <- sum(x$reject_fixed, na.rm = TRUE); Bf <- sum(is.finite(x$reject_fixed))
    data.frame(cell = x$cell[1], variant = x$variant[1], rank = x$rank[1],
               B_rep = B, B_boot = x$B_boot[1], n_reject = k, reject_rate = k / B,
               ci_lo = ci[["lower"]], ci_hi = ci[["upper"]],
               reject_rate_tauhat = mean(x$reject_tauhat, na.rm = TRUE),
               reject_rate_fixed = if (Bf) kf / Bf else NA_real_,
               mean_T_dec_obs = mean(x$T_dec_obs), mean_null_mean = mean(x$null_mean),
               mean_null_sd = mean(x$null_sd), sd_null_mean = stats::sd(x$null_mean),
               mean_p = mean(x$p_value),
               glm_nonconverged = sum(x$glm_converged == 0, na.rm = TRUE),
               reps_with_clipping = sum(x$n_clipped > 0, na.rm = TRUE),
               mean_replicate_sec = mean(x$replicate_sec, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  ord <- order(match(out$cell, c("B1", "B3", "B16")),
               match(out$variant, CONDREF_VARIANTS), out$rank)
  out[ord, , drop = FALSE]
}

condref_paired <- function(rows, p1_path) {
  out <- list()
  add <- function(a, b, la, lb, ctx) out[[length(out) + 1L]] <<-
    b16_mcnemar(a, b, la, lb, ctx)
  wide <- function(x, col) {
    x$key <- paste(x$variant, x$rank, sep = "_r")
    w <- stats::reshape(x[, c("replication", "key", col)], idvar = "replication",
                        timevar = "key", direction = "wide")
    names(w) <- sub(paste0("^", col, "[.]"), "", names(w)); w
  }
  for (cl in unique(rows$cell)) {
    x <- rows[rows$cell == cl, ]
    w <- wide(x, "reject"); wf <- wide(x, "reject_fixed")
    rk <- sort(unique(x$rank)); vs <- intersect(CONDREF_VARIANTS, unique(x$variant))
    for (r in rk) {
      k <- function(v) paste0(v, "_r", r)
      for (v in vs)
        add(w[[k(v)]], wf[[k(v)]], sprintf("%s %s cond r=%d", cl, v, r),
            sprintf("%s %s fixed tau", cl, v), "conditional vs transported threshold")
      if (all(c("oracle", "plugin") %in% vs))
        add(w[[k("oracle")]], w[[k("plugin")]], sprintf("%s oracle r=%d", cl, r),
            sprintf("%s plugin r=%d", cl, r), "oracle vs plugin, conditional")
      if (all(c("full", "plugin") %in% vs))
        add(w[[k("full")]], w[[k("plugin")]], sprintf("%s full r=%d", cl, r),
            sprintf("%s plugin r=%d", cl, r), "full vs plugin, conditional")
    }
    if (length(rk) >= 2L) for (v in vs)
      add(w[[paste0(v, "_r", rk[1])]], w[[paste0(v, "_r", rk[2])]],
          sprintf("%s %s r=%d", cl, v, rk[1]), sprintf("%s %s r=%d", cl, v, rk[2]),
          "rank contrast")
    if (cl == "B16" && file.exists(p1_path)) {
      p1 <- utils::read.csv(p1_path, stringsAsFactors = FALSE)
      p4 <- p1[p1$scenario == "P4_unfair_spatial_outcome" &
                 p1$reference == "restricted_spatial", c("replication", "reject")]
      names(p4)[2] <- "p4"
      m <- merge(p4, w, by = "replication")
      for (v in intersect(c("plugin", "full"), vs)) for (r in rk) {
        col <- paste0(v, "_r", r)
        add(m$p4, m[[col]], "P4 restricted_spatial (r=2)",
            sprintf("B16 %s cond r=%d", v, r), "P4 vs B16 conditional, same data")
      }
    }
  }
  do.call(rbind, out)
}

# --- Driver ---
run_condref <- function(cfg = CFG, cells = c("B3", "B16"), rep_ids = 1:500,
                        ranks = c(2L, 3L), B = 499L, variants = CONDREF_VARIANTS,
                        out_root = "output_confirm",
                        tau_path = file.path(out_root, "part2_bayes", "tau_calibration.csv"),
                        p1_path  = file.path(out_root, "part1_oracle", "replications_with_rules.csv"),
                        p2_path  = file.path(out_root, "part2_bayes", "replications.csv"),
                        b16_path = file.path(out_root, "b16_matched", "replications_B16.csv"),
                        check_only = FALSE, n_check = 10L, pilot = TRUE) {
  assert_bfair_core()
  cc <- confirm_cfg(cfg, out_root)
  dir_out <- file.path(out_root, "condref")
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  t_start <- Sys.time()
  if (!identical(BFAIR_CODE_VERSION, "2026-08-24e"))
    stop("Run under code version 2026-08-24e; got ", BFAIR_CODE_VERSION, call. = FALSE)
  if (!("merit_curv" %in% names(formals(simulate_bfair_data))))
    stop("02_dgp.R lacks merit_curv: not the generator run_one_part2() calls.",
         call. = FALSE)
  variants <- intersect(CONDREF_VARIANTS, variants)
  ranks <- as.integer(ranks)
  if (any(ranks < 2L)) stop("ranks must be >= 2.", call. = FALSE)

  taus <- b16_load_tau(tau_path)
  scs  <- condref_cells(cc, cells)

  msg("###############################################################")
  msg("#  Design-conditional reference for the feasible layer (%s)",
      BFAIR_CONDREF_VERSION)
  msg("#  cells %s | reps %d..%d | ranks {%s} | B = %d | M_post = %d | cores %d",
      paste(names(scs), collapse = ","), min(rep_ids), max(rep_ids),
      paste(ranks, collapse = ","), B, cc$M_post, cc$n_cores)
  msg("#  variants: %s", paste(variants, collapse = ", "))
  msg("###############################################################")

  ## ---- check: oracle branch only, no INLA ---------------------------------
  ids_chk <- head(rep_ids, n_check)
  msg("    check: oracle branch on %d replicate(s) per cell", length(ids_chk))
  t_chk <- Sys.time()
  chk <- do.call(rbind, lapply(scs, function(sc) do.call(rbind, lapply(ids_chk,
           function(r) condref_one(sc, r, cc, ranks, B, "oracle", taus)))))
  condref_check(chk, p1_path, p2_path, stop_on_fail = TRUE)
  msg("    check passed (%.1f s)", as.numeric(difftime(Sys.time(), t_chk, units = "secs")))
  if (check_only) {
    print(condref_summary(chk)[, c("cell", "variant", "rank", "B_rep",
                                   "reject_rate", "reject_rate_fixed")], row.names = FALSE)
    msg("=== check-only complete; nothing written ===")
    return(invisible(chk))
  }
  if (any(c("plugin", "full") %in% variants) && !HAS_INLA)
    stop("INLA is required for plugin/full.", call. = FALSE)

  ## ---- pilot: one replicate through everything, serial, timed -------------
  if (pilot) {
    tp <- Sys.time()
    pil <- condref_one(scs[[1]], rep_ids[1], cc, ranks, B, variants, taus)
    sec <- as.numeric(difftime(Sys.time(), tp, units = "secs"))
    msg("    pilot (%s rep %d): %.0f s; projected wall time %.0f min on %d cores",
        names(scs)[1], rep_ids[1], sec,
        sec * length(rep_ids) * length(scs) / max(1L, cc$n_cores) / 60, cc$n_cores)
    print(pil[, c("variant", "rank", "T_dec_obs", "p_value", "reject",
                  "reject_fixed")], row.names = FALSE)
  }

  ## ---- full run, cell by cell ---------------------------------------------
  tag <- sprintf("_%03d-%03d", min(rep_ids), max(rep_ids))
  all_rows <- list(); n_fail <- 0L
  for (nm in names(scs)) {
    sc <- scs[[nm]]
    res <- run_replicates(length(rep_ids),
                          function(k) condref_one(sc, rep_ids[k], cc, ranks, B,
                                                  variants, taus),
                          n_cores = cc$n_cores, label = paste0("condref ", nm))
    report_failures(res, nm)
    confirm_log_failures(res, "condref", sc$scenario, "-",
                         file.path(dir_out, "failures.csv"))
    n_fail <- n_fail + res$n_fail
    if (!is.null(res$rows)) {
      all_rows[[nm]] <- res$rows
      write.csv(res$rows, file.path(dir_out, paste0("replications_condref_", nm,
                                                    tag, ".csv")), row.names = FALSE)
    }
    msg("    %s done: %d ok, %d failed (%.1f min elapsed)", nm, res$n_ok,
        res$n_fail, as.numeric(difftime(Sys.time(), t_start, units = "mins")))
  }
  rows <- do.call(rbind, all_rows)
  stop_if_no_replications(rows, "condref")
  condref_check(rows, p1_path, p2_path, stop_on_fail = FALSE)
  condref_finalise(rows, dir_out, p1_path, p2_path, b16_path)

  writeLines(c(
    sprintf("Design-conditional reference  %s", BFAIR_CONDREF_VERSION),
    sprintf("finished      : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("elapsed (min) : %.1f", as.numeric(difftime(Sys.time(), t_start, units = "mins"))),
    sprintf("code version  : %s", BFAIR_CODE_VERSION),
    sprintf("cells         : %s", paste(names(scs), collapse = ", ")),
    sprintf("replicates    : %d..%d per cell (failed %d)", min(rep_ids), max(rep_ids), n_fail),
    sprintf("ranks         : %s", paste(ranks, collapse = ", ")),
    sprintf("B (bootstrap) : %d", B),
    sprintf("M_post        : %d", cc$M_post),
    sprintf("INLA threads  : %s", if (HAS_INLA) format(INLA::inla.getOption("num.threads")) else NA),
    sprintf("tau (fixed)   : %s", paste(sprintf("%s=%.10f", names(taus$tau), taus$tau), collapse = ", ")),
    "decision      : reject = 1{ p <= alpha }, p = (1 + #{T_dec* >= T_dec}) / (B + 1)",
    "", "--- sessionInfo() ---", utils::capture.output(utils::sessionInfo())),
    file.path(dir_out, paste0("condref_manifest", tag, ".txt")))
  msg("=== CONDREF COMPLETE -> %s (%.1f min) ===", dir_out,
      as.numeric(difftime(Sys.time(), t_start, units = "mins")))
  invisible(rows)
}

condref_finalise <- function(rows, dir_out, p1_path, p2_path, b16_path) {
  dup <- duplicated(rows[, c("cell", "replication", "variant", "rank")])
  if (any(dup)) stop("Duplicate (cell, replication, variant, rank) rows: ",
                     "chunks overlap.", call. = FALSE)
  summ <- condref_summary(rows)
  pair <- condref_paired(rows, p1_path)
  agr  <- condref_feasible_agreement(rows, p2_path, b16_path)
  write.csv(rows, file.path(dir_out, "replications_condref.csv"), row.names = FALSE)
  write.csv(summ, file.path(dir_out, "summary_condref.csv"), row.names = FALSE)
  write.csv(pair, file.path(dir_out, "paired_condref.csv"), row.names = FALSE)
  if (!is.null(agr))
    write.csv(agr, file.path(dir_out, "agreement_with_C3_B16.csv"), row.names = FALSE)
  print(summ[, c("cell", "variant", "rank", "B_rep", "reject_rate", "ci_lo",
                 "ci_hi", "reject_rate_fixed")], row.names = FALSE, digits = 3)
  if (!is.null(agr)) print(agr, row.names = FALSE, digits = 3)
  invisible(list(summary = summ, paired = pair, agreement = agr))
}

#' Bind every chunk in output_confirm/condref/ and rebuild the tables. No INLA.
condref_combine <- function(out_root = "output_confirm",
                            p1_path  = file.path(out_root, "part1_oracle", "replications_with_rules.csv"),
                            p2_path  = file.path(out_root, "part2_bayes", "replications.csv"),
                            b16_path = file.path(out_root, "b16_matched", "replications_B16.csv")) {
  dir_out <- file.path(out_root, "condref")
  fs <- list.files(dir_out, pattern = "^replications_condref_B[0-9]+_[0-9]+-[0-9]+[.]csv$",
                   full.names = TRUE)
  if (!length(fs)) stop("No replications_condref_<cell>_*.csv chunks in ", dir_out,
                        call. = FALSE)
  msg("    combining %d chunk(s): %s", length(fs), paste(basename(fs), collapse = ", "))
  rows <- do.call(rbind, lapply(fs, utils::read.csv, stringsAsFactors = FALSE))
  condref_check(rows, p1_path, p2_path, stop_on_fail = FALSE)
  condref_finalise(rows, dir_out, p1_path, p2_path, b16_path)
}
