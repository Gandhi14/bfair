# R/06_multinomial.R
# Multinomial protected context (K = 4 categories) by SPDE-INLA and max-T
# calibration over the Black and Hispanic directional functionals.

MN_GROUPS <- list(
  Black    = c("BLACK"),
  Hispanic = c("WHITE HISPANIC", "BLACK HISPANIC"),
  Other    = c("ASIAN / PACIFIC ISLANDER", "MIDDLE EASTERN/SOUTHWEST ASIAN",
               "AMERICAN INDIAN/ALASKAN NATIVE", "AMERICAN INDIAN/ALASKAN N"),
  White    = c("WHITE"))                     # last = reference category

categorise_race <- function(race, groups = MN_GROUPS) {
  race <- toupper(trimws(race))
  out <- rep(NA_character_, length(race))
  for (g in names(groups)) out[race %in% groups[[g]]] <- g
  if (anyNA(out))
    stop("Unmapped race categories: ", paste(unique(race[is.na(out)]), collapse = ", "),
         call. = FALSE)
  factor(out, levels = names(groups))
}

#' Multinomial SPDE context by INLA. Returns posterior draws of pi_k at the stops
#' for the categories in `keep` (n x M each) and posterior means for all.
fit_context_multinomial_inla <- function(Acat, coords, cfg, keep, M = cfg$M_post,
                                         seed = cfg$seed) {
  stopifnot(HAS_INLA, is.factor(Acat))
  t0 <- Sys.time()
  lev <- levels(Acat); K <- length(lev); nk <- K - 1L; n <- length(Acat)
  mesh <- make_mesh_km(coords, cfg)
  spde <- INLA::inla.spde2.pcmatern(mesh, prior.range = cfg$prior_range,
                                    prior.sigma = cfg$prior_sigma)
  Aobs <- INLA::inla.spde.make.A(mesh, loc = coords)

  ## ---- long format: one row per (stop i, category k) -----------------------
  ii <- rep(seq_len(n), times = K)
  kk <- rep(seq_len(K), each = n)
  y  <- as.numeric(as.integer(Acat)[ii] == kk)
  ## field of category k (k < K) is replicate k; reference rows get a zero row
  Along <- INLA::inla.spde.make.A(mesh, loc = coords[ii, , drop = FALSE],
                                  repl = pmin(kk, nk), n.repl = nk)
  Along <- Matrix::Diagonal(x = as.numeric(kk < K)) %*% Along
  fidx <- INLA::inla.spde.make.index("field", n.spde = spde$n.spde, n.repl = nk)
  X <- vapply(seq_len(nk), function(k) as.numeric(kk == k), numeric(n * K))
  colnames(X) <- paste0("b", seq_len(nk))
  stk <- INLA::inla.stack(
    data = list(y = y), A = list(Along, 1),
    effects = list(fidx, c(list(obs = ii), as.list(as.data.frame(X)))), tag = "est")
  form <- stats::as.formula(paste(
    "y ~ -1 +", paste(colnames(X), collapse = " + "),
    "+ f(obs, model = 'iid', hyper = list(prec = list(initial = -10, fixed = TRUE)))",
    "+ f(field, model = spde, replicate = field.repl)"))
  msg("Step 3 (multinomial): %d categories, %d Poisson rows, mesh %d nodes",
      K, n * K, mesh$n)
  fit <- INLA::inla(form, family = "poisson",
                    data = INLA::inla.stack.data(stk, spde = spde),
                    control.predictor = list(A = INLA::inla.stack.A(stk), compute = FALSE),
                    control.compute = list(config = TRUE),
                    control.inla = list(int.strategy = "eb"),
                    num.threads = cfg$inla_threads, verbose = FALSE)

  ## ---- posterior draws of (beta_k, u_k) -------------------------------------
  sel <- c(setNames(as.list(rep(1, nk)), colnames(X)),
           list(field = seq_len(spde$n.spde * nk)))
  smp <- INLA::inla.posterior.sample(n = M, result = fit, selection = sel,
                                     seed = seed, num.threads = cfg$inla_threads,
                                     verbose = FALSE)
  rn  <- rownames(smp[[1]]$latent)
  lat <- vapply(smp, function(s) s$latent[, 1], numeric(length(rn)))
  rm(smp); gc(verbose = FALSE)
  i_f <- grep("^field:", rn)
  i_f <- i_f[order(as.integer(sub("^field:", "", rn[i_f])))]
  if (length(i_f) != spde$n.spde * nk)
    stop("Unexpected number of field coordinates in the posterior sample.", call. = FALSE)

  ## ---- softmax, one category at a time (memory: n x M per stored matrix) ----
  S <- matrix(1, n, M)                       # exp(0) for the reference category
  E <- list()
  for (k in seq_len(nk)) {
    b <- lat[rn == paste0("b", k, ":1"), ]
    if (length(b) != M) stop("Intercept b", k, " not found in the sample.", call. = FALSE)
    blk <- i_f[((k - 1L) * spde$n.spde + 1L):(k * spde$n.spde)]
    Ek <- exp(pmin(as.matrix(Aobs %*% lat[blk, , drop = FALSE]) +
                     rep(b, each = n), 30))
    S <- S + Ek
    E[[lev[k]]] <- Ek
  }
  E[[lev[K]]] <- matrix(1, n, M)
  Pi <- list(); pi_mean <- list()
  for (g in lev) {
    P <- E[[g]] / S
    pi_mean[[g]] <- rowMeans(P)
    if (g %in% keep) Pi[[g]] <- P
  }
  rm(E, S); gc(verbose = FALSE)
  hyp <- fit$summary.hyperpar
  out <- list(Pi = Pi, pi_mean = pi_mean, method = "multinomial SPDE-INLA (Poisson trick)",
              range_km = hyp["Range for field", "mean"],
              sd_logit = hyp["Stdev for field", "mean"],
              intercepts = fit$summary.fixed[, c("mean", "0.025quant", "0.975quant")],
              secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  msg("Step 3 (multinomial): range %.2f km, sd %.2f; %.0f s", out$range_km,
      out$sd_logit, out$secs)
  out
}

#' TEST-ONLY stand-in: leave-one-out k-NN category shares with Dirichlet draws.
fit_context_multinomial_standin <- function(Acat, coords, cfg, keep, M = cfg$M_post,
                                            K_nn = 50L, seed = cfg$seed) {
  set.seed(seed)
  lev <- levels(Acat); n <- length(Acat)
  nn <- FNN::get.knn(coords, k = K_nn)$nn.index
  cnt <- sapply(lev, function(g) rowSums(matrix(Acat[nn] == g, nrow = n))) + 0.5
  G <- lapply(lev, function(g) matrix(stats::rgamma(n * M, shape = cnt[, g]), n, M))
  S <- Reduce(`+`, G)
  Pi <- list(); pi_mean <- list()
  for (j in seq_along(lev)) {
    pi_mean[[lev[j]]] <- cnt[, j] / rowSums(cnt)
    if (lev[j] %in% keep) Pi[[lev[j]]] <- G[[j]] / S
  }
  msg("Step 3 (multinomial): k-NN Dirichlet STAND-IN. Not for reporting.")
  list(Pi = Pi, pi_mean = pi_mean, method = "kNN Dirichlet stand-in (TEST ONLY)",
       range_km = NA, sd_logit = NA, intercepts = NULL, secs = 0)
}

#' Steps 4-5 for several protected contexts at once, on common resamples.
audit_outcome_multi <- function(O, F, coords, ctx, pg, cfg, label, U, tested) {
  t0 <- Sys.time()
  B <- ncol(U)
  post <- list(); Tdec_obs <- c()
  for (g in tested) {
    Td <- as.numeric(tdir_matrix(matrix(O, ncol = 1), ctx$Pi[[g]], pg, cfg))
    Ts <- tsym_draws(O, ctx$Pi[[g]], pg)
    Tdec_obs[g] <- bfair_decision_statistic(Td, cfg$q_tail)
    post[[g]] <- data.frame(outcome = label, group = g, T_dir_mean = mean(Td),
                            T_dir_lo = unname(stats::quantile(Td, .025)),
                            T_dir_hi = unname(stats::quantile(Td, .975)),
                            T_dec = Tdec_obs[g], directional_share = mean(Td) / mean(Ts),
                            pi_q05 = unname(stats::quantile(ctx$pi_mean[[g]], .05)),
                            pi_q50 = unname(stats::median(ctx$pi_mean[[g]])),
                            pi_q95 = unname(stats::quantile(ctx$pi_mean[[g]], .95)))
  }
  worlds <- fit_worlds(O, F, coords, cfg)
  rows <- list(); nulls <- list()
  for (wn in names(worlds)) {
    fw <- worlds[[wn]]
    Ostar <- (U < fw$p0) * 1
    N <- t(vapply(tested, function(g)
      apply(tdir_matrix(Ostar, ctx$Pi[[g]], pg, cfg), 2L, bfair_decision_statistic,
            q_tail = cfg$q_tail), numeric(B)))
    rownames(N) <- tested
    mu <- rowMeans(N); sdv <- apply(N, 1L, stats::sd)
    Z  <- (N - mu) / sdv
    zo <- (Tdec_obs[tested] - mu) / sdv
    maxZ <- apply(Z, 2L, max)
    dc <- discordance_check(O, fw$p0, pg)
    for (g in tested) {
      rows[[paste(wn, g)]] <- data.frame(
        outcome = label, world = wn, r = fw$r, flexible = fw$flexible, group = g, B = B,
        T_dec = unname(Tdec_obs[g]), benchmark = unname(mu[g]), sd = unname(sdv[g]),
        threshold = unname(stats::quantile(N[g, ], 1 - cfg$alpha)),
        z = unname(zo[g]),
        p_marginal = perm_pval(N[g, ], Tdec_obs[g], "upper"),
        p_maxT = (1 + sum(maxZ >= zo[g])) / (B + 1),
        p_family = (1 + sum(maxZ >= max(zo))) / (B + 1),
        disc_observed = unname(dc["observed"]), disc_expected = unname(dc["expected"]))
      msg("  %-8s %-30s %-9s T_dec %.5f bench %.5f z %+5.2f p %.3f p(maxT) %.3f",
          label, wn, g, Tdec_obs[g], mu[g], zo[g], rows[[paste(wn, g)]]$p_marginal,
          rows[[paste(wn, g)]]$p_maxT)
    }
    nulls[[wn]] <- N
  }
  list(posterior = do.call(rbind, post), calibration = do.call(rbind, rows),
       nulls = nulls, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

fig_multinomial_frontier <- function(cal, cfg, file) {
  d <- cal[cal$flexible, ]
  d$world <- factor(ifelse(is.na(d$r), "merit-only", paste0("r=", d$r)),
                    levels = c("merit-only", paste0("r=", cfg$ranks)))
  p <- ggplot(d, aes(world, p_maxT, colour = group, group = group)) +
    geom_hline(yintercept = cfg$alpha, linetype = "dashed") +
    geom_line() + geom_point(size = 2) +
    scale_y_log10(limits = c(1 / (max(d$B) + 1), 1)) +
    facet_wrap(~ outcome) +
    labs(x = "declared fair world", y = "max-T adjusted p (log scale)",
         colour = "protected context",
         title = "Which group's context the disparity tracks") +
    theme_bfair()
  ggsave(file, p, width = 7, height = 3.8)
}

latex_multinomial <- function(cal, post, cfg, info, file) {
  prim <- cfg$rank_primary
  fmt <- function(x, d = 4) formatC(x, format = "f", digits = d)
  worlds <- c(NA, cfg$ranks)
  wl <- function(r) if (is.na(r)) "merit-only" else sprintf("$r=%d$", r)
  lines <- c(sprintf("%% B-Fair SQF multinomial audit %s", APP_VERSION),
    "\\begin{table}[ht]", "\\centering", "\\small",
    "\\begin{tabular}{llcccccc}", "\\hline",
    "Outcome & Context & $\\Tdec$ & \\multicolumn{5}{c}{max-$T$ adjusted $\\pcond$}\\\\",
    paste0(" & & & ", paste(vapply(worlds, wl, ""), collapse = " & "), "\\\\"), "\\hline")
  for (o in unique(cal$outcome)) for (g in unique(cal$group)) {
    x <- cal[cal$outcome == o & cal$group == g & cal$flexible, ]
    ps <- vapply(worlds, function(r) {
      y <- if (is.na(r)) x[is.na(x$r), ] else x[!is.na(x$r) & x$r == r, ]
      if (!nrow(y)) "--" else { v <- fmt(y$p_maxT, 3); if (!is.na(r) && r == prim) paste0("\\textbf{", v, "}") else v }
    }, "")
    lines <- c(lines, sprintf("%s & %s & %s & %s\\\\", o, g, fmt(x$T_dec[1]), paste(ps, collapse = " & ")))
  }
  lines <- c(lines, "\\hline", "\\end{tabular}",
    sprintf("\\caption{Multinomial protected context: max-$T$ adjusted calibrated $p$-values across the tested contexts ($n=%s$; $M=%d$; $B=%d$; declared operating point in bold).}",
            format(info$n_used, big.mark = ","), cfg$M_post, cfg$B),
    "\\label{tab:sqf-multinomial}", "\\end{table}")
  writeLines(lines, file)
}
