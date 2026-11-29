# R/03_fair_world.R
# Step 2: the declared fair world, fitted without pi,
#     logit p0_i = g(f_i) + gamma_0 + B_r(s_i)' zeta_r,
# g cross-fitted boosted trees, B_r the r x r lattice basis (r = NULL gives
# the merit-only fair world), fitted by backfitting.

.gbm_fit_predict <- function(Xtr, ytr, off_tr, Xte, cfg, seed) {
  set.seed(seed)
  dtr <- data.frame(y = ytr, Xtr, off = off_tr, check.names = TRUE)
  fit <- gbm::gbm(y ~ . - off + offset(off), data = dtr,
                  distribution = "bernoulli",
                  n.trees = cfg$gbm_trees, interaction.depth = cfg$gbm_depth,
                  shrinkage = cfg$gbm_shrink, n.minobsinnode = cfg$gbm_minobs,
                  bag.fraction = cfg$gbm_bag, keep.data = FALSE, verbose = FALSE)
  dte <- data.frame(Xte, off = 0, check.names = TRUE)
  # predict.gbm returns the link WITHOUT the offset; this is g(f) (incl. its
  # own intercept initF).
  as.numeric(suppressWarnings(gbm::predict.gbm(fit, newdata = dte,
                                               n.trees = cfg$gbm_trees, type = "link")))
}

fit_fair_world <- function(O, F, coords, r = NULL, cfg,
                           flexible = TRUE, seed = cfg$seed, extra = NULL) {
  # 'extra': further covariates the declaration treats as legitimate (e.g.
  # lender indicators); they enter the flexible component g with the merit
  # features. Never the protected context or a proxy for it.
  if (!is.null(extra)) F <- cbind(F, extra)
  n <- length(O)
  SB <- if (!is.null(r)) make_spatial_basis(coords, n_axis = r) else NULL
  n_basis <- if (is.null(SB)) 0L else ncol(SB)
  Fd <- as.data.frame(F)

  if (!flexible) {
    df <- data.frame(O = O, Fd)
    if (n_basis) df <- cbind(df, as.data.frame(SB))
    fit <- suppressWarnings(stats::glm(O ~ ., data = df, family = stats::binomial()))
    eta <- stats::predict(fit, type = "link")
    converged <- isTRUE(fit$converged)
  } else {
    set.seed(seed)
    folds <- sample(rep(seq_len(cfg$fw_folds), length.out = n))
    s <- rep(0, n)                                   # spatial offset
    g <- rep(0, n)
    sweeps <- if (n_basis) cfg$fw_backfit else 1L
    converged <- TRUE
    for (it in seq_len(sweeps)) {
      for (f in seq_len(cfg$fw_folds)) {
        te <- folds == f
        g[te] <- .gbm_fit_predict(Fd[!te, , drop = FALSE], O[!te], s[!te],
                                  Fd[te, , drop = FALSE], cfg,
                                  seed = seed + 1000L * it + f)
      }
      if (n_basis) {
        sp <- suppressWarnings(stats::glm(O ~ SB, family = stats::binomial(),
                                          offset = g))
        converged <- isTRUE(sp$converged)
        s <- as.numeric(stats::predict(sp, type = "link")) - g
      }
    }
    eta <- g + s
  }
  p <- inv_logit(eta)
  eps <- 1 / (4 * n)
  n_clipped <- sum(p < eps | p > 1 - eps)
  p <- pmin(pmax(p, eps), 1 - eps)
  list(p0 = p, r = if (is.null(r)) NA_integer_ else as.integer(r),
       n_basis = n_basis, flexible = flexible, n_clipped = n_clipped,
       converged = converged,
       deviance = -2 * sum(O * log(p) + (1 - O) * log(1 - p)),
       brier = mean((O - p)^2))
}

#' Fit check of a fair world on the peer graph: weighted proportion of discordant
#' comparable pairs, observed and expected under independent Bernoulli(p0)
#' outcomes.
discordance_check <- function(O, p0, pg) {
  i <- pg$i; j <- pg$j; w <- pg$w / sum(pg$w)
  c(observed = sum(w * (O[i] != O[j])),
    expected = sum(w * (p0[i] * (1 - p0[j]) + p0[j] * (1 - p0[i]))))
}

#' Declared worlds for one outcome: merit-only and the r-frontier, all flexible,
#' plus the linear merit-only world as a diagnostic.
fit_worlds <- function(O, F, coords, cfg, extra_worlds = list()) {
  worlds <- list()
  worlds[["merit-only"]] <- fit_fair_world(O, F, coords, NULL, cfg)
  for (r in cfg$ranks)
    worlds[[sprintf("spatial r=%d", r)]] <- fit_fair_world(O, F, coords, r, cfg)
  for (nm in names(extra_worlds))
    worlds[[nm]] <- fit_fair_world(O, F, coords, cfg$rank_primary, cfg,
                                   extra = extra_worlds[[nm]])
  if (isTRUE(cfg$include_linear_world))
    worlds[["linear merit-only (diagnostic)"]] <-
      fit_fair_world(O, F, coords, NULL, cfg, flexible = FALSE)
  worlds
}
