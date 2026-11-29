# R/maps_models.R
# Refits of the audits' nuisance models that keep what the maps need: mesh-
# level draws of the protected-context field, posterior-mean fields of the
# merit-feature models and the coefficients of the fair world's spatial term.
# Same likelihoods, priors, meshes and seeds as the audit pipelines.

#' Protected-context surface by SPDE-INLA, keeping the mesh-level draws.
#' @return mesh, lat_field (mesh nodes x M), b0 (M), Pi at loc (n x M), and the
#'   hyperparameter summaries.
maps_fit_context <- function(y, Ntrials, loc, mesh, cfg, M = cfg$M_post,
                             seed = cfg$seed) {
  stopifnot(requireNamespace("INLA", quietly = TRUE))
  t0 <- Sys.time()
  loc <- as.matrix(loc); n <- length(y)
  spde <- INLA::inla.spde2.pcmatern(mesh, prior.range = cfg$prior_range,
                                    prior.sigma = cfg$prior_sigma)
  Aobs <- INLA::inla.spde.make.A(mesh, loc = loc)
  stk <- INLA::inla.stack(data = list(y = y), A = list(Aobs, 1),
                          effects = list(list(field = seq_len(spde$n.spde)),
                                         list(intercept = rep(1, n))), tag = "est")
  fit <- INLA::inla(y ~ 0 + intercept + f(field, model = spde),
                    family = "binomial", Ntrials = Ntrials,
                    data = INLA::inla.stack.data(stk),
                    control.predictor = list(A = INLA::inla.stack.A(stk), compute = FALSE),
                    control.compute = list(config = TRUE),
                    control.inla = list(int.strategy = "eb"),
                    num.threads = cfg$inla_threads, verbose = FALSE)
  smp <- INLA::inla.posterior.sample(n = M, result = fit,
            selection = list(intercept = 1, field = seq_len(spde$n.spde)),
            seed = seed, num.threads = cfg$inla_threads, verbose = FALSE)
  rn  <- rownames(smp[[1]]$latent)
  lat <- vapply(smp, function(s) s$latent[, 1], numeric(length(rn)))
  i_b <- which(rn == "intercept:1"); i_f <- grep("^field:", rn)
  i_f <- i_f[order(as.integer(sub("^field:", "", rn[i_f])))]
  if (length(i_b) != 1L || length(i_f) != spde$n.spde)
    stop("Unexpected latent names in inla.posterior.sample().", call. = FALSE)
  lat_field <- lat[i_f, , drop = FALSE]; b0 <- lat[i_b, ]
  rm(smp, lat); gc(verbose = FALSE)
  hyp <- fit$summary.hyperpar
  out <- list(mesh = mesh, lat_field = lat_field, b0 = b0,
              Pi = inv_logit(sweep(as.matrix(Aobs %*% lat_field), 2L, b0, "+")),
              range_km = hyp["Range for field", "mean"],
              sd_logit = hyp["Stdev for field", "mean"],
              field_mean = fit$summary.random$field$mean,
              beta0_mean = fit$summary.fixed["intercept", "mean"],
              secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  msg("maps: context refit, range %.2f km, sd %.2f, %d draws, %.0f s",
      out$range_km, out$sd_logit, M, out$secs)
  out
}

#' Posterior summaries of pi(s) on the lattice points of 'grid' marked inside,
#' from the mesh-level draws: mean, s.d.
context_grid_stats <- function(ctx, grid, keep_q = 200L, block = 50L, Ag = NULL) {
  g <- grid[grid$inside, c("x", "y")]
  if (is.null(Ag)) {               # mesh-to-lattice projection (supplied only by tests)
    stopifnot(requireNamespace("fmesher", quietly = TRUE))
    Ag <- fmesher::fm_basis(ctx$mesh, loc = as.matrix(g))
  }
  M <- ncol(ctx$lat_field)
  kq <- unique(round(seq(1, M, length.out = min(keep_q, M))))
  s1 <- s2 <- numeric(nrow(g)); Q <- matrix(NA_real_, nrow(g), length(kq))
  for (mb in split(seq_len(M), ceiling(seq_len(M) / block))) {
    P <- inv_logit(sweep(as.matrix(Ag %*% ctx$lat_field[, mb, drop = FALSE]), 2L,
                         ctx$b0[mb], "+"))
    s1 <- s1 + rowSums(P); s2 <- s2 + rowSums(P^2)
    hit <- which(kq %in% mb)
    if (length(hit)) Q[, hit] <- P[, match(kq[hit], mb), drop = FALSE]
  }
  mu <- s1 / M
  data.frame(g, pi_mean = mu,
             pi_sd = sqrt(pmax(s2 / M - mu^2, 0) * M / (M - 1)),
             pi_q05 = apply(Q, 1L, stats::quantile, probs = 0.05, names = FALSE),
             pi_q95 = apply(Q, 1L, stats::quantile, probs = 0.95, names = FALSE))
}

#' HMDA Step 1, as residualise_spde(): each continuous feature, standardised,
#' modelled as z_ik = mu_k + xi_k(s_i) + eps_ik on the shared mesh; the
#' residualised feature is z_ik - xi_k_hat(s_i) at the posterior-mean field.
maps_residualise_spde <- function(Fc, coords, cfg, mesh) {
  stopifnot(requireNamespace("INLA", quietly = TRUE))
  spde <- INLA::inla.spde2.pcmatern(mesh, prior.range = cfg$resid_prior_range,
                                    prior.sigma = cfg$resid_prior_sigma)
  Aobs <- INLA::inla.spde.make.A(mesh, loc = coords)
  n <- nrow(Fc); p <- ncol(Fc)
  Z <- R <- matrix(NA_real_, n, p, dimnames = list(NULL, colnames(Fc)))
  xi_mesh <- matrix(NA_real_, mesh$n, p, dimnames = list(NULL, colnames(Fc)))
  info <- list()
  for (k in colnames(Fc)) {
    z <- as.numeric(scale(Fc[, k]))
    stk <- INLA::inla.stack(data = list(y = z), A = list(Aobs, 1),
                            effects = list(list(field = seq_len(spde$n.spde)),
                                           list(intercept = rep(1, n))), tag = "est")
    fit <- INLA::inla(y ~ 0 + intercept + f(field, model = spde), family = "gaussian",
                      data = INLA::inla.stack.data(stk),
                      control.predictor = list(A = INLA::inla.stack.A(stk), compute = FALSE),
                      control.inla = list(int.strategy = "eb"),
                      num.threads = cfg$inla_threads, verbose = FALSE)
    xi_mesh[, k] <- fit$summary.random$field$mean
    xi <- as.numeric(Aobs %*% xi_mesh[, k])
    Z[, k] <- z; R[, k] <- z - xi
    info[[k]] <- c(range_km = fit$summary.hyperpar["Range for field", "mean"],
                   sd_field = fit$summary.hyperpar["Stdev for field", "mean"],
                   share_spatial = stats::var(xi) / stats::var(z))
    msg("maps: Step 1 %-10s range %.2f km, location share %.2f", k,
        info[[k]]["range_km"], info[[k]]["share_spatial"])
  }
  list(Z = Z, F_resid = R, xi_mesh = xi_mesh, info = do.call(rbind, info),
       method = "SPDE-INLA")
}

#' Location effect of each feature on the lattice (inside points), from the
#' mesh-level fields.
xi_on_grid <- function(rs, mesh, grid) {
  Ag <- fmesher::fm_basis(mesh, loc = as.matrix(grid[grid$inside, c("x", "y")]))
  as.matrix(Ag %*% rs$xi_mesh)
}

#' TEST-ONLY stand-in for maps_residualise_spde(): thin-plate GAM, as
#' residualise_standin() in the HMDA pipeline. Returns the fitted location
#' effect on the grid directly. NOT FOR THE THESIS.
maps_residualise_gam <- function(Fc, coords, grid, k_basis = 60L) {
  n <- nrow(Fc); p <- ncol(Fc)
  Z <- R <- matrix(NA_real_, n, p, dimnames = list(NULL, colnames(Fc)))
  Xg <- matrix(NA_real_, sum(grid$inside), p, dimnames = list(NULL, colnames(Fc)))
  gi <- grid[grid$inside, ]
  for (k in colnames(Fc)) {
    z <- as.numeric(scale(Fc[, k]))
    df <- data.frame(z = z, x = coords[, 1], y = coords[, 2])
    fit <- mgcv::bam(z ~ s(x, y, k = k_basis), data = df)
    Z[, k] <- z; R[, k] <- z - (stats::fitted(fit) - mean(z))
    Xg[, k] <- stats::predict(fit, newdata = data.frame(x = gi$x, y = gi$y)) - mean(z)
  }
  list(Z = Z, F_resid = R, xi_grid = Xg, method = "GAM stand-in (TEST ONLY)")
}

#' The declared fair world of rank r, as fit_fair_world(O, F, coords, r, cfg)
fit_fair_world_spatial <- function(O, F, coords, r, cfg, seed = cfg$seed,
                                   extra = NULL) {
  stopifnot(r >= 2L, exists(".gbm_fit_predict", mode = "function"))
  if (!is.null(extra)) F <- cbind(F, extra)
  n <- length(O)
  SB <- make_spatial_basis(coords, n_axis = r)
  Fd <- as.data.frame(F)
  set.seed(seed)
  folds <- sample(rep(seq_len(cfg$fw_folds), length.out = n))
  s <- rep(0, n); g <- rep(0, n); sp <- NULL
  for (it in seq_len(cfg$fw_backfit)) {
    for (f in seq_len(cfg$fw_folds)) {
      te <- folds == f
      g[te] <- .gbm_fit_predict(Fd[!te, , drop = FALSE], O[!te], s[!te],
                                Fd[te, , drop = FALSE], cfg,
                                seed = seed + 1000L * it + f)
    }
    sp <- suppressWarnings(stats::glm(O ~ SB, family = stats::binomial(), offset = g))
    s <- as.numeric(stats::predict(sp, type = "link")) - g
  }
  cf <- stats::coef(sp)
  zeta <- cf[-1L]; zeta[is.na(zeta)] <- 0
  spatial <- as.numeric(SB %*% zeta)
  if (max(abs(s - (cf[[1]] + spatial))) > 1e-8)
    stop("fit_fair_world_spatial(): spatial term does not decompose as gamma_0 + B zeta.",
         call. = FALSE)
  p <- inv_logit(g + s); eps <- 1 / (4 * n)
  list(p0 = pmin(pmax(p, eps), 1 - eps), r = as.integer(r), g = g,
       gamma0 = cf[[1]], zeta = zeta, spatial = spatial,
       converged = isTRUE(sp$converged))
}

#' Spatial component of a fitted fair world on the lattice (inside points).
fair_world_on_grid <- function(fw, coords, grid) {
  bas <- make_spatial_basis_at(coords, as.matrix(grid[grid$inside, c("x", "y")]), fw$r)
  if (ncol(bas$new) != length(fw$zeta))
    stop("fair_world_on_grid(): basis has ", ncol(bas$new), " columns but zeta has ",
         length(fw$zeta), ".", call. = FALSE)
  as.numeric(bas$new %*% fw$zeta)
}
