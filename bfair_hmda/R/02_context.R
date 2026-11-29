# R/02_context.R
# Steps 1 and 3 by SPDE-INLA.
# (a) Protected context: resident minority share by tract,
#       y_t ~ Binomial(N_t, pi(s_t)),  logit pi(s) = beta_0 + u(s);
#     M posterior draws at tract centroids, carried to each application.
# (b) Step 1: each continuous merit feature is regressed on a Matern field
#     and replaced by its residual f - xi_hat(s).

make_mesh_km <- function(coords, cfg) {
  bnd <- fmesher::fm_nonconvex_hull(coords, convex = cfg$mesh_convex,
                                    resolution = c(80L, 80L))
  fmesher::fm_mesh_2d_inla(loc.domain = coords, boundary = bnd,
                           max.edge = cfg$mesh_max_edge,
                           cutoff = cfg$mesh_cutoff, offset = cfg$mesh_offset)
}

fit_context_binomial <- function(tracts, cfg, mesh, M = cfg$M_post, seed = cfg$seed) {
  t0 <- Sys.time()
  loc <- as.matrix(tracts[, c("x", "y")])
  spde <- INLA::inla.spde2.pcmatern(mesh, prior.range = cfg$prior_range,
                                    prior.sigma = cfg$prior_sigma)
  Aobs <- INLA::inla.spde.make.A(mesh, loc = loc)
  nt <- nrow(tracts)
  stk <- INLA::inla.stack(data = list(y = tracts$y_min), A = list(Aobs, 1),
                          effects = list(list(field = seq_len(spde$n.spde)),
                                         list(intercept = rep(1, nt))), tag = "est")
  fit <- INLA::inla(y ~ 0 + intercept + f(field, model = spde),
                    family = "binomial", Ntrials = tracts$N,
                    data = INLA::inla.stack.data(stk),
                    control.predictor = list(A = INLA::inla.stack.A(stk), compute = FALSE),
                    control.compute = list(config = TRUE),
                    control.inla = list(int.strategy = "eb"),
                    num.threads = cfg$inla_threads, verbose = FALSE)
  smp <- INLA::inla.posterior.sample(n = M, result = fit,
            selection = list(intercept = 1, field = seq_len(spde$n.spde)),
            seed = seed, num.threads = cfg$inla_threads, verbose = FALSE)
  rn <- rownames(smp[[1]]$latent)
  lat <- vapply(smp, function(s) s$latent[, 1], numeric(length(rn)))
  i_b <- which(rn == "intercept:1"); i_f <- grep("^field:", rn)
  i_f <- i_f[order(as.integer(sub("^field:", "", rn[i_f])))]
  Pi_t <- inv_logit(sweep(as.matrix(Aobs %*% lat[i_f, , drop = FALSE]), 2, lat[i_b, ], "+"))
  hyp <- fit$summary.hyperpar
  msg("Step 3: tract-composition SPDE, range %.2f km, sd %.2f; %.0f s",
      hyp["Range for field", "mean"], hyp["Stdev for field", "mean"],
      as.numeric(difftime(Sys.time(), t0, units = "secs")))
  list(Pi_t = Pi_t, method = "binomial SPDE-INLA on tract counts",
       range_km = hyp["Range for field", "mean"], sd_logit = hyp["Stdev for field", "mean"],
       field_mean = fit$summary.random$field$mean,
       beta0_mean = fit$summary.fixed["intercept", "mean"])
}

residualise_spde <- function(Fc, coords, cfg, mesh) {
  spde <- INLA::inla.spde2.pcmatern(mesh, prior.range = cfg$resid_prior_range,
                                    prior.sigma = cfg$resid_prior_sigma)
  Aobs <- INLA::inla.spde.make.A(mesh, loc = coords)
  n <- nrow(Fc); out <- Fc; info <- list()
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
    xi <- as.numeric(Aobs %*% fit$summary.random$field$mean)
    out[, k] <- z - xi
    info[[k]] <- c(range_km = fit$summary.hyperpar["Range for field", "mean"],
                   sd_field = fit$summary.hyperpar["Stdev for field", "mean"],
                   share_spatial = stats::var(xi) / stats::var(z))
    msg("Step 1: %-10s range %.2f km, location share of variance %.2f", k,
        info[[k]]["range_km"], info[[k]]["share_spatial"])
  }
  list(F_resid = out, info = do.call(rbind, info), method = "SPDE-INLA")
}

# ------------------------------------------------------------------------------
# NON-INLA STAND-INS -- FOR TESTING THE PIPELINE ONLY. NOT A THESIS RESULT.
# ------------------------------------------------------------------------------
fit_context_standin <- function(tracts, cfg, M = cfg$M_post, seed = cfg$seed) {
  set.seed(seed)
  a <- tracts$y_min + 0.5; b <- tracts$N - tracts$y_min + 0.5
  Pi_t <- matrix(stats::rbeta(nrow(tracts) * M, a, b), nrow(tracts), M)
  msg("Step 3: Beta STAND-IN per tract (no spatial smoothing). Not for reporting.")
  list(Pi_t = Pi_t, method = "Beta stand-in (TEST ONLY)", range_km = NA, sd_logit = NA)
}
residualise_standin <- function(Fc, coords) {
  out <- Fc
  for (k in colnames(Fc)) {
    z <- as.numeric(scale(Fc[, k]))
    fit <- mgcv::bam(z ~ s(x, y, k = 60), data = data.frame(z = z, x = coords[, 1], y = coords[, 2]))
    out[, k] <- z - (stats::fitted(fit) - mean(z))
  }
  msg("Step 1: thin-plate GAM STAND-IN residualisation. Not for reporting.")
  list(F_resid = out, info = NULL, method = "GAM stand-in (TEST ONLY)")
}
