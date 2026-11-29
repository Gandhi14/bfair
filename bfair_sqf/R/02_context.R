# R/02_context.R
# Step 3: protected-context surface by SPDE-INLA,
#     A_i ~ Bernoulli(pi(s_i)),  logit pi(s) = beta_0 + u(s),
# u a Matern field (nu = 1) with PC priors. Outcomes are not used.

make_mesh_km <- function(coords, cfg) {
  stopifnot(HAS_INLA)
  bnd <- fmesher::fm_nonconvex_hull(coords, convex = cfg$mesh_convex)
  fmesher::fm_mesh_2d_inla(loc.domain = coords, boundary = bnd,
                           max.edge = cfg$mesh_max_edge,
                           cutoff = cfg$mesh_cutoff, offset = cfg$mesh_offset)
}

fit_context_inla <- function(A, coords, cfg, M = cfg$M_post, seed = cfg$seed) {
  stopifnot(HAS_INLA)
  t0 <- Sys.time()
  n <- length(A)
  mesh <- make_mesh_km(coords, cfg)
  spde <- INLA::inla.spde2.pcmatern(mesh, prior.range = cfg$prior_range,
                                    prior.sigma = cfg$prior_sigma)
  Aobs <- INLA::inla.spde.make.A(mesh, loc = coords)
  stk <- INLA::inla.stack(
    data    = list(y = A),
    A       = list(Aobs, 1),
    effects = list(list(field = seq_len(spde$n.spde)),
                   list(intercept = rep(1, n))),
    tag = "est")
  msg("Step 3: mesh with %d nodes; fitting Bernoulli SPDE model to %d stops", mesh$n, n)
  fit <- INLA::inla(
    y ~ 0 + intercept + f(field, model = spde),
    family = "binomial", Ntrials = rep(1, n),
    data = INLA::inla.stack.data(stk),
    control.predictor = list(A = INLA::inla.stack.A(stk), compute = FALSE),
    control.compute   = list(config = TRUE),
    control.inla      = list(int.strategy = "eb"),
    num.threads = cfg$inla_threads, verbose = FALSE)

  ## ---- M joint posterior draws of (beta_0, mesh weights) --------------------
  smp <- INLA::inla.posterior.sample(
    n = M, result = fit,
    selection = list(intercept = 1, field = seq_len(spde$n.spde)),
    seed = seed, num.threads = cfg$inla_threads, verbose = FALSE)
  rn  <- rownames(smp[[1]]$latent)
  lat <- vapply(smp, function(s) s$latent[, 1], numeric(length(rn)))
  i_b <- which(rn == "intercept:1")
  i_f <- grep("^field:", rn)
  i_f <- i_f[order(as.integer(sub("^field:", "", rn[i_f])))]
  if (length(i_b) != 1L || length(i_f) != spde$n.spde)
    stop("Unexpected latent names in inla.posterior.sample(): ",
         paste(head(rn), collapse = ", "), call. = FALSE)
  Eta <- as.matrix(Aobs %*% lat[i_f, , drop = FALSE])
  Eta <- sweep(Eta, 2, lat[i_b, ], "+")
  Pi  <- inv_logit(Eta)                                 # n x M
  rm(smp, lat, Eta); gc(verbose = FALSE)

  hyp <- fit$summary.hyperpar
  out <- list(
    Pi = Pi, pi_mean = rowMeans(Pi), method = "SPDE-INLA",
    mesh = mesh, n_mesh = mesh$n,
    range_km = hyp["Range for field", c("mean", "0.025quant", "0.975quant")],
    sd_logit = hyp["Stdev for field", c("mean", "0.025quant", "0.975quant")],
    intercept = fit$summary.fixed["intercept", c("mean", "0.025quant", "0.975quant")],
    field_mean = fit$summary.random$field$mean,
    beta0_mean = fit$summary.fixed["intercept", "mean"],
    inla_version = as.character(utils::packageVersion("INLA")),
    secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  msg("Step 3: range %.2f km, sd %.2f (logit), %.0f s", out$range_km[[1]],
      out$sd_logit[[1]], out$secs)
  out
}

#' Posterior-mean surface on a regular grid, for the map (plogis of the posterior
#' mean linear predictor). Cells further than mask_km from any stop are dropped.
context_grid <- function(ctx, coords, dims = c(250L, 250L), mask_km = 0.4) {
  stopifnot(HAS_INLA)
  proj <- fmesher::fm_evaluator(ctx$mesh, xlim = range(coords[, 1]),
                                ylim = range(coords[, 2]), dims = dims)
  eta <- fmesher::fm_evaluate(proj, ctx$field_mean) + ctx$beta0_mean
  g <- expand.grid(x = proj$x, y = proj$y)
  g$pi <- inv_logit(as.vector(eta))
  dd <- FNN::get.knnx(coords, as.matrix(g[, c("x", "y")]), k = 1)$nn.dist[, 1]
  g[dd <= mask_km & is.finite(g$pi), ]
}

fit_context_knn <- function(A, coords, cfg, M = cfg$M_post, K = 50L,
                            seed = cfg$seed) {
  set.seed(seed)
  nn <- FNN::get.knn(coords, k = K)$nn.index
  k1 <- rowSums(matrix(A[nn], nrow = length(A)))
  a <- k1 + 0.5; b <- K - k1 + 0.5
  Pi <- matrix(stats::rbeta(length(A) * M, a, b), length(A), M)
  msg("Step 3: k-NN STAND-IN surface (K = %d). Not for reporting.", K)
  list(Pi = Pi, pi_mean = a / (a + b), method = "kNN-stand-in (TEST ONLY)",
       range_km = NA, sd_logit = NA, secs = 0)
}

