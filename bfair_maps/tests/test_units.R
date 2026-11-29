# Unit tests of the map helpers on a synthetic city (no INLA, no data).
here <- normalizePath(".")
source(file.path(here, "shims_pipeline.R"))
for (f in c("maps_utils.R", "maps_models.R", "maps_figures.R")) source(file.path(dirname(here), "R", f))
ok <- function(cond, what) { if (!isTRUE(cond)) stop("FAIL: ", what, call. = FALSE); cat("ok  ", what, "\n") }
s <- synthetic_city(n = 1200L)
coords <- s$coords

## 1. basis rebuilt at the data reproduces make_spatial_basis(); at new points it is
##    consistent with the fit (evaluating at the data rows through 'new' == 'fit')
for (r in 2:5) {
  b <- make_spatial_basis_at(coords, coords, r)          # internal check also runs
  ok(max(abs(b$new - b$fit)) < 1e-12, sprintf("basis at data == fitted basis, r = %d", r))
}

## 2. disparity shares: sum to T_dir (internal), and the fair-world expectation is the
##    expectation of the observed share under the declared fair world, both for
##    independent draws and for incident-shared uniforms (Monte Carlo, 4 MCSE)
F <- cbind(s$Fc, s$Fd); pg <- bfair_peer_graph(F, k = 12L)
M <- 30L; Pi <- matrix(rep(s$pi_true, M), ncol = M) + matrix(rnorm(length(s$pi_true) * M, 0, .03), ncol = M)
Pi <- pmin(pmax(Pi, 0.001), 0.999)
p0 <- inv_logit(-1 + 0.8 * s$Fc[, 1] - 0.3 * s$Fc[, 2])
cells <- assign_cells(coords, 5)
sh <- disparity_shares(s$O, p0, Pi, pg, list(cell = cells$id, unit = s$unit))
ok(abs(sum(sh$parts$cell$obs[, 1]) - bfair_T_dir(s$O, Pi[, 1], pg)) < 1e-12, "cell shares sum to T_dir")
ok(abs(sum(sh$parts$unit$exp[, 1]) - bfair_theta_design(p0, Pi[, 1], pg)) < 1e-12,
   "expected shares sum to theta_design (independent draws)")
n <- length(s$O)
incident <- seq_len(n); set.seed(5); dup <- sample.int(n - 1L, 250L); incident[dup + 1L] <- incident[dup]
incident <- as.integer(factor(incident))
sh_i <- disparity_shares(s$O, p0, Pi[, 1, drop = FALSE], pg, list(cell = cells$id), incident = incident)
R <- 4000L; set.seed(9)
mc <- vapply(seq_len(R), function(b) {
  Uc <- stats::runif(max(incident)); Os <- as.numeric(Uc[incident] < p0)
  bfair_T_dir(Os, Pi[, 1], pg)
}, numeric(1))
z <- (mean(mc) - sh_i$T_exp[1]) / (stats::sd(mc) / sqrt(R))
ok(abs(z) < 4, sprintf("incident-shared expectation matches Monte Carlo (z = %.2f)", z))
cell_mc <- rowMeans(vapply(seq_len(400L), function(b) {
  Uc <- stats::runif(max(incident)); Os <- as.numeric(Uc[incident] < p0)
  disparity_shares(Os, p0, Pi[, 1, drop = FALSE], pg, list(cell = cells$id), incident = incident,
                   check = FALSE)$parts$cell$obs[, 1]
}, numeric(max(cells$id))))
ok(stats::cor(cell_mc, sh_i$parts$cell$exp[, 1]) > 0.98, "cell-level expectation tracks Monte Carlo")

## 3. local reference: under the fair world the standardised excess is centred
U <- matrix(stats::runif(n * 199L), n, 199L)
O_fair <- as.numeric(stats::runif(n) < p0)
lr <- local_reference(O_fair, p0, rowMeans(Pi), pg, cells$id, U)
ok(abs(mean(lr$z, na.rm = TRUE)) < 0.35, sprintf("local z centred under the fair world (mean %.2f)", mean(lr$z, na.rm = TRUE)))
p_unif <- lr$p_upper[is.finite(lr$z)]
ok(mean(p_unif <= 0.05) < 0.15, sprintf("pointwise p <= 0.05 in %.1f%% of cells under the fair world", 100 * mean(p_unif <= 0.05)))

## 4. sign certainty in [0,1], Moran's I on a smooth field > on noise
ce <- edge_sign_certainty(Pi, pg)
ok(all(ce >= 0 & ce <= 1), "sign certainty in [0,1]")
ok(morans_I(sin(coords[, 1] / 5), coords) > 0.8 && abs(morans_I(rnorm(n), coords)) < 0.1,
   "Moran's I separates a smooth field from noise")

## 5. fair world with spatial term: decomposition and agreement with fit_fair_world()
fw <- fit_fair_world_spatial(s$O, F, coords, 3L, TEST_CFG)
ref <- fit_fair_world(s$O, F, coords, 3L, TEST_CFG)$p0
ok(max(abs(fw$p0 - ref)) < 1e-10, "fit_fair_world_spatial() reproduces fit_fair_world()")
g <- maps_grid(coords, n_long = 80L, mask_km = 1.5)
comp <- fair_world_on_grid(fw, coords, g)
near <- FNN::get.knnx(as.matrix(g[g$inside, c("x", "y")]), coords, k = 1)$nn.index[, 1]
ok(stats::cor(comp[near], fw$spatial) > 0.99, "grid surface agrees with the spatial term at the data")
cat("\nAll unit tests passed.\n")
