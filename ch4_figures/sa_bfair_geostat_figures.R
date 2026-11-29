# sa_bfair_geostat_figures.R
# Chapter 4 figures for B-Fair as geostatistics, on simulated populations in
# Gauteng (real boundary): the protected-context model as binomial
# geostatistics and residual variograms.

pkgs <- c("sf", "geodata", "gstat", "ggplot2", "patchwork")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
invisible(lapply(pkgs, library, character.only = TRUE))
has_inla <- requireNamespace("INLA", quietly = TRUE) && requireNamespace("fmesher", quietly = TRUE)

out_dir <- if (length(a <- commandArgs(trailingOnly = TRUE))) a[1] else "../Figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(20261019)

## ---- Gauteng boundary in km ---------------------------------------------------
prov <- st_transform(sf::st_as_sf(geodata::gadm(country = "ZAF", level = 1, path = tempdir())),
                     "ESRI:102022")
gp <- st_make_valid(st_union(prov[prov$NAME_1 == "Gauteng", ]))
gp_km <- st_geometry(gp) / 1000; st_crs(gp_km) <- NA
gp_km <- st_sf(geometry = gp_km)

## ---- Matern nu = 1 ---------------------------------------------------------------
matern1 <- function(h, r) {
  k <- sqrt(8) / r; x <- k * h
  out <- x * besselK(pmax(x, 1e-12), 1); out[h == 0] <- 1; out
}
sim_field <- function(xy, r) {        # standardised to unit empirical variance
  L <- t(chol(matern1(as.matrix(dist(xy)), r) + diag(1e-8, nrow(xy))))
  z <- drop(L %*% rnorm(nrow(xy))); (z - mean(z)) / sd(z)
}
theme_geo <- theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.title = element_blank(), plot.title = element_text(size = 9))

## =============================================================================
##  (A) Protected-context model: binomial geostatistics
## =============================================================================
n_res <- 800L; r_pi <- 30; a_pi <- 0.9; pi_target <- 0.35
res_xy  <- st_coordinates(st_sample(gp_km, n_res))
cells   <- st_make_grid(gp_km, cellsize = 3, what = "centers")
cells   <- cells[st_intersects(cells, gp_km, sparse = FALSE)[, 1]]
grid_xy <- st_coordinates(cells)
all_xy  <- rbind(res_xy, grid_xy)
z_pi    <- sim_field(all_xy, r_pi)
b0      <- uniroot(function(b) mean(plogis(b + a_pi * z_pi[1:n_res])) - pi_target, c(-6, 6))$root
pi_all  <- plogis(b0 + a_pi * z_pi)
pi_res  <- pi_all[1:n_res]; pi_grid <- pi_all[-(1:n_res)]
A       <- rbinom(n_res, 1, pi_res)

grid_df <- data.frame(x = grid_xy[, 1], y = grid_xy[, 2], truth = pi_grid)
res_df  <- data.frame(x = res_xy[, 1], y = res_xy[, 2], A = factor(A), truth = pi_res)

if (has_inla) {
  mesh <- fmesher::fm_mesh_2d_inla(loc = res_xy, max.edge = c(4, 15), cutoff = 1, offset = c(5, 25))
  spde <- INLA::inla.spde2.pcmatern(mesh, alpha = 2,
                                    prior.range = c(15, 0.05),   # P(range < 15 km) = 0.05
                                    prior.sigma = c(1.5, 0.05))  # P(sigma > 1.5) = 0.05
  A_obs <- fmesher::fm_basis(mesh, loc = res_xy)
  stk <- INLA::inla.stack(data = list(y = A), A = list(A_obs, 1),
                          effects = list(s = seq_len(spde$n.spde), list(b0 = rep(1, n_res))),
                          tag = "obs")
  fit <- INLA::inla(y ~ -1 + b0 + f(s, model = spde), family = "binomial", Ntrials = 1,
                    data = INLA::inla.stack.data(stk),
                    control.predictor = list(A = INLA::inla.stack.A(stk)),
                    control.compute = list(config = TRUE))
  samp <- INLA::inla.posterior.sample(500, fit)
  rn   <- rownames(samp[[1]]$latent)
  lat  <- sapply(samp, function(x) x$latent[, 1])
  S    <- lat[grep("^s:", rn), , drop = FALSE]
  B0   <- lat[grep("^b0:", rn), ]
  A_grid <- fmesher::fm_basis(mesh, loc = grid_xy)
  pi_g <- plogis(sweep(as.matrix(A_grid %*% S), 2, B0, "+"))
  pi_r <- plogis(sweep(as.matrix(A_obs  %*% S), 2, B0, "+"))
  grid_df$post_mean <- rowMeans(pi_g); grid_df$post_sd <- apply(pi_g, 1, sd)
  res_df$post_mean  <- rowMeans(pi_r)
} else {
  message("INLA/fmesher not available: panels (b)-(d) are left empty.")
  grid_df$post_mean <- NA; grid_df$post_sd <- NA; res_df$post_mean <- NA
}

lim01 <- c(0, 1)
pA <- ggplot() +
  geom_tile(data = grid_df, aes(x, y, fill = truth), width = 3, height = 3) +
  geom_sf(data = gp_km, fill = NA, linewidth = 0.3) +
  geom_point(data = res_df, aes(x, y, colour = A), size = 0.5) +
  scale_colour_manual(values = c(`0` = "grey85", `1` = "black"), guide = "none") +
  scale_fill_viridis_c(limits = lim01, name = expression(pi(s))) +
  labs(title = expression("(a) True " * pi(s) * " and residents")) + theme_geo
pB <- ggplot() +
  geom_tile(data = grid_df, aes(x, y, fill = post_mean), width = 3, height = 3) +
  geom_sf(data = gp_km, fill = NA, linewidth = 0.3) +
  scale_fill_viridis_c(limits = lim01, name = expression(hat(pi)(s))) +
  labs(title = "(b) Posterior mean") + theme_geo
pC <- ggplot() +
  geom_tile(data = grid_df, aes(x, y, fill = post_sd), width = 3, height = 3) +
  geom_sf(data = gp_km, fill = NA, linewidth = 0.3) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "sd") +
  labs(title = "(c) Posterior sd") + theme_geo
slope <- if (has_inla) coef(lm(post_mean ~ truth, data = res_df))[2] else NA
pD <- ggplot(res_df, aes(truth, post_mean)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(size = 0.6, alpha = 0.5, colour = "#0072B2") +
  geom_smooth(method = "lm", se = FALSE, colour = "#D55E00", linewidth = 0.8) +
  coord_equal(xlim = lim01, ylim = lim01) +
  labs(title = sprintf("(d) Shrinkage: slope %.2f", slope),
       x = expression(pi(s[i])), y = expression(hat(pi)(s[i]))) +
  theme_minimal(base_size = 9)
ggsave(file.path(out_dir, "fig_geo_bfair_context.pdf"), (pA | pB | pC | pD), width = 11, height = 3.2)
cat(sprintf("Shrinkage slope of pi-hat on pi: %.3f\n", slope))

## =============================================================================
##  (B) Residual semivariograms: merit-only fit vs true fair-world probabilities
## =============================================================================
n2 <- 2000L; r_out <- 35; a_out <- 0.8; beta <- c(0.9, -0.6, 0.4)
xy2  <- st_coordinates(st_sample(gp_km, n2))
Fm   <- matrix(rnorm(n2 * 3), n2, 3)                    # residualised merit (known)
zout <- sim_field(xy2, r_out)                           # benign outcome field
p0   <- plogis(drop(Fm %*% beta) + a_out * zout)        # fair: no protected-context term
O    <- rbinom(n2, 1, p0)

fit_m <- glm(O ~ Fm, family = binomial())
res_merit <- residuals(fit_m, type = "pearson")
res_true  <- (O - p0) / sqrt(p0 * (1 - p0))

vario_env <- function(r, xy, cutoff = 60, width = 3, K = 99) {
  d <- st_sf(r = r, geometry = st_sfc(lapply(seq_len(nrow(xy)), function(i) st_point(xy[i, ]))))
  v <- gstat::variogram(r ~ 1, d, cutoff = cutoff, width = width)
  perm <- sapply(seq_len(K), function(k) { d$r <- sample(d$r)
    gstat::variogram(r ~ 1, d, cutoff = cutoff, width = width)$gamma })
  data.frame(dist = v$dist, gamma = v$gamma,
             lo = apply(perm, 1, quantile, 0.025), hi = apply(perm, 1, quantile, 0.975))
}
vm <- vario_env(res_merit, xy2); vm$panel <- "(a) Merit-only fair world"
vt <- vario_env(res_true,  xy2); vt$panel <- "(b) True fair world"
vv <- rbind(vm, vt)
pV <- ggplot(vv, aes(dist)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
  geom_point(aes(y = gamma), colour = "#D55E00", size = 1.4) +
  facet_wrap(~panel) +
  labs(x = "distance (km)", y = "semivariogram of Pearson residuals") +
  theme_minimal(base_size = 9)
ggsave(file.path(out_dir, "fig_geo_bfair_residvario.pdf"), pV, width = 8, height = 3.2)

cat("Wrote fig_geo_bfair_context.pdf and fig_geo_bfair_residvario.pdf to", normalizePath(out_dir), "\n")
