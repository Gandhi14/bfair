# sa_geostatistics_figures.R
# Chapter 4 figures for continuous geostatistical fields: a simulated
# rainfall anomaly at 300 South African stations, Matern GRF (nu = 3/2,
# practical range 500 km), variogram and kriging.

pkgs <- c("sf", "geodata", "gstat", "ggplot2", "patchwork")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
invisible(lapply(pkgs, library, character.only = TRUE))

out_dir <- if (length(a <- commandArgs(trailingOnly = TRUE))) a[1] else "../Figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(20261018)
crs_aea <- "ESRI:102022"

## ---- Boundaries (km coordinates) -------------------------------------------
gadm_sf <- function(level) sf::st_as_sf(geodata::gadm(country = "ZAF", level = level, path = tempdir()))
za_prov <- st_transform(gadm_sf(1), crs_aea)
za      <- st_make_valid(st_union(za_prov))
to_km   <- function(g) { g <- st_geometry(g) / 1000; st_crs(g) <- NA; g }
prov_km <- st_sf(geometry = to_km(za_prov))
za_km   <- st_sf(geometry = to_km(za))

## ---- Matern correlation, nu = 3/2, practical range r -----------------------
##  kappa = sqrt(8 nu)/r = sqrt(12)/r ; rho(h) = (1 + kappa h) exp(-kappa h)
matern32 <- function(h, r) { k <- sqrt(12) / r; (1 + k * h) * exp(-k * h) }

nu <- 1.5; sigma2 <- 1; sigma_eps2 <- 0.10; r_true <- 500

theme_geo <- theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.title = element_blank(), plot.title = element_text(size = 9))

## =============================================================================
##  (1) Simulated GRFs with different practical ranges, common white noise
## =============================================================================
grid30 <- st_make_grid(za_km, cellsize = 30, what = "centers")
grid30 <- grid30[st_intersects(grid30, za_km, sparse = FALSE)[, 1]]
xy30   <- st_coordinates(grid30)
H30    <- as.matrix(dist(xy30))
omega  <- rnorm(nrow(xy30))                        # common white noise
ranges <- c(200, 500, 1200)

fields <- do.call(rbind, lapply(ranges, function(r) {
  L <- t(chol(sigma2 * matern32(H30, r) + diag(1e-8, nrow(xy30))))
  data.frame(x = xy30[, 1], y = xy30[, 2], z = drop(L %*% omega),
             panel = sprintf("r = %d km", r))
}))
fields$panel <- factor(fields$panel, levels = sprintf("r = %d km", ranges))

corr_df <- do.call(rbind, lapply(ranges, function(r) {
  h <- seq(0, 2000, by = 5)
  data.frame(h = h, rho = matern32(h, r), panel = sprintf("r = %d km", r), r = r)
}))
corr_df$panel <- factor(corr_df$panel, levels = levels(fields$panel))

p_corr <- ggplot(corr_df, aes(h, rho)) +
  geom_hline(yintercept = 0.14, linetype = "dotted", colour = "grey50") +
  geom_vline(aes(xintercept = r), linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.8, colour = "#0072B2") +
  facet_wrap(~panel, nrow = 1) +
  labs(x = "distance h (km)", y = expression(rho(h))) +
  theme_minimal(base_size = 9)

p_fields <- ggplot(fields) +
  geom_tile(aes(x, y, fill = z), width = 30, height = 30) +
  geom_sf(data = prov_km, fill = NA, linewidth = 0.2, colour = "grey20") +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0,
                       name = "u(s)") +
  facet_wrap(~panel, nrow = 1) + theme_geo

ggsave(file.path(out_dir, "fig_geo_grf.pdf"), p_corr / p_fields + plot_layout(heights = c(1, 2.2)),
       width = 9, height = 4.6)

## =============================================================================
##  (2) Data: 300 stations
## =============================================================================
n <- 300L
s_geo <- st_sample(za_km, size = n, type = "random")
xy <- st_coordinates(s_geo)
H  <- as.matrix(dist(xy))
L  <- t(chol(sigma2 * matern32(H, r_true) + diag(1e-8, n)))
z  <- drop(L %*% rnorm(n)) + rnorm(n, sd = sqrt(sigma_eps2))
geo <- st_sf(z = z, geometry = s_geo)

## ---- Variogram cloud, binned semivariogram, permutation envelope ------------
cutoff <- 900; width <- 40
v_cloud <- gstat::variogram(z ~ 1, geo, cloud = TRUE, cutoff = cutoff)
v_emp   <- gstat::variogram(z ~ 1, geo, cutoff = cutoff, width = width)

K <- 99
perm <- sapply(seq_len(K), function(k) {
  g <- geo; g$z <- sample(g$z)
  gstat::variogram(z ~ 1, g, cutoff = cutoff, width = width)$gamma
})
env <- data.frame(dist = v_emp$dist,
                  lo = apply(perm, 1, quantile, 0.025),
                  hi = apply(perm, 1, quantile, 0.975))

## ---- WLS fit with Cressie (1985) weights N_j / gamma(h_j)^2 : fit.method = 2
##  gstat "Mat" with kappa = 1.5: rho(h) = (1 + h/a) exp(-h/a), so kappa_Matern = 1/a
##  and the practical range is r = sqrt(12) * a.
v_fit <- gstat::fit.variogram(
  v_emp, gstat::vgm(psill = 1, model = "Mat", range = 150, nugget = 0.1, kappa = nu),
  fit.kappa = FALSE, fit.method = 2)
nug_hat   <- v_fit$psill[v_fit$model == "Nug"]
psill_hat <- v_fit$psill[v_fit$model == "Mat"]
a_hat     <- v_fit$range[v_fit$model == "Mat"]
r_hat     <- sqrt(12) * a_hat
print(v_fit); cat(sprintf("nugget %.3f | partial sill %.3f | practical range %.0f km\n",
                          nug_hat, psill_hat, r_hat))

hh <- seq(0.5, cutoff, length.out = 400)
model_df <- rbind(
  data.frame(h = hh, gamma = nug_hat + psill_hat * (1 - matern32(hh, r_hat)), which = "fitted"),
  data.frame(h = hh, gamma = sigma_eps2 + sigma2 * (1 - matern32(hh, r_true)), which = "true"))

p_cloud <- ggplot(as.data.frame(v_cloud), aes(dist, gamma)) +
  geom_point(size = 0.25, alpha = 0.25, colour = "grey30") +
  labs(title = "(a) Variogram cloud", x = "distance (km)",
       y = expression(v[ij] == frac(1, 2) * (Z[i] - Z[j])^2)) +
  theme_minimal(base_size = 9)

p_semi <- ggplot() +
  geom_ribbon(data = env, aes(dist, ymin = lo, ymax = hi), fill = "grey80") +
  geom_line(data = model_df, aes(h, gamma, linetype = which), colour = "#0072B2", linewidth = 0.8) +
  geom_point(data = as.data.frame(v_emp), aes(dist, gamma), colour = "#D55E00", size = 1.6) +
  geom_hline(yintercept = nug_hat + psill_hat, linetype = "dotted", colour = "grey40") +
  geom_vline(xintercept = r_hat, linetype = "dotted", colour = "grey40") +
  annotate("text", x = cutoff, y = nug_hat + psill_hat, label = "sill", hjust = 1, vjust = -0.4, size = 3) +
  annotate("text", x = r_hat, y = 0.05, label = "practical range", hjust = -0.05, size = 3) +
  annotate("text", x = 15, y = nug_hat, label = "nugget", hjust = 0, vjust = -0.6, size = 3) +
  scale_linetype_manual(values = c(fitted = "solid", true = "dashed"), name = NULL) +
  labs(title = "(b) Empirical semivariogram, envelope and Matern fit",
       x = "distance (km)", y = expression(hat(gamma)(h))) +
  coord_cartesian(xlim = c(0, cutoff), ylim = c(0, NA)) +
  theme_minimal(base_size = 9) + theme(legend.position = c(0.85, 0.2))

ggsave(file.path(out_dir, "fig_geo_variogram.pdf"), p_cloud + p_semi, width = 9, height = 3.6)

## ---- Ordinary kriging on a 25 km grid ---------------------------------------
grid25 <- st_make_grid(za_km, cellsize = 25, what = "polygons")
grid25 <- st_sf(geometry = grid25[st_intersects(grid25, za_km, sparse = FALSE)[, 1]])
cent   <- st_sf(geometry = st_centroid(st_geometry(grid25)))
ok <- gstat::krige(z ~ 1, geo, newdata = cent, model = v_fit)
grid25$pred <- ok$var1.pred
grid25$se   <- sqrt(pmax(ok$var1.var, 0))

lims <- range(c(z, grid25$pred))
p_obs <- ggplot() + geom_sf(data = prov_km, fill = "grey97", linewidth = 0.2) +
  geom_sf(data = geo, aes(colour = z), size = 1) +
  scale_colour_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0,
                         limits = lims, name = expression(Z(s[i]))) +
  labs(title = "(a) Observations, 300 stations") + theme_geo
p_ok <- ggplot() + geom_sf(data = grid25, aes(fill = pred), colour = NA) +
  geom_sf(data = prov_km, fill = NA, linewidth = 0.2) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0,
                       limits = lims, name = expression(hat(Z)(s[0]))) +
  labs(title = "(b) Ordinary kriging predictor") + theme_geo
p_se <- ggplot() + geom_sf(data = grid25, aes(fill = se), colour = NA) +
  geom_sf(data = prov_km, fill = NA, linewidth = 0.2) +
  geom_sf(data = geo, size = 0.25) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = expression(sigma[OK](s[0]))) +
  labs(title = "(c) Kriging standard error") + theme_geo

ggsave(file.path(out_dir, "fig_geo_kriging.pdf"), p_obs + p_ok + p_se, width = 10, height = 3.6)

## ---- Fitted values for the text ---------------------------------------------
writeLines(c(
  "% Generated by sa_geostatistics_figures.R -- do not edit by hand",
  sprintf("\\providecommand{\\geoFitNugget}{%.2f}", nug_hat),
  sprintf("\\providecommand{\\geoFitPsill}{%.2f}", psill_hat),
  sprintf("\\providecommand{\\geoFitRange}{%.0f}", r_hat)),
  file.path(out_dir, "geo_fit_values.tex"))

cat("Wrote fig_geo_grf.pdf, fig_geo_variogram.pdf, fig_geo_kriging.pdf, geo_fit_values.tex to",
    normalizePath(out_dir), "\n")
