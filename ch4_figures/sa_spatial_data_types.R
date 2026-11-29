# sa_spatial_data_types.R
# The three types of spatial data (geostatistical, areal, point pattern)
# illustrated on South Africa.

pkgs <- c("sf", "geodata", "spdep", "gstat", "spatstat.geom",
          "spatstat.random", "spatstat.explore", "ggplot2", "patchwork", "Matrix")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
invisible(lapply(pkgs, library, character.only = TRUE))

set.seed(20261018)
crs_aea <- "ESRI:102022"

## ---- Boundaries --------------------------------------------------------------
gadm_sf <- function(level) {
  sf::st_as_sf(geodata::gadm(country = "ZAF", level = level, path = tempdir()))
}
za_prov <- st_transform(gadm_sf(1), crs_aea)     # 9 provinces
za_dist <- st_transform(gadm_sf(2), crs_aea)     # 52 district municipalities
za      <- st_union(za_prov)                     # national outline
za      <- st_make_valid(za)

matern32 <- function(h, sigma2, rho) {
  a <- sqrt(3) * h / rho
  sigma2 * (1 + a) * exp(-a)
}

n_geo   <- 300L
mu      <- 0
sigma2  <- 1.0      # partial sill
rho     <- 250      # range parameter (km)
tau2    <- 0.10     # nugget

s_geo <- st_sample(za, size = n_geo, type = "random")
xy    <- st_coordinates(s_geo) / 1000              # km
H     <- as.matrix(dist(xy))

## Exact simulation via Cholesky; a small jitter guards against round-off
## loss of positive definiteness for near-coincident sites.
Sigma <- matern32(H, sigma2, rho) + diag(1e-8, n_geo)
L     <- t(chol(Sigma))
S     <- drop(L %*% rnorm(n_geo))
z     <- mu + S + rnorm(n_geo, sd = sqrt(tau2))

geo <- st_sf(z = z, geometry = s_geo)
geo_km <- geo
st_geometry(geo_km) <- st_geometry(geo) / 1000
st_crs(geo_km) <- NA                                # planar, km units

## Empirical semivariogram and WLS fit (Cressie weights N_j / gamma(h_j)^2)
v_emp <- gstat::variogram(z ~ 1, geo_km, cutoff = 900, width = 40)
v_fit <- gstat::fit.variogram(
  v_emp, gstat::vgm(psill = 1, model = "Mat", range = 150, nugget = 0.1, kappa = 1.5),
  fit.kappa = FALSE, fit.method = 7
)
print(v_fit)
## Note: gstat's "Mat" range a satisfies rho = sqrt(2 nu) a, i.e. rho = sqrt(3) a.

## Ordinary kriging on a 25 km lattice restricted to the national territory
grid <- st_make_grid(za, cellsize = 25e3, what = "polygons")
grid <- st_sf(geometry = grid[st_intersects(grid, za, sparse = FALSE)[, 1]])
cent <- st_centroid(st_geometry(grid))
cent_km <- st_sf(geometry = cent / 1000); st_crs(cent_km) <- NA

ok <- gstat::krige(z ~ 1, geo_km, newdata = cent_km, model = v_fit)
grid$pred <- ok$var1.pred
grid$sd   <- sqrt(pmax(ok$var1.var, 0))

p_geo_obs <- ggplot() +
  geom_sf(data = za_prov, fill = NA, linewidth = 0.2) +
  geom_sf(data = geo, aes(colour = z), size = 1.2) +
  scale_colour_viridis_c() +
  labs(title = "(I) Geostatistical: observations", colour = expression(Z(s[i]))) +
  theme_minimal()

p_geo_krig <- ggplot() +
  geom_sf(data = grid, aes(fill = pred), colour = NA) +
  geom_sf(data = za_prov, fill = NA, linewidth = 0.2) +
  scale_fill_viridis_c() +
  labs(title = "Ordinary kriging predictor", fill = expression(hat(Z)(s[0]))) +
  theme_minimal()

p_geo_sd <- ggplot() +
  geom_sf(data = grid, aes(fill = sd), colour = NA) +
  geom_sf(data = geo, size = 0.3) +
  scale_fill_viridis_c(option = "magma") +
  labs(title = "Kriging standard error", fill = expression(sigma[OK](s[0]))) +
  theme_minimal()

nb <- spdep::poly2nb(za_dist, queen = TRUE)
comp <- spdep::n.comp.nb(nb)
cat("Districts:", length(nb), "| connected components:", comp$nc, "\n")

W <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
Q <- diag(rowSums(W)) - W                         # ICAR structure matrix

## Exact draw from the intrinsic GMRF on the orthogonal complement of null(Q),
## via the spectral decomposition Q = V Lambda V^T (K = 52, so O(K^3) is trivial).
eq   <- eigen(Q, symmetric = TRUE)
pos  <- eq$values > 1e-8 * max(eq$values)
Vp   <- eq$vectors[, pos, drop = FALSE]
lam  <- eq$values[pos]

## Sorbye-Rue scaling: geometric mean of the marginal variances of the
## generalised inverse equals 1.
Qginv  <- Vp %*% (t(Vp) / lam)
s_fac  <- exp(mean(log(diag(Qginv))))
u_star <- drop(Vp %*% (rnorm(sum(pos)) / sqrt(lam))) / sqrt(s_fac)
v      <- rnorm(length(nb))

beta0   <- 0; sigma_b <- 0.5; phi <- 0.8
eta     <- beta0 + sigma_b * (sqrt(1 - phi) * v + sqrt(phi) * u_star)

## Expected counts E_k: simulated stand-in for an indirectly standardised
## population offset (NOT census figures).
E <- round(rgamma(length(nb), shape = 4, rate = 4 / 200))
Y <- rpois(length(nb), E * exp(eta))

za_dist$E   <- E
za_dist$Y   <- Y
za_dist$SMR <- Y / E
za_dist$eta <- eta

## Moran's I on the SMR under row-standardised weights (randomisation null)
lw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
print(spdep::moran.test(za_dist$SMR, lw, zero.policy = TRUE))

## Optional Bayesian refit with INLA (Laplace approximation of the BYM2 posterior)
if (requireNamespace("INLA", quietly = TRUE)) {
  g_file <- file.path(tempdir(), "za_dist.graph")
  spdep::nb2INLA(g_file, nb)
  za_dist$id <- seq_len(nrow(za_dist))
  pc <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)),   # P(sigma_b > 1) = 0.01
             phi  = list(prior = "pc",      param = c(0.5, 2/3)))  # P(phi < 0.5) = 2/3
  fit_bym2 <- INLA::inla(
    Y ~ 1 + f(id, model = "bym2", graph = g_file, scale.model = TRUE, hyper = pc),
    family = "poisson", E = E, data = st_drop_geometry(za_dist),
    control.compute = list(dic = TRUE, waic = TRUE)
  )
  print(summary(fit_bym2))
  za_dist$RR_post <- fit_bym2$summary.fitted.values$mean
}

p_areal <- ggplot(za_dist) +
  geom_sf(aes(fill = SMR), linewidth = 0.15, colour = "grey30") +
  scale_fill_distiller(palette = "RdBu", direction = -1,
                       limits = function(x) c(0, max(2, max(x)))) +
  labs(title = "(II) Areal: SMR by district municipality",
       fill = expression(Y[k] / E[k])) +
  theme_minimal()

gp <- st_union(za_prov[za_prov$NAME_1 == "Gauteng", ])
Wkm <- spatstat.geom::rescale(spatstat.geom::as.owin(gp), 1000, "km")

cbd <- st_transform(
  st_sfc(st_point(c(28.0473, -26.2041)),          # Johannesburg CBD
         st_point(c(28.1881, -25.7479)),          # Pretoria CBD
         crs = 4326), crs_aea)
cbd_km <- st_coordinates(cbd) / 1000

b0 <- log(0.008); b1 <- 2.6; b2 <- 2.2; s_bw <- 12
lambda_fun <- function(x, y) {
  k <- function(c) exp(-((x - c[1])^2 + (y - c[2])^2) / (2 * s_bw^2))
  exp(b0 + b1 * k(cbd_km[1, ]) + b2 * k(cbd_km[2, ]))
}
lam_max <- exp(b0 + b1 + b2)                    # dominating constant for thinning
X <- spatstat.random::rpoispp(lambda_fun, lmax = lam_max, win = Wkm)
cat("Points in Gauteng pattern:", spatstat.geom::npoints(X), "\n")

## First-order: kernel intensity estimate, bandwidth by likelihood cross-validation
bw  <- spatstat.explore::bw.ppl(X)
lam_hat <- spatstat.explore::density.ppp(X, sigma = bw, edge = TRUE, positive = TRUE)

## Second-order: L(r) - r under CSR (confounds first- and second-order structure)
## vs the inhomogeneous L-function with lambda estimated (should be ~ Poisson).
env_csr <- spatstat.explore::envelope(X, spatstat.explore::Lest, nsim = 39,
                                      correction = "border", verbose = FALSE)
env_inh <- spatstat.explore::envelope(
  X, spatstat.explore::Linhom, nsim = 39, verbose = FALSE,
  simulate = expression(spatstat.random::rpoispp(lam_hat)),
  sigma = bw, correction = "border"
)

## ---- Output ------------------------------------------------------------------
out_dir <- "sa_spatial_output"; dir.create(out_dir, showWarnings = FALSE)

ggsave(file.path(out_dir, "I_geostatistical.png"),
       p_geo_obs + p_geo_krig + p_geo_sd, width = 15, height = 5, dpi = 200)
ggsave(file.path(out_dir, "II_areal.png"), p_areal, width = 7, height = 6, dpi = 200)

png(file.path(out_dir, "III_point_pattern.png"), width = 2400, height = 800, res = 200)
op <- par(mfrow = c(1, 3), mar = c(2, 2, 3, 2))
plot(lam_hat, main = "(III) Gauteng: kernel intensity (pts/km^2)")
plot(X, add = TRUE, pch = 16, cex = 0.3)
plot(env_csr, . - r ~ r, main = "L(r) - r vs CSR", legend = FALSE)
plot(env_inh, . - r ~ r, main = "L_inhom(r) - r", legend = FALSE)
par(op); dev.off()

png(file.path(out_dir, "I_variogram.png"), width = 1200, height = 900, res = 200)
print(plot(v_emp, v_fit, main = "Empirical and fitted Matern (nu = 3/2) semivariogram"))
dev.off()

cat("Figures written to", normalizePath(out_dir), "\n")

