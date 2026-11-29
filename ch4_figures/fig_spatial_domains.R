# fig_spatial_domains.R
# The three types of spatial data, illustrated for South Africa.
# Boundaries from GADM v4.1; attribute values simulated.

pkgs <- c("sf", "geodata", "spdep", "gstat", "spatstat.geom",
          "spatstat.random", "ggplot2", "patchwork")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
invisible(lapply(pkgs, library, character.only = TRUE))

set.seed(20261018)
crs_aea <- "ESRI:102022"                         # Africa Albers Equal Area
gadm_sf <- function(level)
  st_transform(st_as_sf(geodata::gadm("ZAF", level = level, path = tempdir())), crs_aea)

za_prov <- gadm_sf(1)
za_dist <- gadm_sf(2)
za      <- st_make_valid(st_union(za_prov))

theme_map <- theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0),
        legend.position = "bottom", legend.key.width = unit(1.2, "cm"))

## ---- (a) Geostatistical: Matern(3/2) field + ordinary kriging -----------------
matern32 <- function(h, s2, rho) { a <- sqrt(3) * h / rho; s2 * (1 + a) * exp(-a) }
n <- 300L
s_geo <- st_sample(za, n)
H <- as.matrix(dist(st_coordinates(s_geo) / 1000))           # km
L <- t(chol(matern32(H, 1, 250) + diag(1e-8, n)))
z <- drop(L %*% rnorm(n)) + rnorm(n, sd = sqrt(0.1))
## Express on an illustrative annual-rainfall scale (mm); purely a linear
## rescaling of the simulated field for readability.
z <- pmax(50, 500 + 220 * z)

to_km <- function(g) { g <- st_geometry(g) / 1000; st_crs(g) <- NA; g }
obs_km <- st_sf(z = z, geometry = to_km(s_geo))
v_fit <- fit.variogram(variogram(z ~ 1, obs_km, cutoff = 900, width = 40),
                       vgm(var(z), "Mat", 150, 0.1 * var(z), kappa = 1.5),
                       fit.kappa = FALSE)

grid <- st_make_grid(za, cellsize = 20e3)
grid <- st_sf(geometry = grid[lengths(st_intersects(grid, za)) > 0])
grid$pred <- krige(z ~ 1, obs_km, st_sf(geometry = to_km(st_centroid(grid))),
                   model = v_fit, debug.level = 0)$var1.pred
grid <- st_intersection(grid, za)

p_a <- ggplot() +
  geom_sf(data = grid, aes(fill = pred), colour = NA) +
  geom_sf(data = za_prov, fill = NA, linewidth = 0.2, colour = "grey20") +
  geom_sf(data = st_sf(z = z, geometry = s_geo), shape = 21, size = 0.9,
          stroke = 0.2, fill = "white", colour = "black") +
  scale_fill_distiller(palette = "YlGnBu", direction = 1,
                       name = "Annual rainfall (mm)") +
  labs(title = "(a) Geostatistical",
       subtitle = "Points: weather stations; surface: estimated rainfall") +
  theme_map

## ---- (b) Lattice: BYM2 counts on 52 district municipalities ------------------
nb <- poly2nb(za_dist, queen = TRUE)
W  <- nb2mat(nb, style = "B", zero.policy = TRUE)
Q  <- diag(rowSums(W)) - W
eq <- eigen(Q, symmetric = TRUE)
pos <- eq$values > 1e-8 * max(eq$values)
V <- eq$vectors[, pos]; lam <- eq$values[pos]
s_fac <- exp(mean(log(diag(V %*% (t(V) / lam)))))           # Sorbye-Rue scaling
u <- drop(V %*% (rnorm(sum(pos)) / sqrt(lam))) / sqrt(s_fac)
eta <- 0.5 * (sqrt(0.2) * rnorm(nrow(za_dist)) + sqrt(0.8) * u)
E <- round(rgamma(nrow(za_dist), 4, 4 / 200))
za_dist$SMR <- rpois(nrow(za_dist), E * exp(eta)) / E

p_b <- ggplot(za_dist) +
  geom_sf(aes(fill = SMR), linewidth = 0.15, colour = "grey25") +
  scale_fill_distiller(palette = "RdBu", direction = -1,
                       name = "Observed / expected cases",
                       limits = c(0, max(2, max(za_dist$SMR)))) +
  labs(title = "(b) Lattice (areal)",
       subtitle = "One value per district municipality") +
  theme_map

## ---- (c) Point pattern: inhomogeneous Poisson process on Gauteng -------------
gp  <- st_union(za_prov[za_prov$NAME_1 == "Gauteng", ])
Wkm <- spatstat.geom::rescale(spatstat.geom::as.owin(gp), 1000, "km")
cbd <- st_coordinates(st_transform(st_sfc(st_point(c(28.0473, -26.2041)),
                                          st_point(c(28.1881, -25.7479)), crs = 4326),
                                   crs_aea)) / 1000
lam_fun <- function(x, y) {
  k <- function(c) exp(-((x - c[1])^2 + (y - c[2])^2) / (2 * 12^2))
  exp(log(0.008) + 2.6 * k(cbd[1, ]) + 2.2 * k(cbd[2, ]))
}
X <- spatstat.random::rpoispp(lam_fun, lmax = exp(log(0.008) + 4.8), win = Wkm)
pts <- st_as_sf(data.frame(x = X$x * 1000, y = X$y * 1000),
                coords = c("x", "y"), crs = crs_aea)
cbd_sf <- st_sf(name = c("Johannesburg", "Pretoria"),
                geometry = st_sfc(st_point(cbd[1, ] * 1000),
                                  st_point(cbd[2, ] * 1000), crs = crs_aea))

p_c <- ggplot() +
  geom_sf(data = gp, fill = "grey95", colour = "grey20", linewidth = 0.3) +
  geom_sf(data = pts, size = 0.35, alpha = 0.7) +
  geom_sf(data = cbd_sf, shape = 4, size = 2.5, stroke = 0.9, colour = "firebrick") +
  geom_sf_text(data = cbd_sf, aes(label = name), nudge_x = 14e3, size = 2.8,
               hjust = 0, colour = "firebrick") +
  labs(title = "(c) Point pattern",
       subtitle = sprintf("%d reported incidents in Gauteng",
                          spatstat.geom::npoints(X))) +
  theme_map

## ---- Assemble ---------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)
fig <- p_a + p_b + p_c + plot_layout(widths = c(1, 1, 0.75))
## Native PDF device (no Cairo dependency); useDingbats = FALSE keeps point
## glyphs as vector circles so they render correctly in all PDF viewers.
ggsave("figures/fig_spatial_domains.pdf", fig, width = 11, height = 4.4,
       device = grDevices::pdf, useDingbats = FALSE)
