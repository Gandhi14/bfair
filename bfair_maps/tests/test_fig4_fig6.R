# Figures 4 and 6a on a hand-built lattice "mesh" (fmesher is not available here).
here <- normalizePath("."); source(file.path(here, "shims_pipeline.R"))
for (f in c("maps_utils.R", "maps_models.R", "maps_figures.R")) source(file.path(dirname(here), "R", f))
library(patchwork)
s <- synthetic_city(n = 1500L); coords <- s$coords
## lattice mesh: nodes every 1 km, each square split into two triangles
xs <- seq(-1, 31, by = 1); ys <- seq(-1, 26, by = 1); nx <- length(xs)
loc <- as.matrix(expand.grid(x = xs, y = ys)); id <- function(i, j) (j - 1) * nx + i
tv <- do.call(rbind, lapply(seq_len(length(ys) - 1), function(j) do.call(rbind, lapply(seq_len(nx - 1), function(i)
  rbind(c(id(i, j), id(i + 1, j), id(i, j + 1)), c(id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)))))))
mesh <- list(n = nrow(loc), loc = cbind(loc, 0), graph = list(tv = tv))
## a "posterior" for the field: smooth truth on the nodes plus noise growing with x
M <- 200L; f0 <- stats::qlogis(inv_logit(-0.5 + 1.6 * sin(loc[, 1] / 6) + 1.2 * cos(loc[, 2] / 5))) + 0.5
lat <- f0 + matrix(rnorm(nrow(loc) * M, 0, 0.15 + loc[, 1] / 40), nrow(loc), M)
ctx <- list(mesh = mesh, lat_field = lat, b0 = rnorm(M, -0.5, 0.05))
grid <- maps_grid(coords, n_long = 150L, mask_km = 1.5)
gi <- as.matrix(grid[grid$inside, c("x", "y")])
nn <- FNN::get.knnx(loc, gi, k = 1)$nn.index[, 1]
Ag <- Matrix::sparseMatrix(i = seq_len(nrow(gi)), j = nn, x = 1, dims = c(nrow(gi), nrow(loc)))
gs <- context_grid_stats(ctx, grid, Ag = Ag)
stopifnot(all(gs$pi_q05 <= gs$pi_mean + 1e-12), all(gs$pi_mean <= gs$pi_q95 + 1e-12),
          stats::cor(gs$x, gs$pi_sd) > 0.3)
cat("ok   grid stats ordered and s.d. grows with x as built\n")
An <- Matrix::sparseMatrix(i = seq_len(nrow(coords)), j = FNN::get.knnx(loc, coords, k = 1)$nn.index[, 1],
                           x = 1, dims = c(nrow(coords), nrow(loc)))
Pi <- inv_logit(sweep(as.matrix(An %*% lat), 2, ctx$b0, "+"))
pg <- bfair_peer_graph(cbind(s$Fc, s$Fd), k = 15L)
cert <- edge_sign_certainty(Pi, pg)
r4 <- fig4_context(gs, coords, cert, pg$w, file.path(here, "out_fig4_test.pdf"))
print(r4)
r6 <- fig6a_mesh(mesh, coords, file.path(here, "out_fig6a_test.pdf")); print(r6)
cat("ok   figures 4 and 6a written\n")
