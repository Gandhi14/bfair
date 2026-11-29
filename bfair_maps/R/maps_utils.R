# R/maps_utils.R
# Deterministic helpers for the map figures (no model fitting): grids,
# lattice basis at arbitrary points, Moran's I, weighted quantiles, cell
# assignment, per-unit shares of T_dir, local reference, edge sign certainty,
# peer distances and random pairs.

MAPS_VERSION <- "maps-2026-11-29b"

if (!exists("msg", mode = "function"))
  msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), sprintf(...), "\n", sep = "")
if (!exists("inv_logit", mode = "function"))
  inv_logit <- function(x) stats::plogis(pmax(pmin(x, 30), -30))

#' Figure theme: no in-plot titles (the caption carries the description);
#' panels are tagged (a), (b), ...
theme_maps <- function(base_size = 9) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(size = base_size - 2),
                   axis.title = ggplot2::element_text(size = base_size - 1),
                   strip.text = ggplot2::element_text(size = base_size - 1),
                   legend.title = ggplot2::element_text(size = base_size - 1),
                   legend.text = ggplot2::element_text(size = base_size - 2),
                   plot.tag = ggplot2::element_text(size = base_size, face = "bold"))
}
tag_panels <- function(p) p + patchwork::plot_annotation(tag_levels = "a",
                                                         tag_prefix = "(", tag_suffix = ")")

#' Regular square-cell lattice over the bounding box of coords. All lattice
#' points are returned (needed for contours); 'inside' marks those within
#' mask_km of an observation, which are the only ones drawn as a surface.
maps_grid <- function(coords, n_long = 220L, mask_km = 0.5) {
  coords <- as.matrix(coords)
  xr <- range(coords[, 1]); yr <- range(coords[, 2])
  step <- max(diff(xr), diff(yr)) / (n_long - 1L)
  g <- expand.grid(x = seq(xr[1], xr[2] + step / 2, by = step),
                   y = seq(yr[1], yr[2] + step / 2, by = step))
  dd <- FNN::get.knnx(coords, as.matrix(g), k = 1L)$nn.dist[, 1]
  g$inside <- dd <= mask_km
  attr(g, "step") <- step
  g
}

#' The fair-world basis of make_spatial_basis(), at new locations.
make_spatial_basis_at <- function(coords_fit, coords_new, n_axis,
                                  bandwidth_mult = 1.0, tol = 1e-7) {
  coords_fit <- as.matrix(coords_fit); coords_new <- as.matrix(coords_new)
  n_axis <- as.integer(n_axis)
  if (n_axis < 2L)
    return(list(fit = matrix(numeric(0), nrow(coords_fit), 0L),
                new = matrix(numeric(0), nrow(coords_new), 0L)))
  rx <- range(coords_fit[, 1]); ry <- range(coords_fit[, 2])
  knots <- as.matrix(expand.grid(x = seq(rx[1], rx[2], length.out = n_axis),
                                 y = seq(ry[1], ry[2], length.out = n_axis)))
  b <- bandwidth_mult * max(diff(rx), diff(ry)) / (n_axis - 1L)
  rbf <- function(X) {
    B <- matrix(0, nrow(X), nrow(knots))
    for (j in seq_len(nrow(knots)))
      B[, j] <- exp(-((X[, 1] - knots[j, 1])^2 + (X[, 2] - knots[j, 2])^2) / (2 * b^2))
    B
  }
  Bf  <- scale(rbf(coords_fit), center = TRUE, scale = FALSE)
  ctr <- attr(Bf, "scaled:center"); attr(Bf, "scaled:center") <- NULL
  qrB  <- qr(Bf, tol = tol)
  keep <- sort(qrB$pivot[seq_len(qrB$rank)])
  Bn <- sweep(rbf(coords_new), 2L, ctr, "-")
  Bf <- Bf[, keep, drop = FALSE]; Bn <- Bn[, keep, drop = FALSE]
  colnames(Bf) <- colnames(Bn) <- paste0("sb", seq_along(keep))
  if (exists("make_spatial_basis", mode = "function")) {
    ref <- make_spatial_basis(coords_fit, n_axis = n_axis,
                              bandwidth_mult = bandwidth_mult, tol = tol)
    if (!identical(dim(ref), dim(Bf)) || max(abs(unname(ref) - unname(Bf))) > 1e-10)
      stop("make_spatial_basis_at(): the rebuilt basis does not reproduce ",
           "make_spatial_basis(); the fair-world surface cannot be mapped.", call. = FALSE)
  }
  list(fit = Bf, new = Bn)
}

#' Global Moran's I with row-standardised k-nearest-neighbour weights
#' (W = n, so I = sum_i z_i zbar_N(i) / sum_i z_i^2 with z centred).
morans_I <- function(z, coords, k = 8L) {
  ok <- is.finite(z)
  z <- z[ok]; coords <- as.matrix(coords)[ok, , drop = FALSE]
  n <- length(z); k <- min(as.integer(k), n - 1L)
  nn <- FNN::get.knn(coords, k = k)$nn.index
  zc <- z - mean(z)
  sum(zc * rowMeans(matrix(zc[nn], n, k))) / sum(zc^2)
}

wquantile <- function(x, w, probs) {
  o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w)
  vapply(probs, function(p) x[which(cw >= p - 1e-12)[1]], numeric(1))
}
wecdf_at <- function(x, w, at) {
  o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w)
  k <- findInterval(at, x)
  c(0, cw)[k + 1L]
}

#' Square-cell partition with side cell_km. Returns the cell of each
#' observation, and each cell's centre and count.
assign_cells <- function(coords, cell_km, origin = apply(coords, 2, min)) {
  coords <- as.matrix(coords)
  ix <- floor((coords[, 1] - origin[1]) / cell_km)
  iy <- floor((coords[, 2] - origin[2]) / cell_km)
  key <- ix * 1e6 + iy
  lev <- sort(unique(key)); id <- match(key, lev)
  first <- match(seq_along(lev), id)
  cells <- data.frame(unit = seq_along(lev),
                      x = origin[1] + (ix[first] + 0.5) * cell_km,
                      y = origin[2] + (iy[first] + 0.5) * cell_km,
                      n = tabulate(id, length(lev)))
  list(id = id, units = cells, cell_km = cell_km)
}

#' Units x edges attribution matrix: each edge contributes half to the unit of
#' each endpoint (the convention of local_excess() in the SQF pipeline), so the
#' unit shares sum to the functional exactly.
edge_unit_matrix <- function(pg, unit_id, n_units) {
  E <- length(pg$i)
  Matrix::sparseMatrix(i = c(unit_id[pg$i], unit_id[pg$j]),
                       j = c(seq_len(E), seq_len(E)), x = 0.5,
                       dims = c(n_units, E))
}

#' Unit shares of the directional functional, by posterior draw.
#' @param units named list of integer unit-id vectors (length n each), one per
#'   partition (e.g. grid cells, tracts, precincts).
#' @return list with, per partition, obs and exp (units x M) and T_dir (length M).
disparity_shares <- function(O, p0, Pi, pg, units, incident = NULL, eta = 0,
                             block = 50L, check = TRUE) {
  stopifnot(eta < 1, length(O) == nrow(Pi), length(p0) == length(O))
  i <- pg$i; j <- pg$j; wn <- pg$w / sum(pg$w) * (1 - eta)
  same <- if (is.null(incident)) rep(FALSE, length(i)) else incident[i] == incident[j]
  qji <- ifelse(same, pmax(p0[j] - p0[i], 0), p0[j] * (1 - p0[i]))
  qij <- ifelse(same, pmax(p0[i] - p0[j], 0), p0[i] * (1 - p0[j]))
  dji <- O[j] * (1 - O[i]); dij <- O[i] * (1 - O[j])
  G <- lapply(units, function(u) edge_unit_matrix(pg, u, max(u)))
  M <- ncol(Pi)
  out <- lapply(G, function(g) list(obs = matrix(NA_real_, nrow(g), M),
                                    exp = matrix(NA_real_, nrow(g), M)))
  Tm <- numeric(M); Em <- numeric(M)
  for (mb in split(seq_len(M), ceiling(seq_len(M) / block))) {
    D  <- Pi[j, mb, drop = FALSE] - Pi[i, mb, drop = FALSE]
    A  <- abs(D) * wn
    ob <- A * ((D > 0) * dji + (D < 0) * dij)
    ex <- A * ((D > 0) * qji + (D < 0) * qij)
    Tm[mb] <- colSums(ob); Em[mb] <- colSums(ex)
    for (k in names(G)) {
      out[[k]]$obs[, mb] <- as.matrix(G[[k]] %*% ob)
      out[[k]]$exp[, mb] <- as.matrix(G[[k]] %*% ex)
    }
  }
  if (check) {
    for (k in names(out)) {
      if (max(abs(colSums(out[[k]]$obs) - Tm)) > 1e-10 * max(1, max(Tm)))
        stop("disparity_shares(): unit shares of partition '", k,
             "' do not sum to T_dir.", call. = FALSE)
    }
    if (exists("bfair_T_dir", mode = "function")) {
      for (m in unique(c(1L, M, sample.int(M, min(3L, M))))) {
        ref <- bfair_T_dir(O, Pi[, m], pg, eta)
        if (abs(Tm[m] - ref) > 1e-10 * max(1, abs(ref)))
          stop(sprintf("disparity_shares(): draw %d gives %.15g, bfair_T_dir() %.15g",
                       m, Tm[m], ref), call. = FALSE)
      }
    }
    if (is.null(incident) && exists("bfair_theta_design", mode = "function")) {
      ref <- bfair_theta_design(p0, Pi[, 1], pg, eta)
      if (abs(Em[1] - ref) > 1e-10 * max(1, abs(ref)))
        stop("disparity_shares(): fair-world expectation disagrees with ",
             "bfair_theta_design().", call. = FALSE)
    }
  }
  list(parts = out, T_dir = Tm, T_exp = Em)
}

#' Observed unit shares at the posterior-mean surface, against the same shares
#' under B outcome vectors drawn from the declared fair world with the audit's
#' own uniforms U (n x B; O* = 1{U < p0}, as in audit_outcome()).
local_reference <- function(O, p0, pi_bar, pg, unit_id, U, eta = 0, block = 50L) {
  i <- pg$i; j <- pg$j
  D <- pi_bar[j] - pi_bar[i]
  A <- abs(D) * pg$w / sum(pg$w) * (1 - eta)
  pos <- D > 0; neg <- D < 0
  G <- edge_unit_matrix(pg, unit_id, max(unit_id))
  share <- function(Om) {
    Oi <- Om[i, , drop = FALSE]; Oj <- Om[j, , drop = FALSE]
    as.matrix(G %*% (A * (pos * (Oj * (1 - Oi)) + neg * (Oi * (1 - Oj)))))
  }
  obs <- share(matrix(O, ncol = 1L))[, 1]
  B <- ncol(U); ref <- matrix(NA_real_, nrow(G), B)
  for (bb in split(seq_len(B), ceiling(seq_len(B) / block)))
    ref[, bb] <- share((U[, bb, drop = FALSE] < p0) * 1)
  mu <- rowMeans(ref); sdv <- apply(ref, 1L, stats::sd)
  z <- (obs - mu) / sdv; z[!is.finite(z)] <- NA_real_
  data.frame(unit = seq_len(nrow(G)), obs = obs, ref_mean = mu, ref_sd = sdv, z = z,
             p_upper = (1 + rowSums(ref >= obs)) / (B + 1))
}

#' For each peer edge, the posterior probability that sign(pi_j - pi_i) equals
#' its sign at the posterior-mean surface.
edge_sign_certainty <- function(Pi, pg, block = 50L) {
  i <- pg$i; j <- pg$j
  s0 <- sign(rowMeans(Pi)[j] - rowMeans(Pi)[i])
  M <- ncol(Pi); agree <- numeric(length(i))
  for (mb in split(seq_len(M), ceiling(seq_len(M) / block)))
    agree <- agree + rowSums(sign(Pi[j, mb, drop = FALSE] - Pi[i, mb, drop = FALSE]) == s0)
  agree / M
}

#' Geographic length of every edge, and summaries of a peer graph in space.
peer_space_summary <- function(pg, coords, pi_bar, unit_id = NULL, near_km = 1) {
  d <- sqrt(rowSums((coords[pg$i, , drop = FALSE] - coords[pg$j, , drop = FALSE])^2))
  w <- pg$w / sum(pg$w)
  c(n_edges = length(d),
    w_median_km = wquantile(d, w, 0.5),
    w_mean_km = sum(w * d),
    share_within_near_km = sum(w * (d <= near_km)),
    share_same_unit = if (is.null(unit_id)) NA_real_ else
      sum(w * (unit_id[pg$i] == unit_id[pg$j])),
    w_mean_abs_dpi = sum(w * abs(pi_bar[pg$j] - pi_bar[pg$i])))
}

#' Uniformly random pairs, as a reference with no merit information.
random_pairs <- function(n, n_pairs = 200000L, seed = 1L) {
  set.seed(seed)
  i <- sample.int(n, n_pairs, replace = TRUE); j <- sample.int(n, n_pairs, replace = TRUE)
  keep <- i != j
  list(i = pmin(i, j)[keep], j = pmax(i, j)[keep], w = rep(1, sum(keep)))
}
