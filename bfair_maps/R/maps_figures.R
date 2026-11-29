# R/maps_figures.R
# Map figures. Each function writes one PDF and returns the numbers it
# plotted, which the drivers write to CSV.
#   fig0_complaint()        what the regulator sees first
#   fig1_residualisation()  raw against residualised merit
#   fig2_peers()            who counts as a peer, in space
#   fig3_disparity()        where the directional disparity sits
#   fig4_context()          the protected-context surface and its uncertainty
#   fig5_fairworlds()       the spatial term of each declared fair world
#   fig6a_mesh()            SPDE mesh with data locations

div_fill <- function(lim, name) ggplot2::scale_fill_distiller(
  palette = "RdBu", direction = -1, limits = c(-lim, lim), oob = scales::squish, name = name)
div_col <- function(lim, name) ggplot2::scale_colour_distiller(
  palette = "RdBu", direction = -1, limits = c(-lim, lim), oob = scales::squish, name = name)
#' Map axes in km from the south-west corner of the study region. The drivers
#' set options(bfair_maps.origin = c(min easting, min northing)); the data are
#' not shifted, only the axis labels.
map_axes <- function() {
  o <- getOption("bfair_maps.origin", c(0, 0))
  shifted <- any(o != 0)
  br <- function(k) function(lim) { b <- pretty(lim - o[k], n = 4); b[b >= lim[1] - o[k] & b <= lim[2] - o[k]] + o[k] }
  list(ggplot2::scale_x_continuous(breaks = br(1), labels = function(b) format(round(b - o[1], 6), trim = TRUE)),
       ggplot2::scale_y_continuous(breaks = br(2), labels = function(b) format(round(b - o[2], 6), trim = TRUE)),
       ggplot2::labs(x = if (shifted) "km east of the western edge" else "easting (km)",
                     y = if (shifted) "km north of the southern edge" else "northing (km)"))
}

unit_means <- function(v, unit_id, n_units) {
  s <- rowsum(v, unit_id, reorder = TRUE)
  out <- rep(NA_real_, n_units); idx <- as.integer(rownames(s))
  out[idx] <- s[, 1] / tabulate(unit_id, n_units)[idx]
  out
}

fig1_residualisation <- function(units, unit_id, Z, R, pi_bar, grid, xi_grid,
                                 feature, file, labels = NULL, k_moran = 8L,
                                 point_size = 0.7) {
  stopifnot(identical(colnames(Z), colnames(R)), feature %in% colnames(Z))
  lab <- function(k) if (!is.null(labels) && !is.null(labels[[k]])) labels[[k]] else k
  nu <- nrow(units); uxy <- as.matrix(units[, c("x", "y")])

  ## diagnostics for every feature ------------------------------------------
  diag <- do.call(rbind, lapply(colnames(Z), function(k) {
    zr <- unit_means(Z[, k], unit_id, nu); zt <- unit_means(R[, k], unit_id, nu)
    data.frame(feature = k, label = lab(k),
               moran_raw = morans_I(zr, uxy, k_moran),
               moran_resid = morans_I(zt, uxy, k_moran),
               cor_pi_raw = stats::cor(Z[, k], pi_bar),
               cor_pi_resid = stats::cor(R[, k], pi_bar),
               share_removed = stats::var(Z[, k] - R[, k]) / stats::var(Z[, k]))
  }))

  ## panels (a)-(c) for the chosen feature -----------------------------------
  ua <- data.frame(units[, c("x", "y")], raw = unit_means(Z[, feature], unit_id, nu),
                   res = unit_means(R[, feature], unit_id, nu))
  ua <- ua[is.finite(ua$raw), ]
  gi <- grid[grid$inside, c("x", "y")]; gi$xi <- xi_grid[, feature]
  L <- stats::quantile(abs(c(ua$raw, ua$res, gi$xi)), 0.98, names = FALSE)
  nm <- "standardised\nunits"
  pa <- ggplot2::ggplot(ua, ggplot2::aes(x, y, colour = raw)) +
    ggplot2::geom_point(size = point_size, shape = 16) + div_col(L, nm) +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  pb <- ggplot2::ggplot(gi, ggplot2::aes(x, y, fill = xi)) + ggplot2::geom_raster() +
    div_fill(L, nm) + ggplot2::coord_equal() + map_axes() + theme_maps()
  pc <- ggplot2::ggplot(ua, ggplot2::aes(x, y, colour = res)) +
    ggplot2::geom_point(size = point_size, shape = 16) + div_col(L, nm) +
    ggplot2::coord_equal() + map_axes() + theme_maps()

  ## panel (d): before and after, all features --------------------------------
  dl <- rbind(
    data.frame(label = diag$label, measure = "Moran's I (unit means)",
               raw = diag$moran_raw, resid = diag$moran_resid),
    data.frame(label = diag$label, measure = "Correlation with protected context",
               raw = diag$cor_pi_raw, resid = diag$cor_pi_resid))
  dl$label <- factor(dl$label, levels = rev(unique(diag$label)))
  pd <- ggplot2::ggplot(dl, ggplot2::aes(y = label)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(x = raw, xend = resid, yend = label),
                          colour = "grey40", linewidth = 0.4,
                          arrow = grid::arrow(length = grid::unit(1.5, "mm"))) +
    ggplot2::geom_point(ggplot2::aes(x = raw, shape = "raw"), size = 1.6) +
    ggplot2::geom_point(ggplot2::aes(x = resid, shape = "residualised"), size = 1.6) +
    ggplot2::scale_shape_manual(values = c(raw = 1, residualised = 16), name = NULL) +
    ggplot2::facet_wrap(~ measure, scales = "free_x") +
    ggplot2::labs(x = NULL, y = NULL) + theme_maps() +
    ggplot2::theme(legend.position = "bottom")

  p <- ((pa | pb | pc) + patchwork::plot_layout(guides = "collect")) / pd +
    patchwork::plot_layout(heights = c(1.6, 1))
  ggplot2::ggsave(file, tag_panels(p), width = 7, height = 6.5)
  invisible(diag)
}

fig2_peers <- function(graphs, coords, pi_bar, file, unit_id = NULL, near_km = 1,
                       focal_q = c(0.1, 0.5, 0.9), bg = NULL, seed = 1L,
                       n_random = 200000L) {
  coords <- as.matrix(coords); n <- nrow(coords)
  rp <- random_pairs(n, n_random, seed)
  all_g <- c(graphs, list(`Random pairs` = rp))
  summ <- do.call(rbind, lapply(names(all_g), function(nm)
    data.frame(graph = nm, t(peer_space_summary(all_g[[nm]], coords, pi_bar,
                                                unit_id, near_km)))))

  ## (a) weighted ECDF of geographic peer distance ---------------------------
  dist_of <- function(g) sqrt(rowSums((coords[g$i, , drop = FALSE] -
                                       coords[g$j, , drop = FALSE])^2))
  dmax <- stats::quantile(dist_of(rp), 0.99, names = FALSE)
  at <- seq(0, dmax, length.out = 400L)
  ec <- do.call(rbind, lapply(names(all_g), function(nm) {
    g <- all_g[[nm]]
    data.frame(graph = nm, d = at, F = wecdf_at(dist_of(g), g$w / sum(g$w), at))
  }))
  ec$graph <- factor(ec$graph, levels = names(all_g))
  med <- data.frame(graph = factor(summ$graph, levels = names(all_g)), m = summ$w_median_km)
  pal <- stats::setNames(c("#B2182B", "#2166AC", "grey55", "#1B7837")[seq_along(all_g)],
                         names(all_g))
  pa <- ggplot2::ggplot(ec, ggplot2::aes(d, F, colour = graph)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_vline(data = med, ggplot2::aes(xintercept = m, colour = graph),
                        linetype = "dashed", linewidth = 0.3, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = pal, name = NULL) +
    ggplot2::labs(x = "distance between peers (km)",
                  y = "cumulative share of peer weight") +
    theme_maps() + ggplot2::theme(legend.position = c(0.72, 0.25))

  ## (b) peers of three focal individuals, under each graph -------------------
  focal <- vapply(focal_q, function(q)
    which.min(abs(pi_bar - stats::quantile(pi_bar, q, names = FALSE))), integer(1))
  seg <- do.call(rbind, lapply(names(graphs), function(nm) {
    g <- graphs[[nm]]
    do.call(rbind, lapply(seq_along(focal), function(f) {
      e <- which(g$i == focal[f] | g$j == focal[f])
      if (!length(e)) return(NULL)
      other <- ifelse(g$i[e] == focal[f], g$j[e], g$i[e])
      data.frame(graph = nm, focal = sprintf("context quantile %.1f", focal_q[f]),
                 x = unname(coords[focal[f], 1]), y = unname(coords[focal[f], 2]),
                 xend = unname(coords[other, 1]), yend = unname(coords[other, 2]),
                 w = g$w[e] / max(g$w[e]), row.names = NULL)
    }))
  }))
  seg$graph <- factor(seg$graph, levels = names(graphs))
  fpts <- unique(seg[, c("graph", "focal", "x", "y")])
  pb <- ggplot2::ggplot()
  if (!is.null(bg))
    pb <- pb + ggplot2::geom_raster(data = bg, ggplot2::aes(x, y, fill = value), alpha = 0.55) +
      ggplot2::scale_fill_viridis_c(name = expression(bar(pi)(s)), limits = c(0, 1))
  pb <- pb +
    ggplot2::geom_segment(data = seg, ggplot2::aes(x, y, xend = xend, yend = yend,
                                                   colour = focal, alpha = w),
                          linewidth = 0.35) +
    ggplot2::geom_point(data = seg, ggplot2::aes(xend, yend, colour = focal), size = 0.6) +
    ggplot2::geom_point(data = fpts, ggplot2::aes(x, y), shape = 21, fill = "white",
                        colour = "black", size = 2) +
    ggplot2::scale_colour_manual(values = c("#E66101", "#5E3C99", "#1B9E77"), name = NULL) +
    ggplot2::scale_alpha(range = c(0.25, 1), guide = "none") +
    ggplot2::facet_wrap(~ graph) + ggplot2::coord_equal() + map_axes() + theme_maps() +
    ggplot2::theme(legend.position = "bottom")

  p <- pa / pb + patchwork::plot_layout(heights = c(0.8, 1.2))
  ggplot2::ggsave(file, tag_panels(p), width = 7, height = 7.5)
  invisible(summ)
}

fig3_disparity <- function(coords, O, p0, Pi, pg, U, file, cell_km = 2, n_min = 30L,
                           incident = NULL, eta = 0, area = NULL, block = 50L) {
  ca <- assign_cells(coords, cell_km)
  units <- list(cell = ca$id); if (!is.null(area)) units$area <- area
  sh <- disparity_shares(O, p0, Pi, pg, units, incident = incident, eta = eta,
                         block = block)
  Tm <- sh$T_dir
  summarise <- function(part, ids) {
    ob <- sh$parts[[part]]$obs; ex <- sh$parts[[part]]$exp
    lr <- local_reference(O, p0, rowMeans(Pi), pg, ids, U, eta, block)
    data.frame(unit = seq_len(nrow(ob)), n = tabulate(ids, nrow(ob)),
               obs_pct = 100 * rowMeans(sweep(ob, 2L, Tm, "/")),
               exp_pct = 100 * rowMeans(sweep(ex, 2L, Tm, "/")),
               excess_pct = 100 * rowMeans(sweep(ob - ex, 2L, Tm, "/")),
               pr_excess_pos = rowMeans(ob > ex),
               z_local = lr$z, p_local_upper = lr$p_upper)
  }
  cells <- cbind(ca$units[, c("x", "y")], summarise("cell", ca$id))
  areas <- if (!is.null(area)) summarise("area", area) else NULL

  d <- cells[cells$n >= n_min, ]
  Le <- max(abs(d$excess_pct)); Lz <- min(4, max(abs(d$z_local), na.rm = TRUE))
  tile <- ggplot2::geom_tile(width = cell_km, height = cell_km)
  pa <- ggplot2::ggplot(d, ggplot2::aes(x, y, fill = obs_pct)) + tile +
    ggplot2::scale_fill_viridis_c(option = "magma", direction = -1,
                                  name = "% of\nobserved\nfunctional") +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  pb <- ggplot2::ggplot(d, ggplot2::aes(x, y, fill = excess_pct)) + tile +
    div_fill(Le, "observed minus\nfair world\n(% of functional)") +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  pc <- ggplot2::ggplot(d, ggplot2::aes(x, y, fill = z_local)) + tile +
    div_fill(Lz, "standardised\nlocal excess") +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  pd <- ggplot2::ggplot(d, ggplot2::aes(exp_pct, obs_pct, colour = z_local)) +
    ggplot2::geom_abline(linetype = "dashed", colour = "grey50") +
    ggplot2::geom_point(size = 1) + div_col(Lz, "standardised\nlocal excess") +
    ggplot2::labs(x = "fair-world expectation (% of functional)",
                  y = "observed (% of functional)") + theme_maps()
  p <- (pa | pb) / (pc | pd)
  ggplot2::ggsave(file, tag_panels(p), width = 7.5, height = 7)
  invisible(list(cells = cells, areas = areas,
                 T_dir_mean = mean(Tm), T_exp_mean = mean(sh$T_exp)))
}

fig4_context <- function(gs, coords, cert, w, file, n_pts = 1500L, seed = 1L,
                         threshold = 0.9) {
  set.seed(seed)
  s <- sample.int(nrow(coords), min(n_pts, nrow(coords)))
  pts <- data.frame(x = coords[s, 1], y = coords[s, 2])
  pa <- ggplot2::ggplot(gs, ggplot2::aes(x, y, fill = pi_mean)) + ggplot2::geom_raster() +
    ggplot2::scale_fill_viridis_c(name = "posterior\nmean", limits = c(0, 1)) +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  pb <- ggplot2::ggplot(gs, ggplot2::aes(x, y, fill = pi_sd)) + ggplot2::geom_raster() +
    ggplot2::geom_point(data = pts, ggplot2::aes(x, y), inherit.aes = FALSE,
                        size = 0.05, alpha = 0.25, colour = "grey20") +
    ggplot2::scale_fill_viridis_c(option = "inferno", direction = -1,
                                  name = "posterior\ns.d.") +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  wn <- w / sum(w)
  uncertain <- sum(wn[cert < threshold])
  at <- seq(max(0, min(cert)), 1, length.out = 300L)
  cu <- data.frame(c = at, F = wecdf_at(cert, wn, at))
  pc <- ggplot2::ggplot(cu, ggplot2::aes(c, F)) +
    ggplot2::geom_step(linewidth = 0.6) +
    ggplot2::geom_vline(xintercept = threshold, linetype = "dashed", linewidth = 0.3) +
    ggplot2::annotate("text", x = threshold - 0.01, y = min(0.95, uncertain + 0.15), hjust = 1,
                      size = 2.8, label = sprintf("%.1f%% of peer weight\nbelow %.2f",
                                                  100 * uncertain, threshold)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "posterior probability that the pair's context ordering\nis the ordering at the posterior mean",
                  y = "cumulative share\nof peer weight") + theme_maps()
  p <- (pa | pb) / pc + patchwork::plot_layout(heights = c(1.3, 0.7))
  ggplot2::ggsave(file, tag_panels(p), width = 7, height = 6.5)
  invisible(c(share_weight_uncertain = uncertain,
              mean_post_sd_grid = mean(gs$pi_sd),
              median_cert = wquantile(cert, wn, 0.5)))
}

fig5_fairworlds <- function(grid, comps, stats, file, declared_r = NULL,
                            pi_full = NULL, contour_levels = 0.5) {
  gi <- grid[grid$inside, c("x", "y")]
  lab <- function(r) {
    s <- stats[stats$r == r, ]
    sprintf("r = %d%s\ncorr with context %.2f, spatial share %.0f%%", r,
            if (!is.null(declared_r) && r == declared_r) " (declared)" else "",
            s$cor_pi, 100 * s$share_spatial)
  }
  d <- do.call(rbind, lapply(names(comps), function(r)
    data.frame(gi, value = comps[[r]], panel = lab(as.integer(r)))))
  d$panel <- factor(d$panel, levels = vapply(as.integer(names(comps)), lab, ""))
  L <- stats::quantile(abs(d$value), 0.99, names = FALSE)
  p <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_raster(ggplot2::aes(fill = value)) +
    div_fill(L, "spatial term of\nthe fair world\n(log-odds)")
  if (!is.null(pi_full))
    p <- p + ggplot2::geom_contour(data = pi_full, ggplot2::aes(x, y, z = value),
                                   breaks = contour_levels, colour = "black",
                                   linewidth = 0.25, inherit.aes = FALSE)
  p <- p + ggplot2::facet_wrap(~ panel, ncol = 2) + ggplot2::coord_equal() +
    map_axes() + theme_maps()
  ggplot2::ggsave(file, p, width = 7, height = 1 + 3.2 * ceiling(length(comps) / 2))
  invisible(stats)
}

# ------------------------------------------------------------------------------
# Figure 6a. The SPDE mesh
# ------------------------------------------------------------------------------
fig6a_mesh <- function(mesh, coords, file, n_pts = 6000L, seed = 1L) {
  tv <- mesh$graph$tv; loc <- mesh$loc[, 1:2]
  e <- rbind(tv[, 1:2], tv[, 2:3], tv[, c(3, 1)])
  e <- unique(cbind(pmin(e[, 1], e[, 2]), pmax(e[, 1], e[, 2])))
  seg <- data.frame(x = loc[e[, 1], 1], y = loc[e[, 1], 2],
                    xend = loc[e[, 2], 1], yend = loc[e[, 2], 2])
  set.seed(seed); s <- sample.int(nrow(coords), min(n_pts, nrow(coords)))
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = seg, ggplot2::aes(x, y, xend = xend, yend = yend),
                          linewidth = 0.08, colour = "grey35") +
    ggplot2::geom_point(data = data.frame(x = coords[s, 1], y = coords[s, 2]),
                        ggplot2::aes(x, y), size = 0.15, colour = "#B2182B", alpha = 0.5) +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  ggplot2::ggsave(file, p, width = 6.5, height = 6.5)
  invisible(c(nodes = mesh$n, triangles = nrow(tv)))
}

fig0_complaint <- function(coords, O, pi_bar, gs, file, cell_km = 2, n_min = 30L,
                           group = NULL, outcome_label = "adverse outcome",
                           context_label = "protected context", n_bins = 10L,
                           unit_label = "cases", all_label = "all cases", height = 6.4) {
  coords <- as.matrix(coords)
  ca <- assign_cells(coords, cell_km)
  cells <- ca$units
  cells$rate <- 100 * as.numeric(rowsum(O, ca$id, reorder = TRUE)) / cells$n
  cells$pi <- as.numeric(rowsum(pi_bar, ca$id, reorder = TRUE)) / cells$n
  d <- cells[cells$n >= n_min, ]
  w <- d$n / sum(d$n)
  wcor <- sum(w * (d$rate - sum(w * d$rate)) * (d$pi - sum(w * d$pi))) /
    sqrt(sum(w * (d$rate - sum(w * d$rate))^2) * sum(w * (d$pi - sum(w * d$pi))^2))

  ## (c) outcome rate by decile of protected context ----------------------------
  br <- unique(stats::quantile(pi_bar, seq(0, 1, length.out = n_bins + 1L), names = FALSE))
  bin <- cut(pi_bar, br, include.lowest = TRUE, labels = FALSE)
  curve_of <- function(keep, lab) {
    b <- bin[keep]; o <- O[keep]; p <- pi_bar[keep]
    k <- sort(unique(b))
    data.frame(series = lab, bin = k,
               pi = vapply(k, function(j) mean(p[b == j]), 0),
               rate = vapply(k, function(j) 100 * mean(o[b == j]), 0),
               n = vapply(k, function(j) sum(b == j), 0))
  }
  cv <- curve_of(rep(TRUE, length(O)), "all")
  if (!is.null(group)) {
    group <- as.factor(group)
    for (g in levels(group)) {
      keep <- !is.na(group) & group == g
      if (sum(keep) >= 10L * n_bins) cv <- rbind(cv, curve_of(keep, g))
    }
  }
  cv$series <- factor(cv$series, levels = unique(cv$series))

  tile <- ggplot2::geom_tile(width = cell_km, height = cell_km)
  pa <- ggplot2::ggplot(d, ggplot2::aes(x, y, fill = rate)) + tile +
    ggplot2::scale_fill_viridis_c(option = "magma", direction = -1,
                                  name = sprintf("%s\n(%% of cases)", outcome_label)) +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  pb <- if (!is.null(gs)) {
    ggplot2::ggplot(gs, ggplot2::aes(x, y, fill = pi_mean)) + ggplot2::geom_raster()
  } else {
    ggplot2::ggplot(d, ggplot2::aes(x, y, fill = pi)) + tile
  }
  pb <- pb + ggplot2::scale_fill_viridis_c(option = "viridis", limits = c(0, 1),
                                           name = sprintf("%s\n(posterior mean)", context_label)) +
    ggplot2::coord_equal() + map_axes() + theme_maps()
  series_lab <- c(all = all_label)
  cv$series <- factor(cv$series, levels = levels(cv$series),
                      labels = ifelse(levels(cv$series) == "all", all_label, levels(cv$series)))
  others <- setdiff(levels(cv$series), all_label)
  pal <- c(stats::setNames("black", all_label),
           stats::setNames(c("#B2182B", "#2166AC", "#1B7837", "grey50")[seq_along(others)], others))
  ## x axis: the ten groups evenly spaced, labelled by their mean context
  xb <- cv[cv$series == all_label, ]; xb <- xb[order(xb$bin), ]
  pc <- ggplot2::ggplot(cv, ggplot2::aes(bin, rate, colour = series)) +
    ggplot2::geom_line(linewidth = 0.5) + ggplot2::geom_point(ggplot2::aes(size = n)) +
    ggplot2::scale_colour_manual(values = pal, name = NULL) +
    ggplot2::scale_size_area(max_size = 2.4, guide = "none") +
    ggplot2::scale_x_continuous(breaks = xb$bin, labels = sprintf("%d\n%.2f", xb$bin, xb$pi),
                                expand = ggplot2::expansion(add = 0.4)) +
    ggplot2::labs(x = sprintf("tenth of %s, lowest to highest (with its mean %s)",
                              unit_label, context_label),
                  y = sprintf("%s (%%)", outcome_label)) + theme_maps() +
    ggplot2::theme(legend.position = if (length(others)) "right" else "none")
  p <- ((pa | pb) / pc) + patchwork::plot_layout(heights = c(1.25, 1))
  ggplot2::ggsave(file, tag_panels(p), width = 7.5, height = height)

  lo <- cv[cv$series == all_label, ]; lo <- lo[order(lo$bin), ]
  grp <- if (!is.null(group)) tapply(O, group, function(v) 100 * mean(v)) else NULL
  summ <- data.frame(n = length(O), rate_pct = 100 * mean(O),
                     cells_shown = nrow(d), cells_total = nrow(cells),
                     cell_km = cell_km, n_min = n_min,
                     rate_bottom_decile = lo$rate[1], rate_top_decile = lo$rate[nrow(lo)],
                     pi_bottom_decile = lo$pi[1], pi_top_decile = lo$pi[nrow(lo)],
                     wcor_cells_rate_pi = wcor)
  if (!is.null(grp)) summ <- cbind(summ, t(stats::setNames(as.numeric(grp),
                                                          paste0("rate_", make.names(names(grp))))))
  invisible(list(summary = summ, curve = cv, cells = cells))
}
