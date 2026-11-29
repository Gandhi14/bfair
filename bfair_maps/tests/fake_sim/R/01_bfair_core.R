spatial_residualise <- function(F_raw, coords, backend = "gam", ...) {
  F_res <- F_raw
  for (j in seq_len(ncol(F_raw))) {
    df <- data.frame(y = F_raw[, j], x1 = coords[, 1], x2 = coords[, 2])
    fit <- mgcv::gam(y ~ s(x1, x2, bs = "tp", k = 60), data = df, method = "REML")
    F_res[, j] <- F_raw[, j] - as.vector(stats::predict(fit))
  }
  list(F_resid = F_res, backend = "gam")
}
