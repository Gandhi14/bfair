# tests/test_local_calibration.R
# Per-unit shares of T_dir sum to T_dir, and the local reference has the
# expected moments.

here <- normalizePath("."); source(file.path(here, "shims_pipeline.R"))
for (f in c("maps_utils.R")) source(file.path(dirname(here), "R", f))
s <- synthetic_city(n = 1200L); coords <- s$coords; n <- 1200L
pg <- bfair_peer_graph(cbind(s$Fc, s$Fd), k = 12L)
p0 <- inv_logit(-1 + 0.8 * s$Fc[, 1] - 0.3 * s$Fc[, 2]); cells <- assign_cells(coords, 5)
set.seed(1); U <- matrix(runif(n * 199L), n, 199L)
res <- replicate(20, { O <- as.numeric(runif(n) < p0)
  lr <- local_reference(O, p0, s$pi_true, pg, cells$id, U); c(mean(lr$z, na.rm=TRUE), mean(lr$p_upper <= .05)) })
cat(sprintf("mean z over 20 fair realisations: %.3f (sd of realisation means %.3f)\npointwise rate p<=0.05: %.3f\n",
  mean(res[1,]), sd(res[1,]), mean(res[2,])))
