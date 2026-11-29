#!/usr/bin/env Rscript
# run_maps_sim.R
# Recovery of the location effect in one simulated city (Appendix C).
# Uses the simulation's generator and residualiser; run in a fresh R session.
#   MAPS_SIM_DIR    folder of bfair_simulation                  default: ../bfair_simulation
#   MAPS_SIM_OUT    output folder                                default: <sim>/output/figures_maps
#   MAPS_SIM_SEED   replicate index passed to seed_for()        default 1

MAPS_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  d <- if (length(f)) dirname(normalizePath(f[1])) else NULL
  for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) d <- c(d, dirname(normalizePath(fr$ofile)))
  d <- c(d, getwd())
  hit <- Filter(function(x) file.exists(file.path(x, "R", "maps_driver.R")), d)
  if (!length(hit)) stop("Run this script from the bfair_maps folder or source() it by full path.")
  hit[[1]]
})
source(file.path(MAPS_DIR, "R", "maps_driver.R"))
SIM_DIR <- normalizePath(path.expand(mopt("MAPS_SIM_DIR",
  file.path(dirname(MAPS_DIR), "bfair_simulation"))), mustWork = TRUE)
if (exists("CFG", envir = globalenv()) && !is.null(get("CFG", envir = globalenv())$outcome_primary))
  stop("An application CFG is loaded. Run run_maps_sim.R in a fresh R session.", call. = FALSE)

## 00_setup.R creates output folders relative to the working directory.
old_wd <- setwd(tempdir())
for (f in c("00_setup.R", "01_bfair_core.R", "02_dgp.R")) source(file.path(SIM_DIR, "R", f))
setwd(old_wd)
source_maps(MAPS_DIR)
OUT <- path.expand(mopt("MAPS_SIM_OUT", file.path(SIM_DIR, "output", "figures_maps")))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

rep_id <- as.integer(mopt("MAPS_SIM_SEED", 1L))
seed <- seed_for(1L, rep_id, 1L)
dat <- simulate_bfair_data(n = 800L, delta = 0, rho_pi = 0.25, rho_f = 0.25, seed = seed)
backend <- if (HAS_INLA) "spde" else "gam"
if (!HAS_INLA) msg("INLA not installed: GAM backend (TEST ONLY, not the Part II residualiser).")
rs <- spatial_residualise(dat$F_raw, dat$coords, backend = backend)

true_loc <- scale(dat$F_raw - dat$F_resid_oracle, scale = FALSE)
est_loc  <- scale(dat$F_raw - rs$F_resid, scale = FALSE)
p <- ncol(true_loc)
stats_tab <- do.call(rbind, lapply(seq_len(p), function(k) data.frame(
  feature = sprintf("feature %d", k),
  r2_location = stats::cor(est_loc[, k], true_loc[, k])^2,
  rmse_location = sqrt(mean((est_loc[, k] - true_loc[, k])^2)),
  sd_true_location = stats::sd(true_loc[, k]),
  cor_merit_raw = stats::cor(dat$F_raw[, k], dat$M[, k]),
  cor_merit_resid = stats::cor(rs$F_resid[, k], dat$M[, k]),
  cor_context_raw = stats::cor(dat$F_raw[, k], dat$pi_true),
  cor_context_resid = stats::cor(rs$F_resid[, k], dat$pi_true))))

long <- do.call(rbind, lapply(seq_len(p), function(k) rbind(
  data.frame(x = dat$coords[, 1], y = dat$coords[, 2], value = true_loc[, k],
             feature = sprintf("feature %d", k), kind = "true location effect"),
  data.frame(x = dat$coords[, 1], y = dat$coords[, 2], value = est_loc[, k],
             feature = sprintf("feature %d", k), kind = "estimated location effect"))))
long$kind <- factor(long$kind, levels = c("true location effect", "estimated location effect"))
L <- stats::quantile(abs(long$value), 0.99, names = FALSE)
pa <- ggplot(long, aes(x, y, colour = value)) + geom_point(size = 0.9, shape = 16) +
  div_col(L, "location\neffect") + facet_grid(kind ~ feature) + coord_equal() +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "s1", y = "s2") + theme_maps()
sc <- do.call(rbind, lapply(seq_len(p), function(k) data.frame(
  true = true_loc[, k], est = est_loc[, k],
  feature = sprintf("feature~%d~~(R^2==%.2f)", k, stats_tab$r2_location[k]))))
pb <- ggplot(sc, aes(true, est)) + geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(size = 0.4, alpha = 0.5) +
  facet_wrap(~ feature, nrow = 1, labeller = label_parsed) + coord_equal() +
  labs(x = "true location effect", y = "estimated") + theme_maps()
pp <- pa / pb + plot_layout(heights = c(1.6, 1))
ggsave(file.path(OUT, sprintf("fig_maps6b_sim_trend_recovery%s.pdf",
                              if (backend == "gam") "_GAM_TEST" else "")),
       tag_panels(pp), width = 7, height = 7)
write.csv(stats_tab, file.path(OUT, "fig6b_sim_trend_recovery.csv"), row.names = FALSE)
write_manifest(file.path(OUT, "manifest_sim.txt"), c(
  sprintf("simulation code : %s (%s)", SIM_DIR, BFAIR_CODE_VERSION),
  sprintf("seed_for(1, %d, 1) = %d ; backend : %s", rep_id, seed, backend),
  "", utils::capture.output(print(stats_tab, digits = 3))))
msg("Done -> %s", normalizePath(OUT))
print(stats_tab, digits = 3)
