#!/usr/bin/env Rscript
# run_maps_hmda.R
# Map figures for the HMDA audit. Run after run_hmda.R; reuses its code,
# data, declarations and output, refitting only outcome-free models.
# Set before source():
#   MAPS_HMDA_DIR   folder of bfair_hmda                        default: ../bfair_hmda
#   RUN_DATA, RUN_CENTROIDS   as for run_hmda.R
#   MAPS_FIGS       figures to draw (0 = what the regulator sees)  default 0:6
#   MAPS_FEATURE    feature shown in Figure 1                   default "log_income"
#   MAPS_CELL_KM    grid cell for Figures 0 and 3 (km)          default 3
#   MAPS_N_MIN      fewest applications in a drawn cell         default 20
#   MAPS_REFRESH    refit even if the cache exists              default FALSE
#   MAPS_QUICK      smoke test (M = 100, B = 49)                default FALSE
#   MAPS_NO_INLA    stand-in models, for testing only           default FALSE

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

## ---- the audit's own code and declarations -------------------------------------
APP_DIR <- normalizePath(path.expand(mopt("MAPS_HMDA_DIR",
  file.path(dirname(MAPS_DIR), "bfair_hmda"))), mustWork = TRUE)
old_wd <- setwd(APP_DIR)
for (f in c("00_config.R", "01_data.R", "02_context.R", "03_fair_world.R",
            "04_audit.R", "05_report.R")) source(file.path(APP_DIR, "R", f))
source_maps(MAPS_DIR)
QUICK <- isTRUE(mopt("MAPS_QUICK", FALSE)); NO_INLA <- isTRUE(mopt("MAPS_NO_INLA", FALSE))
dirs <- c(APP_DIR, dirname(APP_DIR), file.path(dirname(APP_DIR), "data"))
CFG$data_path <- if (exists("RUN_DATA")) normalizePath(path.expand(RUN_DATA)) else
  find_first(dirs, c("final_hdma_csv", "final_hdma.csv", "final_hmda*.csv"))
CFG$centroid_path <- if (exists("RUN_CENTROIDS")) normalizePath(path.expand(RUN_CENTROIDS)) else
  find_first(dirs, c("CenPop2020_Mean_TR17.txt", "*Gaz_tracts_17*.txt"))
if (is.na(CFG$data_path) || is.na(CFG$centroid_path))
  stop("Set RUN_DATA and RUN_CENTROIDS to the files used by run_hmda.R.", call. = FALSE)
if (exists("RUN_OUT")) CFG$out_dir <- RUN_OUT
if (QUICK) CFG <- apply_quick(CFG)
load_core(CFG)
if (!HAS_INLA && !NO_INLA)
  stop("INLA/fmesher not installed. MAPS_NO_INLA <- TRUE runs a TEST with stand-ins.", call. = FALSE)
OUT <- file.path(CFG$out_dir, "figures_maps"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
fig <- function(k, name) file.path(OUT, sprintf("fig_maps%s_hmda_%s.pdf", k, name))
prim <- sprintf("spatial r=%d", CFG$rank_primary)
msg("bfair_maps %s | HMDA | quick=%s | INLA=%s", MAPS_VERSION, QUICK, !NO_INLA)

audit_rds <- file.path(CFG$out_dir, "hmda_audit.rds")
audit <- if (file.exists(audit_rds)) readRDS(audit_rds) else NULL
if (is.null(audit)) msg("No %s: fair worlds will be refitted and not checked.", audit_rds)

## ---- data and the outcome-free models -------------------------------------------
dat <- load_hmda(CFG)
n <- length(dat$O)
options(bfair_maps.origin = apply(dat$coords, 2, min))   # axis labels only
cache <- file.path(OUT, sprintf("maps_cache_hmda%s.rds", if (QUICK) "_quick" else ""))
grid <- maps_grid(dat$coords, n_long = 220L, mask_km = mopt("MAPS_MASK_KM", 1.5))
if (file.exists(cache) && !isTRUE(mopt("MAPS_REFRESH", FALSE))) {
  msg("Using cached refits: %s", cache); C <- readRDS(cache)
} else if (!NO_INLA) {
  mesh <- make_mesh_km(dat$coords, CFG)
  msg("Mesh: %d nodes", mesh$n)
  rs <- maps_residualise_spde(dat$Fc, dat$coords, CFG, mesh)
  cx <- maps_fit_context(y = dat$tracts$y_min, Ntrials = dat$tracts$N,
                         loc = as.matrix(dat$tracts[, c("x", "y")]), mesh = mesh, cfg = CFG)
  C <- list(mesh = mesh, rs = rs, cx = cx, xi_grid = xi_on_grid(rs, mesh, grid),
            gs = context_grid_stats(cx, grid))
  saveRDS(C, cache)
} else {
  rs <- maps_residualise_gam(dat$Fc, dat$coords, grid)
  cx <- fit_context_standin(dat$tracts, CFG)
  C <- list(mesh = NULL, rs = rs, cx = list(Pi = cx$Pi_t), xi_grid = rs$xi_grid, gs = NULL)
}
Pi <- C$cx$Pi[dat$tract_index, , drop = FALSE]
pi_bar <- rowMeans(Pi)
F     <- cbind(C$rs$F_resid, dat$Fd)                  # as run_hmda.R
F_raw <- cbind(scale(dat$Fc), dat$Fd)                 # as run_hmda.R (sensitivity)
if (any(vapply(2:5, want, TRUE))) {                  # Figures 0, 1, 6 need no graph
  pg     <- build_peer_graph(F, CFG)
  pg_raw <- build_peer_graph(F_raw, CFG)
  msg("Peer graphs: residualised %d edges, raw %d edges", pg$n_edges, pg_raw$n_edges)
}
bg <- if (!is.null(C$gs)) data.frame(x = C$gs$x, y = C$gs$y, value = C$gs$pi_mean) else NULL
res_out <- list()

## ---- Figure 0: what the regulator is shown ----------------------------------------------
if (want(0)) {
  ## every applicant in the extract is a minority applicant: one curve, no groups
  r0 <- fig0_complaint(dat$coords, dat$O, pi_bar, C$gs, fig(0, "complaint"),
                       cell_km = mopt("MAPS_CELL_KM", 3), n_min = mopt("MAPS_N_MIN", 20L),
                       group = NULL, outcome_label = "denial rate",
                       context_label = "resident minority share",
                       unit_label = "applications", all_label = "all applications", height = 6.6)
  res_out$fig0 <- r0$summary
  write.csv(r0$summary, file.path(OUT, "fig0_hmda_complaint.csv"), row.names = FALSE)
  write.csv(r0$curve, file.path(OUT, "fig0_hmda_complaint_curve.csv"), row.names = FALSE)
  write.csv(r0$cells, file.path(OUT, "fig0_hmda_complaint_cells.csv"), row.names = FALSE)
}

## ---- Figure 1: raw versus residualised merit ------------------------------------------
if (want(1)) {
  labels <- list(log_income = "log income", dti = "debt-to-income", cltv = "combined LTV",
                 log_loan = "log loan amount", log_value = "log property value")
  res_out$fig1 <- fig1_residualisation(dat$tracts, dat$tract_index, C$rs$Z, C$rs$F_resid,
                                       pi_bar, grid, C$xi_grid,
                                       feature = mopt("MAPS_FEATURE", "log_income"),
                                       file = fig(1, "residualisation"), labels = labels)
  write.csv(res_out$fig1, file.path(OUT, "fig1_hmda_residualisation.csv"), row.names = FALSE)
}

## ---- Figure 2: who counts as a peer --------------------------------------------------
if (want(2)) {
  res_out$fig2 <- fig2_peers(list(`Residualised merit (audit)` = pg, `Raw merit` = pg_raw),
                             dat$coords, pi_bar, fig(2, "peers"),
                             unit_id = dat$tract_index, near_km = 1, bg = bg,
                             seed = CFG$seed)
  write.csv(res_out$fig2, file.path(OUT, "fig2_hmda_peers.csv"), row.names = FALSE)
}

## ---- Figure 3: where the disparity sits ----------------------------------------------
if (want(3)) {
  p0 <- audit$res$p0[[prim]]
  if (is.null(p0)) p0 <- fit_fair_world(dat$O, F, dat$coords, CFG$rank_primary, CFG)$p0
  set.seed(CFG$seed + 7L)                                   # as run_hmda.R
  U <- matrix(stats::runif(n * CFG$B), n, CFG$B)
  r3 <- fig3_disparity(dat$coords, dat$O, p0, Pi, pg, U, fig(3, "disparity"),
                       cell_km = mopt("MAPS_CELL_KM", 3), n_min = mopt("MAPS_N_MIN", 20L),
                       incident = NULL, eta = CFG$eta, area = dat$tract_index)
  write.csv(r3$cells, file.path(OUT, "fig3_hmda_cells.csv"), row.names = FALSE)
  write.csv(cbind(dat$tracts[, c("GEOID", "x", "y")], r3$areas),
            file.path(OUT, "fig3_hmda_tracts.csv"), row.names = FALSE)
  res_out$fig3 <- r3[c("T_dir_mean", "T_exp_mean")]
}

## ---- Figure 4: uncertainty in the protected context ------------------------------------
if (want(4) && !is.null(C$gs)) {
  cert <- edge_sign_certainty(Pi, pg)
  res_out$fig4 <- fig4_context(C$gs, dat$coords, cert, pg$w, fig(4, "context"))
  write.csv(t(res_out$fig4), file.path(OUT, "fig4_hmda_context.csv"), row.names = FALSE)
} else if (want(4)) msg("Figure 4 needs INLA; skipped.")

## ---- Figure 5: what each declared fair world absorbs ------------------------------------
if (want(5)) {
  fws <- fair_worlds_cached(dat$O, F, dat$coords, CFG,
                            file.path(OUT, sprintf("maps_fw_hmda%s.rds",
                                                   if (QUICK) "_quick" else "")),
                            refresh = isTRUE(mopt("MAPS_REFRESH", FALSE)))
  comps <- list(); st <- list()
  for (r in CFG$ranks) {
    fw <- fws[[as.character(r)]]
    lab <- sprintf("spatial r=%d", r)
    dp <- check_p0(fw$p0, audit$res$p0[[lab]], lab)
    comps[[as.character(r)]] <- fair_world_on_grid(fw, dat$coords, grid)
    st[[as.character(r)]] <- data.frame(r = r, cor_pi = stats::cor(fw$spatial, pi_bar),
      share_spatial = stats::var(fw$spatial) / stats::var(fw$g + fw$spatial),
      t(dp), converged = fw$converged)
  }
  st <- do.call(rbind, st)
  pi_full <- NULL
  if (!is.null(C$gs)) {
    pi_full <- grid[, c("x", "y")]; pi_full$value <- NA_real_
    pi_full$value[grid$inside] <- C$gs$pi_mean
  }
  res_out$fig5 <- fig5_fairworlds(grid, comps, st, fig(5, "fairworlds"),
                                  declared_r = CFG$rank_primary, pi_full = pi_full,
                                  contour_levels = stats::median(pi_bar))
  write.csv(st, file.path(OUT, "fig5_hmda_fairworlds.csv"), row.names = FALSE)
}

## ---- Figure 6a: the mesh -------------------------------------------------------------------
if (want(6) && !is.null(C$mesh)) {
  res_out$fig6 <- fig6a_mesh(C$mesh, dat$coords, fig("6a", "mesh"))
  write.csv(t(res_out$fig6), file.path(OUT, "fig6a_hmda_mesh.csv"), row.names = FALSE)
}

write_manifest(file.path(OUT, "manifest_hmda.txt"), c(
  sprintf("audit code : %s (%s)", APP_DIR, APP_VERSION),
  sprintf("audit rds  : %s", if (is.null(audit)) "not found" else audit_rds),
  sprintf("quick      : %s ; INLA : %s", QUICK, !NO_INLA),
  sprintf("n = %d applications, %d tracts; M = %d; B = %d", n, nrow(dat$tracts), ncol(Pi), CFG$B),
  "", utils::capture.output(str(res_out))))
out_abs <- normalizePath(OUT)
setwd(old_wd)
msg("Done -> %s", out_abs)
