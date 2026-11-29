#!/usr/bin/env Rscript
# run_maps_sqf.R
# Map figures for the SQF audit. Run after run_sqf.R; reuses its code, data,
# declarations and output, refitting only the outcome-free context model.
# Set before source():
#   MAPS_SQF_DIR    folder of bfair_sqf                         default: ../bfair_sqf
#   RUN_DATA        as for run_sqf.R
#   MAPS_FIGS       figures to draw (0 = what the regulator sees)  default 0:6
#   MAPS_OUTCOME    outcome for Figures 0, 3 and 5              default the primary outcome
#   MAPS_CELL_KM    grid cell for Figures 0 and 3 (km)          default 1
#   MAPS_SQF_NAIVE  Figure 2 also shows indicators minus a local mean  default TRUE
#   MAPS_REFRESH, MAPS_QUICK, MAPS_NO_INLA   as in run_maps_hmda.R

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

APP_DIR <- normalizePath(path.expand(mopt("MAPS_SQF_DIR",
  file.path(dirname(MAPS_DIR), "bfair_sqf"))), mustWork = TRUE)
old_wd <- setwd(APP_DIR)
for (f in c("00_config.R", "01_data.R", "02_context.R", "03_fair_world.R",
            "04_audit.R", "05_report.R")) source(file.path(APP_DIR, "R", f))
source_maps(MAPS_DIR)
QUICK <- isTRUE(mopt("MAPS_QUICK", FALSE)); NO_INLA <- isTRUE(mopt("MAPS_NO_INLA", FALSE))
CFG$data_path <- if (exists("RUN_DATA")) normalizePath(path.expand(RUN_DATA)) else
  find_first(c(APP_DIR, dirname(APP_DIR), file.path(dirname(APP_DIR), "data")), "sqf-2025.xlsx")
if (is.na(CFG$data_path)) stop("Set RUN_DATA to sqf-2025.xlsx.", call. = FALSE)
if (exists("RUN_OUT")) CFG$out_dir <- RUN_OUT
if (QUICK) CFG <- apply_quick(CFG)
load_core(CFG)
if (!HAS_INLA && !NO_INLA)
  stop("INLA/fmesher not installed. MAPS_NO_INLA <- TRUE runs a TEST with stand-ins.", call. = FALSE)
OUT <- file.path(CFG$out_dir, "figures_maps"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
fig <- function(k, name) file.path(OUT, sprintf("fig_maps%s_sqf_%s.pdf", k, name))
prim <- sprintf("spatial r=%d", CFG$rank_primary)
outcome <- mopt("MAPS_OUTCOME", CFG$outcome_primary)
msg("bfair_maps %s | SQF | outcome %s | quick=%s | INLA=%s", MAPS_VERSION, outcome, QUICK, !NO_INLA)

audit_rds <- file.path(CFG$out_dir, "sqf_audit.rds")
audit <- if (file.exists(audit_rds)) readRDS(audit_rds) else NULL
draws_rds <- file.path(CFG$out_dir, "step3_context_draws.rds")

## ---- data, merit, context ----------------------------------------------------------
dat <- load_sqf(CFG)
n <- length(dat$A)
options(bfair_maps.origin = apply(dat$coords, 2, min))   # axis labels only
F <- residualise_merit(dat, CFG)$F_resid             # vacuous: binary indicators
O <- dat$outcomes[[outcome]]
grid <- maps_grid(dat$coords, n_long = 240L, mask_km = mopt("MAPS_MASK_KM", 0.4))
cache <- file.path(OUT, sprintf("maps_cache_sqf%s.rds", if (QUICK) "_quick" else ""))
if (file.exists(cache) && !isTRUE(mopt("MAPS_REFRESH", FALSE))) {
  msg("Using cached refits: %s", cache); C <- readRDS(cache)
} else if (!NO_INLA) {
  mesh <- make_mesh_km(dat$coords, CFG)
  cx <- maps_fit_context(y = dat$A, Ntrials = rep(1, n), loc = dat$coords,
                         mesh = mesh, cfg = CFG)
  C <- list(mesh = mesh, cx = cx, gs = context_grid_stats(cx, grid))
  saveRDS(C, cache)
} else {
  cx <- fit_context_knn(dat$A, dat$coords, CFG)
  C <- list(mesh = NULL, cx = list(Pi = cx$Pi), gs = NULL)
}
## The audit's own draws when available (identical rows: load_sqf() is seeded).
Pi <- if (file.exists(draws_rds) && !QUICK) {
  sv <- readRDS(draws_rds)
  if (nrow(sv$Pi) != n) stop("step3_context_draws.rds does not match the data.", call. = FALSE)
  msg("Figures 3-4 use the audit's saved context draws (%d)", ncol(sv$Pi)); sv$Pi
} else C$cx$Pi
pi_bar <- rowMeans(Pi)
pg <- if (any(vapply(2:5, want, TRUE))) build_peer_graph(F, CFG) else NULL
bg <- if (!is.null(C$gs)) data.frame(x = C$gs$x, y = C$gs$y, value = C$gs$pi_mean) else NULL
res_out <- list()

## ---- Figure 0: what the regulator is shown ----------------------------------------------
if (want(0)) {
  grp <- factor(ifelse(dat$A == 1, "Black or Hispanic person stopped", "other person stopped"))
  r0 <- fig0_complaint(dat$coords, O, pi_bar, C$gs, fig(0, sprintf("complaint_%s", outcome)),
                       cell_km = mopt("MAPS_CELL_KM", 1), n_min = mopt("MAPS_N_MIN", 30L),
                       group = grp, outcome_label = {ol <- c(frisked = "frisk rate", searched = "search rate",
                                                             force = "rate of physical force")[outcome]
                                        if (is.na(ol)) sprintf("%s rate", outcome) else unname(ol)},
                       context_label = "Black or Hispanic share of stops",
                       unit_label = "stops", all_label = "all stops", height = 5.8)
  res_out$fig0 <- r0$summary
  write.csv(r0$summary, file.path(OUT, sprintf("fig0_sqf_complaint_%s.csv", outcome)), row.names = FALSE)
  write.csv(r0$curve, file.path(OUT, sprintf("fig0_sqf_complaint_curve_%s.csv", outcome)), row.names = FALSE)
  write.csv(r0$cells, file.path(OUT, sprintf("fig0_sqf_complaint_cells_%s.csv", outcome)), row.names = FALSE)
}

if (want(1)) msg("Figure 1 is not drawn for SQF: no continuous merit features.")

## ---- Figure 2 ------------------------------------------------------------------------------
if (want(2)) {
  graphs <- list(`Recorded indicators (audit)` = pg)
  if (isTRUE(mopt("MAPS_SQF_NAIVE", TRUE))) {
    Fn <- F
    for (k in colnames(F)) {
      df <- data.frame(y = F[, k], x1 = dat$coords[, 1], x2 = dat$coords[, 2])
      fit <- mgcv::bam(y ~ s(x1, x2, bs = "tp", k = 100), data = df, discrete = TRUE)
      Fn[, k] <- F[, k] - (stats::predict(fit) - mean(df$y))
    }
    graphs$`Indicators minus local mean` <- build_peer_graph(Fn, CFG)
  }
  prec <- as.integer(factor(dat$precinct))
  res_out$fig2 <- fig2_peers(graphs, dat$coords, pi_bar, fig(2, "peers"),
                             unit_id = prec, near_km = 1, bg = bg, seed = CFG$seed)
  write.csv(res_out$fig2, file.path(OUT, "fig2_sqf_peers.csv"), row.names = FALSE)
}

## ---- Figure 3 ------------------------------------------------------------------------------
if (want(3)) {
  p0 <- audit$res[[outcome]]$p0[[prim]]
  if (is.null(p0)) p0 <- fit_fair_world(O, F, dat$coords, CFG$rank_primary, CFG)$p0
  ## the audit's uniforms: one per incident, shared by co-stopped people (run_sqf.R)
  make_U <- function(incident, B, seed) {
    set.seed(seed)
    Uc <- matrix(stats::runif(max(incident) * B), max(incident), B)
    Uc[incident, , drop = FALSE]
  }
  shared <- isTRUE(CFG$incident_shared_uniform)
  U <- make_U(if (shared) dat$incident else seq_len(n), CFG$B, CFG$seed + 7L)
  prec_f <- factor(dat$precinct); prec <- as.integer(prec_f)
  r3 <- fig3_disparity(dat$coords, O, p0, Pi, pg, U, fig(3, sprintf("disparity_%s", outcome)),
                       cell_km = mopt("MAPS_CELL_KM", 1), n_min = mopt("MAPS_N_MIN", 30L),
                       incident = if (shared) dat$incident else NULL,
                       eta = CFG$eta, area = prec)
  cen <- stats::aggregate(dat$coords, by = list(unit = prec), FUN = mean)
  write.csv(r3$cells, file.path(OUT, sprintf("fig3_sqf_cells_%s.csv", outcome)), row.names = FALSE)
  write.csv(cbind(precinct = levels(prec_f), cen[, c("x", "y")], r3$areas),
            file.path(OUT, sprintf("fig3_sqf_precincts_%s.csv", outcome)), row.names = FALSE)
  res_out$fig3 <- r3[c("T_dir_mean", "T_exp_mean")]
}

## ---- Figure 4 ------------------------------------------------------------------------------
if (want(4) && !is.null(C$gs)) {
  cert <- edge_sign_certainty(Pi, pg)
  res_out$fig4 <- fig4_context(C$gs, dat$coords, cert, pg$w, fig(4, "context"))
  write.csv(t(res_out$fig4), file.path(OUT, "fig4_sqf_context.csv"), row.names = FALSE)
} else if (want(4)) msg("Figure 4 needs INLA; skipped.")

## ---- Figure 5 ------------------------------------------------------------------------------
if (want(5)) {
  fws <- fair_worlds_cached(O, F, dat$coords, CFG,
                            file.path(OUT, sprintf("maps_fw_sqf%s.rds",
                                                   if (QUICK) "_quick" else "")),
                            refresh = isTRUE(mopt("MAPS_REFRESH", FALSE)))
  comps <- list(); st <- list()
  for (r in CFG$ranks) {
    fw <- fws[[as.character(r)]]
    lab <- sprintf("spatial r=%d", r)
    dp <- check_p0(fw$p0, audit$res[[outcome]]$p0[[lab]], lab)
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
  res_out$fig5 <- fig5_fairworlds(grid, comps, st, fig(5, sprintf("fairworlds_%s", outcome)),
                                  declared_r = CFG$rank_primary, pi_full = pi_full,
                                  contour_levels = stats::median(pi_bar))
  write.csv(st, file.path(OUT, sprintf("fig5_sqf_fairworlds_%s.csv", outcome)), row.names = FALSE)
}

## ---- Figure 6a -----------------------------------------------------------------------------
if (want(6) && !is.null(C$mesh)) {
  res_out$fig6 <- fig6a_mesh(C$mesh, dat$coords, fig("6a", "mesh"))
  write.csv(t(res_out$fig6), file.path(OUT, "fig6a_sqf_mesh.csv"), row.names = FALSE)
}

write_manifest(file.path(OUT, "manifest_sqf.txt"), c(
  sprintf("audit code : %s (%s)", APP_DIR, APP_VERSION),
  sprintf("audit rds  : %s", if (is.null(audit)) "not found" else audit_rds),
  sprintf("outcome    : %s ; quick : %s ; INLA : %s", outcome, QUICK, !NO_INLA),
  sprintf("n = %d stops; M = %d; B = %d", n, ncol(Pi), CFG$B),
  "", utils::capture.output(str(res_out))))
out_abs <- normalizePath(OUT)
setwd(old_wd)
msg("Done -> %s", out_abs)
