#!/usr/bin/env Rscript
# run_hmda.R
# B-Fair audit of HMDA 2024 home-purchase denials, Cook County (Chapter 7).
# Set any of these before source(), or run with Rscript:
#   RUN_QUICK      smoke test (M = 100, B = 49)                   default FALSE
#   RUN_SENS       sensitivity analyses                           default FALSE
#   RUN_NO_INLA    stand-in models, for testing only              default FALSE
#   RUN_DATA       path to the HMDA extract (final_hdma_csv)      default: searched for
#   RUN_CENTROIDS  path to CenPop2020_Mean_TR17.txt               default: searched for

APP_DIR <- local({
  has_app <- function(d) length(d) == 1L && nzchar(d) && file.exists(file.path(d, "R", "00_config.R"))
  cand <- character(0)
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) cand <- c(cand, dirname(normalizePath(f[1])))
  for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) cand <- c(cand, dirname(normalizePath(fr$ofile)))
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) cand <- c(cand, dirname(normalizePath(p)))
  }
  cand <- c(cand, getwd(), file.path(getwd(), "bfair_hmda"))
  hit <- Filter(has_app, unique(cand))
  if (!length(hit)) stop("Cannot find the bfair_hmda folder (with R/00_config.R).", call. = FALSE)
  hit[[1]]
})
setwd(APP_DIR)
for (f in c("00_config.R", "01_data.R", "02_context.R", "03_fair_world.R",
            "04_audit.R", "05_report.R")) source(file.path(APP_DIR, "R", f))

args <- commandArgs(trailingOnly = TRUE)
argval <- function(flag, default = NULL) {
  k <- match(flag, args); if (is.na(k) || k == length(args)) default else args[k + 1L] }
opt <- function(v, d) if (exists(v, envir = globalenv())) get(v, envir = globalenv()) else d
QUICK   <- "--quick" %in% args   || isTRUE(opt("RUN_QUICK", FALSE))
SENS    <- "--sens" %in% args    || isTRUE(opt("RUN_SENS", FALSE))
NO_INLA <- "--no-inla" %in% args || isTRUE(opt("RUN_NO_INLA", FALSE))
find_file <- function(given, names) {
  if (!is.na(given)) return(normalizePath(path.expand(given)))
  dirs <- c(APP_DIR, dirname(APP_DIR), file.path(dirname(APP_DIR), "data"))
  for (d in dirs) for (nm in names) { p <- Sys.glob(file.path(d, nm)); if (length(p)) return(normalizePath(p[1])) }
  NA_character_
}
CFG$data_path <- find_file(argval("--data", opt("RUN_DATA", NA_character_)),
                           c("final_hdma_csv", "final_hdma.csv", "final_hmda*.csv"))
CFG$centroid_path <- {
  g <- argval("--centroids", opt("RUN_CENTROIDS", NA_character_))
  if (identical(g, "TEST_PLACEHOLDER")) g else
    find_file(g, c("CenPop2020_Mean_TR17.txt", "*Gaz_tracts_17*.txt"))
}
if (!is.null(argval("--out")) || exists("RUN_OUT", envir = globalenv()))
  CFG$out_dir <- argval("--out", opt("RUN_OUT", CFG$out_dir))
if (is.na(CFG$data_path)) stop("final_hdma_csv not found; set RUN_DATA.", call. = FALSE)
if (is.na(CFG$centroid_path)) {
  ## first run: fetch the Census 2020 population-weighted tract centres for Illinois
  url  <- "https://www2.census.gov/geo/docs/reference/cenpop2020/tract/CenPop2020_Mean_TR17.txt"
  dest <- file.path(dirname(CFG$data_path), "CenPop2020_Mean_TR17.txt")
  msg("Tract centroids not found; downloading %s", url)
  ok <- tryCatch(utils::download.file(url, dest, mode = "wb", quiet = TRUE) == 0L,
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok || !file.exists(dest) || file.size(dest) < 1000)
    stop("Could not download the tract centroids. Open\n  ", url,
         "\nin a browser, save the file into ", dirname(CFG$data_path),
         ", and run again.", call. = FALSE)
  CFG$centroid_path <- normalizePath(dest)
}
if (QUICK) CFG <- apply_quick(CFG)
load_core(CFG)
if (!HAS_INLA && !NO_INLA) stop("INLA not installed; use RUN_NO_INLA <- TRUE for a test run only.", call. = FALSE)
dir.create(file.path(CFG$out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
t_start <- Sys.time()
msg("B-Fair HMDA audit %s | quick=%s | INLA=%s", APP_VERSION, QUICK, !NO_INLA)
msg("Data: %s", CFG$data_path); msg("Centroids: %s", CFG$centroid_path)

## ============================ data, STEP 1, STEP 3 ===========================
dat <- load_hmda(CFG)
if (!NO_INLA) {
  mesh <- make_mesh_km(dat$coords, CFG)
  msg("Mesh: %d nodes", mesh$n)
  res1 <- residualise_spde(dat$Fc, dat$coords, CFG, mesh)
  ctx_t <- fit_context_binomial(dat$tracts, CFG, mesh)
} else {
  res1 <- residualise_standin(dat$Fc, dat$coords)
  ctx_t <- fit_context_standin(dat$tracts, CFG)
}
F <- cbind(res1$F_resid, dat$Fd)
F_raw <- cbind(scale(dat$Fc), dat$Fd)
ctx <- list(Pi = ctx_t$Pi_t[dat$tract_index, , drop = FALSE], method = ctx_t$method)
ctx$pi_mean <- rowMeans(ctx$Pi)
if (!is.null(res1$info)) write.csv(res1$info, file.path(CFG$out_dir, "step1_residualisation.csv"))
write.csv(data.frame(method = ctx$method, M = ncol(ctx$Pi), range_km = ctx_t$range_km,
                     sd_logit = ctx_t$sd_logit,
                     pi_q05 = stats::quantile(ctx$pi_mean, .05), pi_q50 = stats::median(ctx$pi_mean),
                     pi_q95 = stats::quantile(ctx$pi_mean, .95),
                     mean_post_sd = mean(apply(ctx$Pi, 1, stats::sd))),
          file.path(CFG$out_dir, "step3_context_summary.csv"), row.names = FALSE)

## ============================ STEPS 4-5 ======================================
pg <- build_peer_graph(F, CFG)
msg("Peer graph: %d edges, h = %.3f, %.1f%% identical-profile edges", pg$n_edges, pg$h,
    100 * pg$share_identical_edges)
set.seed(CFG$seed + 7L)
U <- matrix(stats::runif(length(dat$O) * CFG$B), length(dat$O), CFG$B)
xw <- if (isTRUE(CFG$include_lender_world))
  setNames(list(dat$lender), sprintf("merit + lender, spatial r=%d", CFG$rank_primary)) else list()
res <- audit_outcome(dat$O, F, dat$coords, ctx, pg, CFG, "denied", U, extra_worlds = xw)
write.csv(res$posterior, file.path(CFG$out_dir, "step4_posterior.csv"), row.names = FALSE)
write.csv(res$calibration, file.path(CFG$out_dir, "step5_calibration.csv"), row.names = FALSE)
fig_references(res, CFG, file.path(CFG$out_dir, "figures", "fig_hmda_reference_denied.pdf"))
fig_frontier(list(denied = res), CFG, file.path(CFG$out_dir, "figures", "fig_hmda_frontier.pdf"))

## ============================ STEP 6 =========================================
prim <- sprintf("spatial r=%d", CFG$rank_primary)
cal <- res$calibration; cp <- cal[cal$world == prim, ]
fmt <- function(x, d = 4) formatC(x, format = "f", digits = d)
writeLines(c(
  sprintf("%% B-Fair HMDA audit %s", APP_VERSION),
  "\\begin{table}[ht]", "\\centering", "\\small", "\\begin{tabular}{lc}", "\\hline",
  " & Denied\\\\", "\\hline", "\\multicolumn{2}{l}{\\emph{Declarations (Steps 1--2)}}\\\\",
  "Merit features & 5 continuous (residualised) and 5 discrete\\\\",
  sprintf("Fair world & flexible merit term plus spatial surface, $r=%d$\\\\", CFG$rank_primary),
  "Protected context & resident minority share (binomial SPDE)\\\\",
  "\\hline", "\\multicolumn{2}{l}{\\emph{Computation (Steps 3--5)}}\\\\",
  sprintf("Decision statistic $T_{\\mathrm{dec}}$ & %s\\\\", fmt(cp$T_dec)),
  sprintf("Fair-world benchmark (mean) & %s\\\\", fmt(cp$benchmark)),
  sprintf("Spread of the fair world (s.d.) & %s\\\\", fmt(cp$sd)),
  sprintf("Own threshold (95th percentile) & %s\\\\", fmt(cp$threshold)),
  sprintf("Calibrated $p$-value & %s\\\\", fmt(cp$p_value, 3)),
  "\\hline", sprintf("Verdict at $r=%d$ & %s\\\\", CFG$rank_primary,
                     if (cp$flagged) "\\textbf{flagged}" else "not flagged"),
  "\\hline", "\\end{tabular}",
  sprintf("\\caption{Step~6 report for HMDA 2024 home-purchase applications, Cook County ($n=%s$; $M=%d$; $B=%d$).}",
          format(dat$info$n_used, big.mark = ","), ncol(ctx$Pi), CFG$B),
  "\\label{tab:hmda-report}", "\\end{table}"), file.path(CFG$out_dir, "tab_hmda_report.tex"))
tr <- dat$tracts; tr$pi <- rowMeans(ctx_t$Pi_t)
p <- ggplot(tr, aes(x, y, colour = pi)) + geom_point(size = 1.2) +
  scale_colour_viridis_c(name = expression(pi(s)), limits = c(0, 1)) + coord_equal() +
  labs(x = "easting (km)", y = "northing (km)",
       title = "Posterior mean resident minority share at tract centroids") + theme_bfair()
ggsave(file.path(CFG$out_dir, "figures", "fig_hmda_context.pdf"), p, width = 6, height = 6)

## ============================ sensitivity ====================================
if (SENS) {
  sens <- list()
  for (k in CFG$k_sens) {
    pgk <- build_peer_graph(F, CFG, k = k)
    r <- audit_outcome(dat$O, F, dat$coords, ctx, pgk, CFG, sprintf("denied k=%d", k), U)
    sens[[length(sens) + 1L]] <- cbind(analysis = sprintf("k = %d", k), r$calibration)
  }
  pgr <- build_peer_graph(F_raw, CFG)
  r <- audit_outcome(dat$O, F_raw, dat$coords, ctx, pgr, CFG, "denied raw features", U)
  sens[[length(sens) + 1L]] <- cbind(analysis = "merit not residualised", r$calibration)
  write.csv(do.call(rbind, sens), file.path(CFG$out_dir, "sens_denied.csv"), row.names = FALSE)
}
saveRDS(list(res = res, info = dat$info, cfg = CFG, resid = res1$info,
             ctx = ctx_t[c("method", "range_km", "sd_logit")]), file.path(CFG$out_dir, "hmda_audit.rds"))
writeLines(c(sprintf("B-Fair HMDA audit %s", APP_VERSION),
             sprintf("finished : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             sprintf("elapsed  : %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))),
             sprintf("context  : %s", ctx$method), sprintf("quick    : %s", QUICK),
             "", "--- CFG ---", utils::capture.output(str(CFG)),
             "", "--- data ---", utils::capture.output(str(dat$info)),
             "", "--- sessionInfo() ---", utils::capture.output(utils::sessionInfo())),
           file.path(CFG$out_dir, "manifest.txt"))
print(cal[, c("world", "T_dec", "benchmark", "threshold", "p_value", "z",
              "disc_observed", "disc_expected")], row.names = FALSE, digits = 4)
msg("Done in %.1f min -> %s", as.numeric(difftime(Sys.time(), t_start, units = "mins")), CFG$out_dir)
