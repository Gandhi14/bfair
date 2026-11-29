#!/usr/bin/env Rscript
# run_sqf.R
# B-Fair audit of NYPD stops, 2025 (Chapter 7).
#   Rscript run_sqf.R --data /path/to/sqf-2025.xlsx [--sens] [--quick] [--no-inla]
# or set before source():
#   RUN_QUICK    smoke test (M = 100, B = 49)                     default FALSE
#   RUN_SENS     sensitivity analyses                             default FALSE
#   RUN_NO_INLA  k-NN stand-in surface, for testing only          default FALSE
#   RUN_DATA     path to sqf-2025.xlsx                            default: searched for
#   RUN_OUT      output folder                                    default: output_sqf

APP_DIR <- local({
  has_app <- function(d) !is.null(d) && length(d) == 1L && nzchar(d) &&
    file.exists(file.path(d, "R", "00_config.R"))
  cand <- character(0)
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) cand <- c(cand, dirname(normalizePath(f[1])))
  for (fr in rev(sys.frames()))                       # source("…/run_sqf.R")
    if (!is.null(fr$ofile)) cand <- c(cand, dirname(normalizePath(fr$ofile)))
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) cand <- c(cand, dirname(normalizePath(p)))
  }
  cand <- c(cand, getwd(), file.path(getwd(), "bfair_sqf"))
  hit <- Filter(has_app, unique(cand))
  if (!length(hit))
    stop("Cannot find the bfair_sqf folder (the one containing R/00_config.R).\n",
         "  In RStudio: setwd() to the bfair_sqf folder,\n",
         "  then source(\"run_sqf.R\").", call. = FALSE)
  hit[[1]]
})
setwd(APP_DIR)
for (f in c("00_config.R", "01_data.R", "02_context.R", "03_fair_world.R",
            "04_audit.R", "05_report.R"))
  source(file.path(APP_DIR, "R", f))

## ---- options: command-line flags, or RUN_* variables set before source() ----
args <- commandArgs(trailingOnly = TRUE)
argval <- function(flag, default = NULL) {
  k <- match(flag, args); if (is.na(k) || k == length(args)) default else args[k + 1L]
}
opt <- function(var, default) if (exists(var, envir = globalenv()))
  get(var, envir = globalenv()) else default
QUICK   <- "--quick"   %in% args || isTRUE(opt("RUN_QUICK", FALSE))
NO_INLA <- "--no-inla" %in% args || isTRUE(opt("RUN_NO_INLA", FALSE))
SENS    <- "--sens"    %in% args || isTRUE(opt("RUN_SENS", TRUE))
CFG$data_path <- argval("--data", opt("RUN_DATA", NA_character_))
if (!is.null(argval("--out")) || exists("RUN_OUT", envir = globalenv()))
  CFG$out_dir <- argval("--out", opt("RUN_OUT", CFG$out_dir))
if (!is.null(argval("--core"))) CFG$core_path <- argval("--core")

## ---- find the data if no path was given --------------------------------------
if (is.na(CFG$data_path)) {
  cand <- c(file.path(APP_DIR, "sqf-2025.xlsx"),
            file.path(dirname(APP_DIR), "sqf-2025.xlsx"),
            file.path(dirname(APP_DIR), "data", "sqf-2025.xlsx"))
  hit <- cand[file.exists(cand)]
  if (!length(hit))
    stop("sqf-2025.xlsx not found. Set RUN_DATA <- \"/path/to/sqf-2025.xlsx\" ",
         "before source(), or pass --data.", call. = FALSE)
  CFG$data_path <- hit[[1]]
}
CFG$data_path <- normalizePath(path.expand(CFG$data_path))
if (QUICK) CFG <- apply_quick(CFG)
load_core(CFG)
msg("Folder: %s", APP_DIR)
msg("Data:   %s", CFG$data_path)

dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(CFG$out_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE)
t_start <- Sys.time()
msg("B-Fair SQF audit %s | quick=%s | INLA=%s", APP_VERSION, QUICK, HAS_INLA && !NO_INLA)
if (!HAS_INLA && !NO_INLA)
  stop("INLA/fmesher not installed. Install INLA, or use --no-inla for a test run only.",
       call. = FALSE)

## ============================ STEP 1 =========================================
dat <- load_sqf(CFG)
mer <- residualise_merit(dat, CFG)
F <- mer$F_resid
write.csv(data.frame(feature = colnames(F), mean = colMeans(F)),
          file.path(CFG$out_dir, "step1_merit_features.csv"), row.names = FALSE)

## ============================ STEP 3 =========================================
## (Step 2 is declared in 00_config.R and fitted per outcome in Step 5.)
ctx <- if (NO_INLA) fit_context_knn(dat$A, dat$coords, CFG) else
  fit_context_inla(dat$A, dat$coords, CFG)
saveRDS(list(Pi = ctx$Pi, pi_mean = ctx$pi_mean, method = ctx$method),
        file.path(CFG$out_dir, "step3_context_draws.rds"))
ctx_summary <- data.frame(
  method = ctx$method, M = ncol(ctx$Pi),
  range_km = if (is.null(ctx$range_km) || all(is.na(ctx$range_km))) NA else ctx$range_km[[1]],
  sd_logit = if (is.null(ctx$sd_logit) || all(is.na(ctx$sd_logit))) NA else ctx$sd_logit[[1]],
  pi_q05 = stats::quantile(ctx$pi_mean, 0.05), pi_q50 = stats::median(ctx$pi_mean),
  pi_q95 = stats::quantile(ctx$pi_mean, 0.95),
  mean_post_sd = mean(apply(ctx$Pi, 1, stats::sd)))
write.csv(ctx_summary, file.path(CFG$out_dir, "step3_context_summary.csv"), row.names = FALSE)
if (!NO_INLA) {
  grid <- context_grid(ctx, dat$coords)
  fig_context(grid, dat$coords, dat$A, file.path(fig_dir, "fig_sqf_context.pdf"))
}

## ============================ peer graph =====================================
pg <- build_peer_graph(F, CFG)
msg("Peer graph: %d edges, h = %.3f (%s), %.1f%% of edges join identical profiles; ties: %s",
    pg$n_edges, pg$h, pg$h_rule, 100 * pg$share_identical_edges, pg$tie_break)
msg("Incidents: %d; %.1f%% of stops are in multi-person incidents",
    dat$info$n_incidents, 100 * dat$info$share_in_multi_person_incidents)

## ============================ STEPS 4-5 ======================================
outs <- c(CFG$outcome_primary, CFG$outcomes_secondary)
## Common random numbers for every outcome and every fair world. One uniform
## per INCIDENT, shared by everyone stopped in it (declared in 00_config.R).
make_U <- function(incident, B, seed) {
  set.seed(seed)
  Uc <- matrix(stats::runif(max(incident) * B), max(incident), B)
  Uc[incident, , drop = FALSE]
}
U <- if (isTRUE(CFG$incident_shared_uniform)) make_U(dat$incident, CFG$B, CFG$seed + 7L) else
  make_U(seq_along(dat$A), CFG$B, CFG$seed + 7L)
res <- list()
for (o in outs) {
  msg("Outcome: %s (prevalence %.3f)", o, mean(dat$outcomes[[o]]))
  res[[o]] <- audit_outcome(dat$outcomes[[o]], F, dat$coords, ctx, pg, CFG, o, U)
  fig_references(res[[o]], CFG, file.path(fig_dir, sprintf("fig_sqf_reference_%s.pdf", o)))
}
post <- do.call(rbind, lapply(res, `[[`, "posterior"))
cal  <- do.call(rbind, lapply(res, `[[`, "calibration"))

## Holm adjustment over the three outcomes at the declared operating point
prim <- sprintf("spatial r=%d", CFG$rank_primary)
sel <- cal$world == prim
cal$p_holm <- NA_real_
cal$p_holm[sel] <- stats::p.adjust(cal$p_value[sel], method = "holm")
write.csv(post, file.path(CFG$out_dir, "step4_posterior.csv"), row.names = FALSE)
write.csv(cal,  file.path(CFG$out_dir, "step5_calibration.csv"), row.names = FALSE)
fig_frontier(res, CFG, file.path(fig_dir, "fig_sqf_frontier.pdf"))

## ============================ STEP 6 =========================================
ex <- local_excess(dat$outcomes[[CFG$outcome_primary]],
                   res[[CFG$outcome_primary]]$p0[[prim]], ctx$pi_mean, pg, dat$precinct)
write.csv(ex, file.path(CFG$out_dir, "step6_precinct_excess_frisk.csv"), row.names = FALSE)
fig_precinct(ex, dat$coords, dat$precinct, file.path(fig_dir, "fig_sqf_precinct_excess.pdf"))
latex_report(res, ctx, dat$info, CFG, file.path(CFG$out_dir, "tab_sqf_report.tex"))
saveRDS(list(res = res, cal = cal, post = post, info = dat$info, cfg = CFG,
             pg = pg[c("n_edges", "h", "h_rule", "tie_break", "share_identical_edges")]),
        file.path(CFG$out_dir, "sqf_audit.rds"))

## ============================ sensitivity ====================================
if (SENS) {
  sens <- list()
  o <- CFG$outcome_primary; O <- dat$outcomes[[o]]
  for (k in CFG$k_sens) {
    pgk <- build_peer_graph(F, CFG, k = k)
    r <- audit_outcome(O, F, dat$coords, ctx, pgk, CFG, sprintf("%s k=%d", o, k), U)
    sens[[length(sens) + 1L]] <- cbind(analysis = sprintf("k = %d", k), r$calibration)
  }
  ctx2 <- if (NO_INLA) fit_context_knn(dat$A_sens, dat$coords, CFG) else
    fit_context_inla(dat$A_sens, dat$coords, CFG)
  r <- audit_outcome(O, F, dat$coords, ctx2, pg, CFG, sprintf("%s A=Black", o), U)
  sens[[length(sens) + 1L]] <- cbind(analysis = "protected = Black (incl. Black Hispanic)", r$calibration)
  ## one stop per incident (the first in the seeded order), independent draws
  keep <- !duplicated(dat$incident)
  ctx1 <- list(Pi = ctx$Pi[keep, , drop = FALSE], pi_mean = ctx$pi_mean[keep])
  pg1 <- build_peer_graph(F[keep, , drop = FALSE], CFG)
  U1 <- make_U(seq_len(sum(keep)), CFG$B, CFG$seed + 8L)
  r <- audit_outcome(O[keep], F[keep, , drop = FALSE], dat$coords[keep, , drop = FALSE],
                     ctx1, pg1, CFG, sprintf("%s one per incident", o), U1)
  sens[[length(sens) + 1L]] <- cbind(analysis = "one stop per incident", r$calibration)
  ## independent (per-stop) uniforms, ignoring incidents
  r <- audit_outcome(O, F, dat$coords, ctx, pg, CFG, sprintf("%s independent draws", o),
                     make_U(seq_along(O), CFG$B, CFG$seed + 9L))
  sens[[length(sens) + 1L]] <- cbind(analysis = "independent draws (incidents ignored)", r$calibration)
  write.csv(do.call(rbind, sens), file.path(CFG$out_dir, "sens_frisk.csv"), row.names = FALSE)
}

## ============================ manifest =======================================
writeLines(c(
  sprintf("B-Fair SQF audit %s", APP_VERSION),
  sprintf("finished : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  sprintf("elapsed  : %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))),
  sprintf("core     : %s", BFAIR_CORE_VERSION),
  sprintf("context  : %s", ctx$method),
  sprintf("quick    : %s", QUICK),
  "", "--- declarations (CFG) ---", utils::capture.output(str(CFG)),
  "", "--- data ---", utils::capture.output(str(dat$info)),
  "", "--- sessionInfo() ---", utils::capture.output(utils::sessionInfo())),
  file.path(CFG$out_dir, "manifest.txt"))
print(cal[cal$world == prim | !cal$flexible,
          c("outcome", "world", "T_dec", "benchmark", "threshold", "p_value", "p_holm",
            "disc_observed", "disc_expected")], row.names = FALSE, digits = 4)
msg("Done in %.1f min -> %s", as.numeric(difftime(Sys.time(), t_start, units = "mins")),
    CFG$out_dir)

