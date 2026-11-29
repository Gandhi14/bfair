#!/usr/bin/env Rscript
# run_sqf_multinomial.R
# SQF audit with a four-category protected context (Black, Hispanic, Other,
# White), testing the Black and Hispanic contexts jointly with max-T
# calibration (R/06_multinomial.R). Set before source():
#   RUN_QUICK     smoke test (M = 100, B = 49)                    default FALSE
#   RUN_ALL_OUT   also searched and physical force               default FALSE
#   RUN_NO_INLA   k-NN Dirichlet stand-in, for testing only      default FALSE
#   RUN_DATA      path to sqf-2025.xlsx                          default: searched for
#   RUN_OUT       output folder                                  default: output_sqf_multinomial

APP_DIR <- local({
  has_app <- function(d) length(d) == 1L && nzchar(d) &&
    file.exists(file.path(d, "R", "06_multinomial.R"))
  cand <- character(0)
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) cand <- c(cand, dirname(normalizePath(f[1])))
  for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) cand <- c(cand, dirname(normalizePath(fr$ofile)))
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) cand <- c(cand, dirname(normalizePath(p)))
  }
  cand <- c(cand, getwd(), file.path(getwd(), "bfair_sqf"))
  hit <- Filter(has_app, unique(cand))
  if (!length(hit)) stop("Cannot find the bfair_sqf folder (with R/06_multinomial.R).", call. = FALSE)
  hit[[1]]
})
setwd(APP_DIR)
for (f in c("00_config.R", "01_data.R", "02_context.R", "03_fair_world.R",
            "04_audit.R", "05_report.R", "06_multinomial.R"))
  source(file.path(APP_DIR, "R", f))

args <- commandArgs(trailingOnly = TRUE)
argval <- function(flag, default = NULL) {
  k <- match(flag, args); if (is.na(k) || k == length(args)) default else args[k + 1L] }
opt <- function(v, d) if (exists(v, envir = globalenv())) get(v, envir = globalenv()) else d
QUICK   <- "--quick" %in% args   || isTRUE(opt("RUN_QUICK", FALSE))
NO_INLA <- "--no-inla" %in% args || isTRUE(opt("RUN_NO_INLA", FALSE))
ALL_OUT <- "--all" %in% args     || isTRUE(opt("RUN_ALL_OUT", FALSE))
CFG$data_path <- argval("--data", opt("RUN_DATA", NA_character_))
CFG$out_dir <- argval("--out", opt("RUN_OUT", "output_sqf_multinomial"))
if (is.na(CFG$data_path)) {
  cand <- c(file.path(APP_DIR, "sqf-2025.xlsx"), file.path(dirname(APP_DIR), "sqf-2025.xlsx"),
            file.path(dirname(APP_DIR), "data", "sqf-2025.xlsx"))
  hit <- cand[file.exists(cand)]
  if (!length(hit)) stop("sqf-2025.xlsx not found; set RUN_DATA.", call. = FALSE)
  CFG$data_path <- hit[[1]]
}
CFG$data_path <- normalizePath(path.expand(CFG$data_path))
if (QUICK) CFG <- apply_quick(CFG)
TESTED <- c("Black", "Hispanic")                 # declared tested family
load_core(CFG)
if (!HAS_INLA && !NO_INLA)
  stop("INLA not installed; use RUN_NO_INLA <- TRUE for a test run only.", call. = FALSE)
dir.create(file.path(CFG$out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
t_start <- Sys.time()
msg("B-Fair SQF multinomial audit %s | quick=%s | INLA=%s | tested: %s",
    APP_VERSION, QUICK, !NO_INLA, paste(TESTED, collapse = ", "))
msg("Data: %s", CFG$data_path)

## ---- Step 1 and the multinomial attribute ------------------------------------
dat  <- load_sqf(CFG)
F    <- residualise_merit(dat, CFG)$F_resid
Acat <- categorise_race(dat$d$SUSPECT_RACE_DESCRIPTION)
tab  <- table(Acat)
msg("Categories: %s", paste(sprintf("%s %d (%.1f%%)", names(tab), tab, 100 * tab / sum(tab)), collapse = "; "))

## ---- Step 3 ----------------------------------------------------------------------
ctx <- if (NO_INLA) fit_context_multinomial_standin(Acat, dat$coords, CFG, keep = TESTED) else
  fit_context_multinomial_inla(Acat, dat$coords, CFG, keep = TESTED)
ctx_sum <- do.call(rbind, lapply(names(ctx$pi_mean), function(g) data.frame(
  group = g, share = mean(Acat == g),
  pi_q05 = unname(stats::quantile(ctx$pi_mean[[g]], .05)),
  pi_q50 = unname(stats::median(ctx$pi_mean[[g]])),
  pi_q95 = unname(stats::quantile(ctx$pi_mean[[g]], .95)),
  pi_sd_across_stops = stats::sd(ctx$pi_mean[[g]]))))
ctx_sum$method <- ctx$method; ctx_sum$range_km <- ctx$range_km; ctx_sum$sd_logit <- ctx$sd_logit
write.csv(ctx_sum, file.path(CFG$out_dir, "step3_multinomial_context.csv"), row.names = FALSE)
print(ctx_sum, row.names = FALSE, digits = 3)
cor_ctx <- stats::cor(sapply(ctx$pi_mean, identity))
write.csv(cor_ctx, file.path(CFG$out_dir, "step3_context_correlations.csv"))

## ---- peer graph and common random numbers (as in run_sqf.R) -----------------------
pg <- build_peer_graph(F, CFG)
msg("Peer graph: %d edges, h = %.3f", pg$n_edges, pg$h)
set.seed(CFG$seed + 7L)
Uc <- matrix(stats::runif(max(dat$incident) * CFG$B), max(dat$incident), CFG$B)
U  <- Uc[dat$incident, , drop = FALSE]; rm(Uc)

## ---- Steps 4-5 ---------------------------------------------------------------------
outs <- if (ALL_OUT) c("frisked", "searched", "force") else "frisked"
res <- list()
for (o in outs) {
  msg("Outcome: %s", o)
  res[[o]] <- audit_outcome_multi(dat$outcomes[[o]], F, dat$coords, ctx, pg, CFG, o, U, TESTED)
}
post <- do.call(rbind, lapply(res, `[[`, "posterior"))
cal  <- do.call(rbind, lapply(res, `[[`, "calibration"))
write.csv(post, file.path(CFG$out_dir, "step4_multinomial_posterior.csv"), row.names = FALSE)
write.csv(cal,  file.path(CFG$out_dir, "step5_multinomial_calibration.csv"), row.names = FALSE)
fig_multinomial_frontier(cal, CFG, file.path(CFG$out_dir, "figures", "fig_sqf_multinomial_frontier.pdf"))
latex_multinomial(cal, post, CFG, dat$info, file.path(CFG$out_dir, "tab_sqf_multinomial.tex"))
saveRDS(list(res = res, ctx_summary = ctx_sum, cor = cor_ctx, cfg = CFG, tested = TESTED),
        file.path(CFG$out_dir, "sqf_multinomial.rds"))

writeLines(c(sprintf("B-Fair SQF multinomial audit %s", APP_VERSION),
             sprintf("finished : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             sprintf("elapsed  : %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))),
             sprintf("context  : %s", ctx$method), sprintf("tested   : %s", paste(TESTED, collapse = ", ")),
             "", "--- categories ---", utils::capture.output(print(MN_GROUPS)),
             "", "--- CFG ---", utils::capture.output(str(CFG)),
             "", "--- sessionInfo() ---", utils::capture.output(utils::sessionInfo())),
           file.path(CFG$out_dir, "manifest.txt"))
prim <- sprintf("spatial r=%d", CFG$rank_primary)
print(cal[cal$world == prim, c("outcome", "group", "T_dec", "benchmark", "z",
                               "p_marginal", "p_maxT", "p_family", "disc_observed", "disc_expected")],
      row.names = FALSE, digits = 4)
msg("Done in %.1f min -> %s", as.numeric(difftime(Sys.time(), t_start, units = "mins")), CFG$out_dir)
