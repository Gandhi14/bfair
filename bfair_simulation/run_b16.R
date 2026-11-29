#!/usr/bin/env Rscript
# run_b16.R
# B16 (R/07_b16_matched.R). Run from this folder:
#   Rscript run_b16.R --check-only                 checks thresholds and the P4 pairing; no INLA
#   Rscript run_b16.R --cores 16                   replicates 1..500
#   Rscript run_b16.R --from 1 --to 250 --cores 16 a range of replicates
#   Rscript run_b16.R --combine                    bind the chunk files
# Other flags: --out DIR, --tau FILE, --p1 FILE, --p2 FILE, --inla-threads "1:1",
# --code-dir DIR. Runs at n = 800, M_post = 1000; do not pass --quick or --strict.

t_start <- Sys.time()

.ARGS <- if (exists("B16_ARGS", inherits = FALSE)) B16_ARGS else
  commandArgs(trailingOnly = TRUE)
if (!file.exists("R/00_setup.R") && !file.exists("00_setup.R"))
  stop("Working directory is ", getwd(), ", which does not contain R/00_setup.R. ",
       "setwd() to the bfair_simulation folder (the one holding run_b16.R).",
       call. = FALSE)

.has_curv <- function(d) {
  f <- file.path(d, "02_dgp.R")
  if (!file.exists(f)) f <- file.path(d, "02_dgp.r")
  file.exists(f) && any(grepl("merit_curv", readLines(f, warn = FALSE)))
}
.cand <- c(".", "R")
.ok   <- .cand[vapply(.cand, .has_curv, logical(1))]
# Fallback: the patched generator shipped with B16. Identical to the old
# 02_dgp.R whenever merit_curv = 0, which --check-only then VERIFIES against the
# C1 P4 replicates; if that check fails, this fallback is not the C1 generator.
DGP_PATCH <- if (!length(.ok) && file.exists("R/02_dgp_b16.R")) "R/02_dgp_b16.R" else NA
.forced <- {
  i <- match("--code-dir", .ARGS)
  if (is.na(i)) NA_character_ else .ARGS[i + 1L]
}
CODE_DIR <- if (!is.na(.forced)) .forced else if (length(.ok)) .ok[1] else
  if (!is.na(DGP_PATCH)) (if (file.exists("00_setup.R")) "." else "R") else
  stop("Neither ./02_dgp.R nor R/02_dgp.R contains merit_curv. The 2026-08-24e ",
       "generator that produced C3 (B10 uses merit_curv) is not in this folder. ",
       "Find it with:  grep -rl merit_curv --include='*.R' --include='*.r' ~  ",
       "and pass its folder with --code-dir.", call. = FALSE)
cat("Sourcing B-Fair modules from: ", normalizePath(CODE_DIR), "\n", sep = "")
.src <- function(f) {
  p <- file.path(CODE_DIR, f)
  if (!file.exists(p) && grepl("[.]R$", f)) p <- sub("[.]R$", ".r", p)
  if (!file.exists(p)) stop("Missing module: ", p, call. = FALSE)
  source(p)
}
.src("00_setup.R"); .src("01_bfair_core.R")
if (!is.na(DGP_PATCH)) {
  cat("02_dgp.R has no merit_curv: using the patched generator ", DGP_PATCH,
      "\n(merit_curv = 0 leaves the data unchanged; --check-only verifies this)\n", sep = "")
  source(DGP_PATCH)
} else .src("02_dgp.R")
.src("03_part1_oracle.R"); .src("04_part2_bayes.R"); .src("06_confirm_b500.R")
# 07_b16_matched.R may sit in R/ or in the code directory.
source(if (file.exists(file.path(CODE_DIR, "07_b16_matched.R")))
         file.path(CODE_DIR, "07_b16_matched.R") else "R/07_b16_matched.R")

.a <- .ARGS
.opt <- function(flag, default) {
  i <- match(flag, .a)
  if (is.na(i) || i == length(.a)) default else .a[i + 1L]
}
if (any(c("--quick", "--strict") %in% .a))
  stop("Do not pass --quick or --strict to run_b16.R.", call. = FALSE)

out_root <- .opt("--out", "output_confirm")
tau_path <- .opt("--tau", file.path(out_root, "part2_bayes", "tau_calibration.csv"))
p1_path  <- .opt("--p1",  file.path(out_root, "part1_oracle", "replications_with_rules.csv"))
p2_path  <- .opt("--p2",  file.path(out_root, "part2_bayes", "replications.csv"))

if ("--combine" %in% .a) {
  b16_combine(CFG, out_root, tau_path, p1_path, p2_path)
} else {

from  <- as.integer(.opt("--from", "1"))
to    <- as.integer(.opt("--to", .opt("--reps", "500")))
stopifnot(from >= 1L, to >= from, to <= 500L)
cores <- suppressWarnings(as.integer(.opt("--cores", NA_character_)))
cfg <- CFG
if (!is.na(cores) && cores >= 1L) cfg$n_cores <- cores

if (HAS_INLA && cfg$n_cores > 1L)
  INLA::inla.setOption(num.threads = .opt("--inla-threads", "1:1"))

run_b16(cfg, rep_ids = seq.int(from, to), out_root = out_root,
        tau_path = tau_path, p1_path = p1_path, p2_path = p2_path,
        check_only = "--check-only" %in% .a)

}
msg("Total elapsed: %.1f minutes",
    as.numeric(difftime(Sys.time(), t_start, units = "mins")))
