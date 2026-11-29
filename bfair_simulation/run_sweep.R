#!/usr/bin/env Rscript
# run_sweep.R
# Oracle-layer sweeps (R/09_sweep.R), no INLA. Run from this folder:
#   Rscript run_sweep.R --check-only                       reproduces 10 C1 P4 replicates
#   VECLIB_MAXIMUM_THREADS=1 Rscript run_sweep.R --cores 7
# Options: --families S1,S2,S3,S4  --reps 500  --B 499  --from 1 --to 500
#          --combine  --out DIR  --p1 FILE
# In R: SWEEP_ARGS <- c("--check-only"); source("run_sweep.R")

.ARGS <- if (exists("SWEEP_ARGS", inherits = FALSE)) SWEEP_ARGS else
  commandArgs(trailingOnly = TRUE)
if (!file.exists("R/00_setup.R"))
  stop("Working directory is ", getwd(), ", which does not contain R/00_setup.R. ",
       "setwd() to the bfair_simulation folder.", call. = FALSE)

for (f in c("00_setup.R", "01_bfair_core.R", "02_dgp.R", "03_part1_oracle.R",
            "04_part2_bayes.R", "06_confirm_b500.R", "09_sweep.R"))
  source(file.path("R", f))

.a <- .ARGS
.opt <- function(flag, default) {
  i <- match(flag, .a)
  if (is.na(i) || i == length(.a)) default else .a[i + 1L]
}
.csv <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])
if (any(c("--quick", "--strict") %in% .a))
  stop("Do not pass --quick or --strict: the sweep must run in standard mode.",
       call. = FALSE)

out_root <- .opt("--out", "output_confirm")
p1_path  <- .opt("--p1", file.path(out_root, "part1_oracle", "replications_with_rules.csv"))

if ("--combine" %in% .a) {
  sweep_combine(out_root)
} else {
  reps <- as.integer(.opt("--reps", "500"))
  from <- as.integer(.opt("--from", "1"))
  to   <- as.integer(.opt("--to", as.character(reps)))
  stopifnot(from >= 1L, to >= from, to < 16384L)
  B <- as.integer(.opt("--B", "499"))
  stopifnot(B >= 99L)
  families <- .csv(.opt("--families", "S1,S2,S3,S4"))

  cfg <- CFG
  cores <- suppressWarnings(as.integer(.opt("--cores", NA_character_)))
  if (is.finite(cores)) cfg$n_cores <- max(1L, cores)

  run_sweep(cfg, families = families, rep_ids = from:to, B = B,
            out_root = out_root, p1_path = p1_path,
            check_only = "--check-only" %in% .a)
}
