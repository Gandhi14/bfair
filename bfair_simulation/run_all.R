#!/usr/bin/env Rscript
# run_all.R
# Simulation study, exploratory run (Parts I and II and the report).
# Run from this folder:
#   Rscript run_all.R --quick      smoke test
#   Rscript run_all.R              development configuration
#   Rscript run_all.R --strict     configuration used for the thesis
#   Rscript run_all.R --strict --part1-only | --part2-only
#   Rscript run_all.R --report-only

t_start <- Sys.time()

source("R/00_setup.R")
source("R/01_bfair_core.R")
source("R/02_dgp.R")
source("R/03_part1_oracle.R")
source("R/04_part2_bayes.R")
source("R/05_report.R")

.a <- commandArgs(trailingOnly = TRUE)
do_p1  <- !("--part2-only" %in% .a) && !("--report-only" %in% .a)
do_p2  <- !("--part1-only" %in% .a) && !("--report-only" %in% .a)
do_rep <- TRUE

msg("B-Fair simulation study | mode = %s | cores = %d | INLA = %s",
    CFG$mode, CFG$n_cores, HAS_INLA)
msg("Replicate-count plan for a target MCSE at p = 0.05:")
print(plan_replicates(), row.names = FALSE)

if (do_p1) run_part1(CFG)

# Part II requires INLA for the genuine double pushforward.
if (do_p2) {
  if (!HAS_INLA)
    msg("WARNING: INLA is not installed. Part II will run in degraded plug-in ",
        "mode and its output MUST NOT be described as a Bayesian audit.")
  run_part2(CFG)
}

if (do_rep) build_report(CFG)

msg("Total elapsed: %.1f minutes",
    as.numeric(difftime(Sys.time(), t_start, units = "mins")))
