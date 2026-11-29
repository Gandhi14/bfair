#!/usr/bin/env Rscript
# run_confirm.R
# Confirmatory run (R/06_confirm_b500.R). Run from this folder:
#   Rscript run_confirm.R                       all stages, C1..C5
#   Rscript run_confirm.R --stages C1,C2        selected stages
#   Rscript run_confirm.R --out output_confirm  output root
#   Rscript run_confirm.R --archive FILE        exploratory replications for the reproduction check
#   Rscript run_confirm.R --cores 16            number of cores
#   Rscript run_confirm.R --dry-run             print the plan and exit
# C3 and C4 need INLA; the script stops without it.

getwd()
t_start <- Sys.time()

source("R/00_setup.R")
source("R/01_bfair_core.R")
source("R/02_dgp.R")
source("R/03_part1_oracle.R")
source("R/04_part2_bayes.R")
source("R/05_report.R")
source("R/06_confirm_b500.R")

.a <- commandArgs(trailingOnly = TRUE)

.opt <- function(flag, default) {
  i <- match(flag, .a)
  if (is.na(i) || i == length(.a)) default else .a[i + 1L]
}

if (any(c("--quick", "--strict") %in% .a))
  stop("Do not pass --quick or --strict to the confirmatory run. Its budgets ",
       "are fixed inside confirm_cfg() and its reproduction check requires ",
       "n = 800 and M_post = 1000.", call. = FALSE)

stages  <- strsplit(.opt("--stages", "C1,C2,C3,C4,C5"), ",")[[1]]
stages  <- toupper(trimws(stages))
bad     <- setdiff(stages, c("C1", "C2", "C3", "C4", "C5"))
if (length(bad))
  stop("Unknown stage(s): ", paste(bad, collapse = ", "), call. = FALSE)

out_root <- .opt("--out", "output_confirm")
archive  <- .opt("--archive", "output_part1/replications.csv")
cores    <- suppressWarnings(as.integer(.opt("--cores", NA_character_)))

cfg <- CFG
if (!is.na(cores) && cores >= 1L) cfg$n_cores <- cores

msg("B-Fair CONFIRMATORY run | code %s | mode = %s | cores = %d | INLA = %s",
    BFAIR_CODE_VERSION, cfg$mode, cfg$n_cores, HAS_INLA)
msg("Stages requested: %s", paste(stages, collapse = ", "))
msg("Output root     : %s", out_root)
msg("Reproduction check against: %s%s", archive,
    if (file.exists(archive)) "" else "   (NOT FOUND -- check will be skipped)")

# Stages C3 and C4 fit the SPDE model and propagate the posterior.
if (any(c("C3", "C4") %in% stages) && !HAS_INLA)
  stop("Stages C3 and C4 require INLA. Install it, or run only the ",
       "INLA-free stages:  Rscript run_confirm.R --stages C1,C2,C5",
       call. = FALSE)

if ("--dry-run" %in% .a) {
  cc <- confirm_cfg(cfg, out_root)
  msg("--- DRY RUN: plan only, nothing executed ---")
  msg("n = %d  B_perm = %d  M_post = %d  n_cores = %d",
      cc$n, cc$B_perm, cc$M_post, cc$n_cores)
  msg("C1: B_rep = %d, B_cal_p1 = %d (pooled)", cc$B_rep, cc$B_cal_p1)
  confirm_resolution(cc$B_rep, cc$B_cal_p1)
  sc1 <- build_confirm_scenarios_part1(cc)
  print(sc1[, c("id", "scenario", "family", "n", "delta", "a_out", "rho_out",
                "spatial_rank", "duplicate_of")], row.names = FALSE)
  msg("    -> %d audits",
      nrow(sc1) * length(CONFIRM_P1_REFS) * cc$B_rep)
  msg("C2: %d grid cells x %d draws = %d simulations",
      nrow(CONFIRM_THETA_GRID), CONFIRM_THETA_R,
      nrow(CONFIRM_THETA_GRID) * CONFIRM_THETA_R)
  print(CONFIRM_THETA_GRID, row.names = FALSE)
  msg("C3: B_rep_p2_null = %d, B_cal_p2 = %d", cc$B_rep_p2_null, cc$B_cal_p2)
  confirm_resolution(cc$B_rep_p2_null, cc$B_cal_p2)
  sc3 <- build_part2_scenarios(cc)
  print(sc3[sc3$scenario %in% CONFIRM_P2_CELLS,
            c("id", "scenario", "role", "n", "delta", "a_out", "merit_curv")],
        row.names = FALSE)
  msg("Pre-specified thresholds carried over: tau = %.7f, tau_centred = %.7f",
      TAU_RUN_E, TAU_CENTRED_RUN_E)
  quit(save = "no", status = 0L)
}

res <- run_confirmatory(cfg, stages = stages, out_root = out_root,
                        archive_csv = archive)

msg("Total elapsed: %.1f minutes",
    as.numeric(difftime(Sys.time(), t_start, units = "mins")))
