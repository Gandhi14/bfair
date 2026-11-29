#!/usr/bin/env Rscript
# run_condref.R
# Design-conditional reference (R/08_condref.R). Run from this folder:
#   Rscript run_condref.R --check-only                      oracle branch only, no INLA
#   VECLIB_MAXIMUM_THREADS=1 Rscript run_condref.R --cores 7
# Options: --cells B3,B16[,B1]  --variants oracle,plugin,full  --ranks 2,3
#          --B 499  --from 1 --to 500  --combine
#          --tau/--p1/--p2/--b16 FILE  --out DIR  --inla-threads "1:1"
# In R: CONDREF_ARGS <- c("--check-only"); source("run_condref.R")

t_start <- Sys.time()
.ARGS <- if (exists("CONDREF_ARGS", inherits = FALSE)) CONDREF_ARGS else
  commandArgs(trailingOnly = TRUE)
if (!file.exists("R/00_setup.R"))
  stop("Working directory is ", getwd(), ", which does not contain R/00_setup.R. ",
       "setwd() to the bfair_simulation folder.", call. = FALSE)
if (!any(grepl("merit_curv", readLines("R/02_dgp.R", warn = FALSE))))
  stop("R/02_dgp.R has no merit_curv: use the central bfair_simulation folder.",
       call. = FALSE)

for (f in c("00_setup.R", "01_bfair_core.R", "02_dgp.R", "03_part1_oracle.R",
            "04_part2_bayes.R", "06_confirm_b500.R", "07_b16_matched.R",
            "08_condref.R"))
  source(file.path("R", f))

.a <- .ARGS
.opt <- function(flag, default) {
  i <- match(flag, .a)
  if (is.na(i) || i == length(.a)) default else .a[i + 1L]
}
.csv <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])
if (any(c("--quick", "--strict") %in% .a))
  stop("Do not pass --quick or --strict: the stage must run at n = 800, M = 1000.",
       call. = FALSE)

out_root <- .opt("--out", "output_confirm")
tau_path <- .opt("--tau", file.path(out_root, "part2_bayes", "tau_calibration.csv"))
p1_path  <- .opt("--p1",  file.path(out_root, "part1_oracle", "replications_with_rules.csv"))
p2_path  <- .opt("--p2",  file.path(out_root, "part2_bayes", "replications.csv"))
b16_path <- .opt("--b16", file.path(out_root, "b16_matched", "replications_B16.csv"))

if ("--combine" %in% .a) {
  condref_combine(out_root, p1_path, p2_path, b16_path)
} else {
  from  <- as.integer(.opt("--from", "1"))
  to    <- as.integer(.opt("--to", "500"))
  stopifnot(from >= 1L, to >= from, to <= 500L)
  cells    <- .csv(.opt("--cells", "B3,B16"))
  variants <- .csv(.opt("--variants", "oracle,plugin"))
  ranks    <- as.integer(.csv(.opt("--ranks", "2,3")))
  B        <- as.integer(.opt("--B", "499"))
  stopifnot(B >= 99L, all(variants %in% CONDREF_VARIANTS))

  cfg <- CFG
  cores <- suppressWarnings(as.integer(.opt("--cores", NA_character_)))
  if (!is.na(cores) && cores >= 1L) cfg$n_cores <- cores
  if (HAS_INLA && cfg$n_cores > 1L)
    INLA::inla.setOption(num.threads = .opt("--inla-threads", "1:1"))
  if (cfg$n_cores > 1L && !nzchar(Sys.getenv("VECLIB_MAXIMUM_THREADS")) &&
      !nzchar(Sys.getenv("OPENBLAS_NUM_THREADS")))
    msg("    note: BLAS thread count not pinned; start R with ",
        "VECLIB_MAXIMUM_THREADS=1 to stop %d workers oversubscribing the cores.",
        cfg$n_cores)

  run_condref(cfg, cells = cells, rep_ids = seq.int(from, to), ranks = ranks,
              B = B, variants = variants, out_root = out_root,
              tau_path = tau_path, p1_path = p1_path, p2_path = p2_path,
              b16_path = b16_path, check_only = "--check-only" %in% .a)
}
msg("Total elapsed: %.1f minutes",
    as.numeric(difftime(Sys.time(), t_start, units = "mins")))
