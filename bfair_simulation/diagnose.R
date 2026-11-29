#!/usr/bin/env Rscript
# diagnose.R
# Failure locator: checks the environment, sources the modules, simulates one
# data set, runs one replicate without the error guard, then a small serial
# sweep.  Rscript diagnose.R

cat("\n==== B-Fair diagnostic ====\n")
cat("wd:", getwd(), "\n")
if (!dir.exists("R"))
  stop("No R/ subdirectory here. cd into the folder that contains R/ first.",
       call. = FALSE)

# ---- 1. environment ----------------------------------------------------------
cat("\n-- 1. environment --\n")
cat(R.version.string, "|", R.version$platform, "\n")
for (p in c("MASS", "FNN", "mgcv", "parallel", "INLA")) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("  %-9s %s%s\n", p, if (ok) "OK" else "MISSING",
              if (ok) paste0(" ", as.character(utils::packageVersion(p))) else ""))
}

# ---- 2. load the scripts -----------------------------------------------------
cat("\n-- 2. sourcing R/00-04 --\n")
for (f in c("R/00_setup.R", "R/01_bfair_core.R", "R/02_dgp.R",
            "R/03_part1_oracle.R")) {
  cat("  ", f, " ... ", sep = "")
  ok <- tryCatch({ source(f); TRUE },
                 error = function(e) { cat("FAILED\n    ",
                                          conditionMessage(e), "\n", sep = "")
                                       FALSE })
  if (!ok) stop("Sourcing failed; fix that before going further.", call. = FALSE)
  cat("ok\n")
}
cat("  00_setup.R  version: ",
    if (exists("BFAIR_CODE_VERSION")) BFAIR_CODE_VERSION else
      "ABSENT -- this is an OLD 00_setup.R, replace it", "\n", sep = "")
cat("  01_core.R   version: ",
    if (exists("BFAIR_CORE_VERSION")) BFAIR_CORE_VERSION else
      "ABSENT -- OLD core library, predates the decision-scale fix",
    "\n", sep = "")

cat("\n-- 2a. files on disk --\n")
.stamp <- function(path, pat) {
  if (!file.exists(path)) return("FILE MISSING")
  ln <- grep(pat, readLines(path, warn = FALSE), value = TRUE)
  if (!length(ln)) "no stamp (pre-2026-08-22c)" else
    sub('.*"([^"]+)".*', "\\1", ln[1])
}
.expect <- if (exists("BFAIR_CODE_VERSION")) BFAIR_CODE_VERSION else NA_character_
for (f in sort(c(list.files("R", pattern = "[.][Rr]$", full.names = TRUE),
                 "run_all.R"))) {
  st <- if (grepl("00_setup", f)) .stamp(f, "^BFAIR_CODE_VERSION")
        else if (grepl("01_bfair_core", f)) .stamp(f, "^BFAIR_CORE_VERSION")
        else ""
  flag <- if (nzchar(st) && !is.na(.expect) && st != .expect) "  <== STALE" else ""
  cat(sprintf("  %-28s %s  %s%s\n", f,
              format(file.mtime(f), "%Y-%m-%d %H:%M"), st, flag))
}
if (!exists("bfair_decision_statistic", mode = "function"))
  cat("  NOTE: bfair_decision_statistic() is not bound in this session. If the",
      "\n        file above shows the current version, you are in a STALE R",
      "\n        session -- quit R entirely and start again.\n")

cat("\n-- 2b. core-library integrity --\n")
for (fn in c("bfair_peer_graph", "bfair_peer_overlap", "bfair_morans_i",
             "build_peer_graph", "peer_graph_overlap", "quick_morans_i")) {
  if (exists(fn, mode = "function")) {
    cat(sprintf("  %-19s formals: %s\n", fn,
                paste(names(formals(get(fn))), collapse = ", ")))
  }
}
ok_core <- tryCatch({ assert_bfair_core(); TRUE },
                    error = function(e) { cat("  FAILED: ",
                                             conditionMessage(e), "\n",
                                             sep = ""); FALSE })
if (!ok_core) {
  stop("Core library integrity check failed. Restart R and source ONLY ",
       "R/01_bfair_core.R (never together with R/fsif_core_v3_2.R).",
       call. = FALSE)
}
cat("  integrity OK\n")

# Force serial execution so nothing is hidden inside a fork.
CFG$n_cores <- 1L
CFG$B_perm  <- min(CFG$B_perm, 99L)   # keep the probe fast

# ---- 3. one data set ---------------------------------------------------------
cat("\n-- 3. simulate one data set --\n")
sc <- build_part1_scenarios(CFG)[1, ]
cat("  scenario:", sc$scenario, "| n =", sc$n, "| delta =", sc$delta, "\n")

dat <- tryCatch(
  simulate_bfair_data(
    n = sc$n, delta = sc$delta, rho_pi = sc$rho_pi, rho_f = sc$rho_f,
    rho_out = sc$rho_out, a_out = sc$a_out, merit_effect = sc$merit_effect,
    kappa_align = sc$kappa_align, minority_share = sc$minority_share,
    feature_jitter = sc$feature_jitter, seed = seed_for(sc$id, 1L, 1L)),
  error = function(e) { cat("  simulate_bfair_data() FAILED:\n    ",
                            conditionMessage(e), "\n", sep = ""); NULL })
if (is.null(dat)) stop("The generator itself is failing.", call. = FALSE)

cat("  returned names: ", paste(names(dat), collapse = ", "), "\n", sep = "")
for (nm in names(dat)) {
  x <- dat[[nm]]
  cat(sprintf("    %-18s %-10s %s\n", nm,
              paste(class(x), collapse = "/"),
              if (is.null(dim(x))) paste0("length ", length(x))
              else paste0(nrow(x), " x ", ncol(x))))
}
bad <- vapply(dat, function(x) if (is.numeric(x)) sum(!is.finite(x)) else 0L,
              numeric(1))
if (any(bad > 0)) {
  cat("  NON-FINITE VALUES: ",
      paste(sprintf("%s=%d", names(bad)[bad > 0], bad[bad > 0]),
            collapse = ", "), "\n", sep = "")
} else {
  cat("  all numeric components finite\n")
}

# ---- 4. one replicate, unguarded --------------------------------------------
cat("\n-- 4. one Part I replicate, serial and unguarded --\n")
cat("  (any error below is the REAL cause; traceback() follows)\n\n")

row <- withCallingHandlers(
  tryCatch(run_one_part1(sc, 1L, "restricted_boot", CFG),
           error = function(e) {
             cat("\n  *** run_one_part1() FAILED ***\n")
             cat("  message: ", conditionMessage(e), "\n\n", sep = "")
             cat("  traceback:\n")
             print(utils::head(sys.calls(), 40))
             NULL
           }),
  warning = function(w) {
    cat("  warning: ", conditionMessage(w), "\n", sep = "")
    invokeRestart("muffleWarning")
  })

if (is.null(row)) {
  cat("\n==== VERDICT: run_one_part1() is the failure point. ====\n")
  cat("Send the message and traceback above.\n")
} else {
  cat("\n  replicate SUCCEEDED. Row returned:\n")
  print(t(row))
  cat("\n  class: ", paste(class(row), collapse = "/"),
      " | nrow: ", nrow(row), "\n", sep = "")
  if (!is.data.frame(row) || nrow(row) != 1L)
    cat("\n  *** PROBLEM: not a one-row data.frame. rbind() over replicates\n",
        "      will not produce a data.frame, which is what makes\n",
        "      split() dispatch to split.default(). ***\n", sep = "")
  else
    cat("\n==== VERDICT: a single replicate works. ====\n",
        "So the failure is intermittent or scenario-specific, not universal.\n",
        "Next: loop a few replicates and a second reference distribution.\n",
        sep = "")
}

# ---- 5. small serial sweep ---------------------------------------------------
if (!is.null(row)) {
  cat("\n-- 5. 3 replicates x 5 reference distributions, serial --\n")
  for (ref in PART1_REFS) {
    out <- lapply(1:3, function(r)
      tryCatch(run_one_part1(sc, r, ref, CFG),
               error = function(e) conditionMessage(e)))
    ok <- vapply(out, is.data.frame, logical(1))
    cat(sprintf("  %-18s %d/3 ok", ref, sum(ok)))
    if (any(!ok)) cat("   first error: ", out[[which(!ok)[1]]], sep = "")
    cat("\n")
  }
}

cat("\n==== end of diagnostic ====\n")
