suppressPackageStartupMessages(library(mgcv))
CFG <- list(seed_base = 1L); HAS_INLA <- FALSE; BFAIR_CODE_VERSION <- "TEST-SHIM"
seed_for <- function(s, r, st = 1L) as.integer(1000L * s + 10L * r + st)
msg <- function(...) cat(sprintf(...), "\n", sep = "")
inv_logit <- function(x) stats::plogis(x)
