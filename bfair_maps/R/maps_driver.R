# R/maps_driver.R
# Helpers shared by the three map drivers: options, file search, sourcing,
# fair-world cache and manifest.

#' Value of a RUN_ / MAPS_ variable set in the global environment before
#' source(), or a default.
mopt <- function(var, default) if (exists(var, envir = globalenv()))
  get(var, envir = globalenv()) else default

#' Folder of the calling script (Rscript, source() or RStudio).
script_dir <- function(fallback = getwd()) {
  cand <- character(0)
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) cand <- c(cand, dirname(normalizePath(f[1])))
  for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) cand <- c(cand, dirname(normalizePath(fr$ofile)))
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) cand <- c(cand, dirname(normalizePath(p)))
  }
  cand <- c(cand, fallback)
  hit <- Filter(function(d) file.exists(file.path(d, "R", "maps_utils.R")), unique(cand))
  if (!length(hit)) stop("Cannot find the bfair_maps folder (with R/maps_utils.R). ",
                         "setwd() to it, or source() the driver by its full path.",
                         call. = FALSE)
  hit[[1]]
}

#' First existing file among dirs x names (globs allowed).
find_first <- function(dirs, names) {
  for (d in dirs) for (nm in names) {
    p <- Sys.glob(file.path(d, nm)); if (length(p)) return(normalizePath(p[1]))
  }
  NA_character_
}

source_maps <- function(maps_dir) {
  for (f in c("maps_utils.R", "maps_models.R", "maps_figures.R"))
    source(file.path(maps_dir, "R", f))
  suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
  if (!requireNamespace("scales", quietly = TRUE)) stop("Package 'scales' is required.")
}

#' Which figures to make: MAPS_FIGS <- c(0, 1, 2, 3, 4, 5, 6) before source().
want <- function(k) k %in% mopt("MAPS_FIGS", 0:6)

#' Compare refitted fair-world probabilities with those the audit saved.
check_p0 <- function(p_new, p_saved, label) {
  if (is.null(p_saved)) { msg("  %s: no saved p0 to compare with", label)
    return(c(max_abs_diff_p0 = NA, mean_abs_diff_p0 = NA, cor_p0 = NA)) }
  d <- abs(p_new - p_saved)
  out <- c(max_abs_diff_p0 = max(d), mean_abs_diff_p0 = mean(d),
           cor_p0 = stats::cor(p_new, p_saved))
  msg("  %s: p0 refit vs audit: max |diff| %.3g, mean %.3g, cor %.5f", label,
      out[1], out[2], out[3])
  out
}

#' Fair worlds of every declared rank, cached (they are the slow part).
fair_worlds_cached <- function(O, F, coords, cfg, cache_file, refresh = FALSE) {
  key <- list(ranks = cfg$ranks, n = length(O), sumO = sum(O), trees = cfg$gbm_trees,
              sweeps = cfg$fw_backfit, seed = cfg$seed)
  if (file.exists(cache_file) && !refresh) {
    fc <- readRDS(cache_file)
    if (identical(fc$key, key)) { msg("Using cached fair worlds: %s", cache_file); return(fc$fw) }
  }
  fw <- list()
  for (r in cfg$ranks) {
    msg("Fair world r = %d (boosted trees, %d folds x %d sweeps)", r, cfg$fw_folds, cfg$fw_backfit)
    fw[[as.character(r)]] <- fit_fair_world_spatial(O, F, coords, r, cfg)
  }
  saveRDS(list(key = key, fw = fw), cache_file)
  fw
}

write_manifest <- function(file, lines) {
  writeLines(c(sprintf("bfair_maps %s", MAPS_VERSION),
               sprintf("finished : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
               lines, "", "--- sessionInfo() ---",
               utils::capture.output(utils::sessionInfo())), file)
}
