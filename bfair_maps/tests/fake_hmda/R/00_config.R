source(file.path(dirname(APP_DIR), "shims_pipeline.R"))
CFG <- TEST_CFG; CFG$out_dir <- "output_hmda"
apply_quick <- function(cfg) cfg
load_hmda <- function(cfg) {
  s <- synthetic_city()
  coords <- as.matrix(s$units[s$unit, c("x", "y")]); colnames(coords) <- c("x", "y")
  tr <- data.frame(GEOID = sprintf("T%03d", seq_len(nrow(s$units))), x = s$units$x, y = s$units$y,
                   N = 2000)
  tr$y_min <- round(tr$N * tapply(s$pi_true, factor(s$unit, levels = seq_len(nrow(tr))), mean))
  tr$y_min[is.na(tr$y_min)] <- 1000
  list(coords = coords, Fc = s$Fc, Fd = s$Fd, O = s$O, tracts = tr, tract_index = s$unit,
       h = data.frame(GEOID = tr$GEOID[s$unit]), info = list())
}
fit_context_standin <- function(tracts, cfg, M = cfg$M_post, seed = cfg$seed) {
  set.seed(seed); a <- tracts$y_min + 0.5; b <- tracts$N - tracts$y_min + 0.5
  list(Pi_t = matrix(stats::rbeta(nrow(tracts) * M, a, b), nrow(tracts), M))
}
