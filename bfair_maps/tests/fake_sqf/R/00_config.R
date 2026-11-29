source(file.path(dirname(APP_DIR), "shims_pipeline.R"))
CFG <- TEST_CFG; CFG$out_dir <- "output_sqf"
apply_quick <- function(cfg) cfg
load_sqf <- function(cfg) {
  s <- synthetic_city(n = 2000L, seed = 11L)
  set.seed(2)
  F <- sapply(1:10, function(k) as.numeric(s$Fc[, 1 + k %% 3] + rnorm(2000, 0, 1) > (k - 5) / 4))
  colnames(F) <- paste0("ind", 1:10)
  incident <- integer(2000); incident[] <- seq_len(2000)
  set.seed(3); dup <- sample.int(1999, 300); incident[dup + 1L] <- incident[dup]
  incident <- as.integer(factor(incident))
  prec <- paste0("P", 1 + floor(s$coords[, 1] / 6) + 10 * floor(s$coords[, 2] / 6))
  list(coords = s$coords, A = s$A, outcomes = list(frisked = s$O), incident = incident,
       F_raw = F, precinct = prec, info = list())
}
residualise_merit <- function(dat, cfg) list(F_resid = dat$F_raw)
fit_context_knn <- function(A, coords, cfg, M = cfg$M_post, K = 50L, seed = cfg$seed) {
  set.seed(seed); nn <- FNN::get.knn(coords, k = K)$nn.index
  k1 <- rowSums(matrix(A[nn], nrow = length(A))); a <- k1 + 0.5; b <- K - k1 + 0.5
  list(Pi = matrix(stats::rbeta(length(A) * M, a, b), length(A), M))
}
