simulate_bfair_data <- function(n = 800L, delta = 0, rho_pi = 0.25, rho_f = 0.25, seed = 1L) {
  set.seed(seed); coords <- cbind(runif(n), runif(n)); x <- coords[, 1]; y <- coords[, 2]
  G <- cbind(sin(2 * pi * x) + 0.5 * cos(3 * pi * y), 3 * (x - .5)^2 - 2 * (y - .5)^2, 0.8 * sin(pi * (x + y)))
  M <- matrix(rnorm(3 * n), n, 3); F_raw <- M + G + matrix(rnorm(3 * n, 0, .2), n, 3)
  list(coords = coords, M = M, F_raw = F_raw, F_resid_oracle = F_raw - G,
       pi_true = plogis(sin(3 * x) - cos(2 * y)))
}
