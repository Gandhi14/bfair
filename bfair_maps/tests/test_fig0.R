# Figure 0 on a synthetic city: outcome rises with protected context by construction.
here <- normalizePath("."); source(file.path(here, "shims_pipeline.R"))
for (f in c("maps_utils.R", "maps_models.R", "maps_figures.R")) source(file.path(dirname(here), "R", f))
library(patchwork)
set.seed(3); s <- synthetic_city(n = 4000L); coords <- s$coords
pi_bar <- inv_logit(-0.5 + 1.6 * sin(coords[, 1] / 6) + 1.2 * cos(coords[, 2] / 5))
A <- rbinom(length(pi_bar), 1, pi_bar)
O <- rbinom(length(pi_bar), 1, inv_logit(-1.2 + 1.5 * pi_bar + 0.3 * A))
grid <- maps_grid(coords, n_long = 120L, mask_km = 1.5)
gi <- grid[grid$inside, c("x", "y")]
gs <- data.frame(gi, pi_mean = inv_logit(-0.5 + 1.6 * sin(gi$x / 6) + 1.2 * cos(gi$y / 5)))
r <- fig0_complaint(coords, O, pi_bar, gs, file.path(here, "out_fig0_test.pdf"), cell_km = 2,
                    n_min = 20L, group = ifelse(A == 1, "protected", "other"),
                    outcome_label = "denial rate", context_label = "minority share", unit_label = "applications", all_label = "all applications")
print(r$summary)
stopifnot(r$summary$rate_top_decile > r$summary$rate_bottom_decile,
          r$summary$wcor_cells_rate_pi > 0.3,
          abs(sum(r$cells$n) - length(O)) == 0)
r2 <- fig0_complaint(coords, O, pi_bar, NULL, file.path(here, "out_fig0_test_nogs.pdf"), cell_km = 2)
cat("ok   figure 0 written; gradient recovered\n")
