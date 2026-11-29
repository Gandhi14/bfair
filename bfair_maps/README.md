# Map figures (Chapter 7, Appendices C–D)

Runs **after** the audits. It reuses each audit's own code, data, declarations (`CFG`)
and saved output, and refits only the outcome-free models whose internals the
maps need: mesh-level context draws, posterior-mean feature fields, and the fair
world's spatial coefficients.

## Run

Run the audits first. Each driver runs in a **fresh R session**, because the
simulation and the audits both define a global `CFG`.

```r
RUN_DATA <- "data/final_hdma_csv"; RUN_CENTROIDS <- "data/CenPop2020_Mean_TR17.txt"
source("bfair_maps/run_maps_hmda.R")      # Figures 0-6a, mortgage audit

RUN_DATA <- "data/sqf-2025.xlsx"
source("bfair_maps/run_maps_sqf.R")       # Figures 0, 2-6a, stop audit

source("bfair_maps/run_maps_sim.R")       # one simulated city
```

Options are set before `source()`:

| Option | Default | Effect |
|---|---|---|
| `MAPS_FIGS` | `0:6` | which figures to draw (0 is the complaint map) |
| `MAPS_FEATURE` | `"log_income"` | HMDA feature shown in Figure 1 |
| `MAPS_CELL_KM` | 3 (HMDA), 1 (SQF) | grid cell of Figure 3 |
| `MAPS_N_MIN` | 20 (HMDA), 30 (SQF) | fewest individuals in a drawn cell of Figure 3 |
| `MAPS_OUTCOME` | `"frisked"` | SQF outcome for Figures 3 and 5 |
| `MAPS_SQF_NAIVE` | `TRUE` | Figure 2 (SQF) adds indicators minus a local mean |
| `MAPS_REFRESH` | `FALSE` | refit even if the cache exists |
| `MAPS_QUICK` | `FALSE` | smoke test (M = 100, B = 49) |
| `MAPS_NO_INLA` | `FALSE` | GAM/Beta stand-ins, **test only** |
| `MAPS_HMDA_DIR`, `MAPS_SQF_DIR`, `MAPS_SIM_DIR` | sibling folders | where the audit code is |

The INLA refits are cached in `figures_maps/maps_cache_*.rds`. Redrawing a
figure after changing its layout therefore takes seconds. Figure 5 refits four
fair worlds with boosted trees: about 60 gbm fits for SQF, so expect tens of
minutes. Use `MAPS_FIGS <- 5` to run it on its own.

Output goes to `<audit output>/figures_maps/`: one PDF per figure, a CSV with
every number plotted, and `manifest_*.txt` with the session information.

## What each figure shows, and what it does not

1. **Raw versus residualised merit** (HMDA only; every SQF merit feature is binary,
   so Step 1 is vacuous there).
   - (a) the standardised feature, averaged by tract;
   - (b) the posterior-mean location effect ξ̂(s);
   - (c) the residualised feature;
   - (d) for every continuous feature, Moran's I of tract means (k = 8) and the
     correlation with π̄(sᵢ), before and after residualising.
2. **Who counts as a peer.**
   - (a) weighted ECDF of the geographic distance between peers, with a
     random-pairs reference;
   - (b) the peers of three individuals at the 0.1, 0.5 and 0.9 context quantiles.
   - HMDA compares residualised with raw merit (the run's `F_raw` sensitivity
     graph). SQF compares the audit graph with indicators minus a local mean.
   - The CSV also reports the weighted mean |Δπ̄| on each graph: the context
     contrast available to the functional.
3. **Where the disparity sits.**
   - Each edge's contribution to T_dir is split equally between the cells of its
     two endpoints, so cell shares sum to T_dir exactly. This is asserted against
     `bfair_T_dir()`.
   - The fair-world expectation uses p₀(1−p₀) for independent draws, and
     (p₀ⱼ−p₀ᵢ)⁺ for stops in the same incident (shared uniform).
   - Panels: (a) observed share, (b) observed minus fair world, (c) a
     standardised local excess against the audit's own B fair-world resamples at
     π̄, (d) observed against expected by cell.
   - **Descriptive only.** The verdict is system-level (Chapter 5). The local
     z and p are pointwise and not adjusted for the number of cells.
     `pr_excess_pos` in the CSV reflects uncertainty in π only, not outcome
     noise.
   - A tract or precinct table is written as well.
4. **Uncertainty in protected context.**
   - (a) posterior mean and (b) posterior s.d. of π(s) on the lattice, from the
     mesh-level draws;
   - (c) the share of peer weight by the posterior probability that a pair's
     context ordering is the ordering at π̄.
   - Panel (a) is the posterior mean of π, not plogis of the mean linear
     predictor that `fig_*_context.pdf` shows, so the two differ slightly.
5. **What each declared fair world absorbs.** The spatial term B_r(s)′ζ_r of the
   fair world at r = 2…5, on the log-odds scale, with contours of π̄ (0.25, 0.5,
   0.75). Each panel reports corr(B_r ζ_r, π̄) and the spatial share
   var(B_r ζ_r) / var(g + B_r ζ_r). The refitted p₀ is compared with the p₀ the
   audit saved; the maximum and mean absolute difference and the correlation are
   written to the CSV.
   - SQF reproduces the audit exactly (difference 0): its merit features are
     indicators and involve no INLA fit.
   - For HMDA expect a maximum difference of about 0.1–0.2 with a small mean.
     INLA's Gaussian fits are not bit-reproducible between runs (the
     residualised features agree to about 1e-4), and boosted trees amplify such
     differences at the level of individuals. A synthetic test with a 1e-4
     perturbation gave max 0.14, mean 0.017, while the fitted spatial term kept
     a correlation of 0.9999. The map is therefore unaffected.
   - A large mean difference, or a low correlation, would instead indicate
     different declarations, for example a quick-mode refit against a full
     audit.
   - The fair worlds are cached in `maps_fw_*.rds`.
6. **Model checks.**
   - (a) the SPDE mesh, with the data locations;
   - (b) for one simulated city (n = 800, ρ = 0.25, δ = 0), the estimated location
     effect against the true a_f z_f(s) + g(s), both centred, with R² per feature
     and the correlation of raw and residualised features with true merit and
     with π.

## Faithfulness to the audit

- The context, residualisation and fair-world refits copy the pipeline calls
  (likelihood, priors, mesh, `int.strategy = "eb"`, seeds, folds, backfitting)
  and differ only in what they return.
- `make_spatial_basis_at()` rebuilds the fair-world basis at new locations with
  the data's knots, bandwidth, column means and retained columns. It stops if the
  rebuilt basis does not reproduce `make_spatial_basis()`.
- SQF Figures 3 and 4(c) use the audit's saved context draws
  (`step3_context_draws.rds`). HMDA did not save its draws, so the refit draws
  are used: the same posterior, different Monte Carlo sample.

## Figure 0: what the regulator is shown

The complaint as it reaches a regulator, before any audit step: (a) the adverse
outcome rate by grid cell, (b) the posterior-mean protected-context surface and
(c) the outcome rate by decile of protected context, overall and by group. It
uses the cached context fit, so it runs in about a minute:

```r
MAPS_FIGS <- 0; source("run_maps_hmda.R")   # fig_maps0_hmda_complaint.pdf
MAPS_FIGS <- 0; source("run_maps_sqf.R")    # fig_maps0_sqf_complaint_frisked.pdf
```

The CSV next to each PDF holds every number quoted in the thesis text.

## Tests

`tests/` runs everything that does not need INLA on a synthetic city:

```
cd tests; Rscript test_units.R; Rscript test_local_calibration.R; Rscript test_fig4_fig6.R; Rscript test_fig0.R
```

Checks include:
- unit shares sum to T_dir;
- expected shares equal `bfair_theta_design()` (independent draws) and match
  Monte Carlo (incident-shared draws);
- the local z is calibrated under the fair world (mean −0.04, pointwise rate
  5.4% at 0.05);
- the basis is reproduced exactly;
- `fit_fair_world_spatial()` reproduces `fit_fair_world()` to 1e-10.

`tests/fake_*` hold stand-in pipeline files for these tests only.
