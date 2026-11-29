# B-Fair: Bayesian spatial individual fairness

Code and papers for the PhD thesis *Bayesian individual spatial fairness* (Gandhi
Jafta, University of Pretoria). B-Fair audits whether people who are comparable on
merit are treated differently according to the protected composition of the
place where they are. It does this with a directional disparity functional on a
merit peer graph, a protected-context surface estimated by SPDE-INLA, and
calibration against a declared fair world.

| Folder | Thesis | Contents |
|---|---|---|
| `bfair_simulation/` | Chapter 6, Appendix C | Simulation study: oracle layer (Part I), feasible Bayesian layer (Part II), confirmatory run, B16, design-conditional reference, sweeps |
| `bfair_hmda/` | Chapter 7, Appendix D | Audit of HMDA 2024 home-purchase denials, Cook County |
| `bfair_sqf/` | Chapter 7, Appendix D | Audit of NYPD stops (frisk, search, physical force), 2025, with a multinomial-context variant |
| `bfair_maps/` | Chapter 7, Appendices C–D | Map figures for both audits and one simulated city |
| `ch4_figures/` | Chapter 4 (earlier drafts) | Geostatistics illustrations for South Africa |
| `papers/` | Chapters 5–6, research outputs | Submitted versions of the three papers from the thesis |

Each folder has its own README with run instructions.

## Requirements

R 4.3 or later with `INLA` (and `fmesher`), `FNN`, `Matrix`, `MASS`, `mgcv`,
`gbm`, `readxl`, `jsonlite`, `ggplot2`, `patchwork` and `scales`. The Chapter 4
scripts also need `sf`, `geodata`, `gstat`, `spdep` and the `spatstat`
packages.

```r
install.packages(c("FNN", "Matrix", "MASS", "mgcv", "gbm", "readxl", "jsonlite",
                   "ggplot2", "patchwork", "scales"))
install.packages("INLA", repos = c(getOption("repos"),
                 INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
```

## Data

No data are included. Put the files in a `data/` folder at the top of this
repository, or pass their paths (`RUN_DATA`, `RUN_CENTROIDS`, `--data`).

| File | Source |
|---|---|
| `final_hdma_csv` | HMDA 2024 loan/application records for Cook County, Illinois, home-purchase applications by minority applicants (FFIEC HMDA Data Browser, https://ffiec.cfpb.gov/data-browser/) |
| `CenPop2020_Mean_TR17.txt` | US Census Bureau 2020 population-weighted tract centres, Illinois (https://www2.census.gov/geo/docs/reference/cenpop2020/tract/CenPop2020_Mean_TR17.txt) |
| `sqf-2025.xlsx` | NYPD Stop, Question and Frisk data, 2025 (https://www.nyc.gov/site/nypd/stats/reports-analysis/stopfrisk.page) |

The simulation study needs no data.

## Reproducibility

Every random draw is addressed by a (scenario, replicate, stream) seed through
`seed_for()` in `bfair_simulation/R/00_setup.R`, so results do not depend on
the number of cores. The audits set their seeds in `R/00_config.R` and write
every declaration and `sessionInfo()` to a run manifest.

INLA's Gaussian approximations are not bit-for-bit reproducible across
machines and versions. The residualised merit features agree to about 1e-4
between runs; everything downstream of them inherits that tolerance.

## Note on the decision statistic

The decision statistic is the order statistic T_(j) of the M posterior draws,
with j = floor(M alpha) + 1. The code computes j in integer arithmetic
(`bfair_decision_index()`). The thesis results were produced by an earlier
form, `ceiling(M * (1 - q_tail))`. Under rounding this returns the same j at
q_tail = 0.95, the only value used, so every T_dec and every decision is
unchanged (Appendix B).

## Licence

MIT; see `LICENSE`.
