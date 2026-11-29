# HMDA audit: home-purchase denials, Cook County, 2024 (Chapter 7)

Asks whether comparable minority applicants are denied more often when the
house is in a tract with a larger minority population.

```r
source("bfair_hmda/run_hmda.R")                      # full audit
RUN_QUICK <- TRUE; source("bfair_hmda/run_hmda.R")   # smoke test (M = 100, B = 49)
RUN_SENS  <- TRUE; source("bfair_hmda/run_hmda.R")   # with sensitivity analyses
```

Data are found in this folder, its parent or `../data/`, or set `RUN_DATA` and
`RUN_CENTROIDS`. If the tract centres are missing, the script downloads them.

| Step | Declaration | File |
|---|---|---|
| 1 Comparability | Continuous merit (log income, DTI, CLTV capped at 150, log loan amount, log property value) residualised on location by SPDE; discrete merit (government-backed, first lien, owner-occupied, units, manufactured) as recorded. Not merit: race, ethnicity, sex, age, lender, tract income or composition. | `R/00_config.R`, `R/02_context.R` |
| 2 Fair world | logit p0 = g(merit) + gamma_0 + B_r(s)' zeta_r; g cross-fitted boosted trees; r = 3 declared, merit-only and r = 2..5 reported | `R/03_fair_world.R` |
| 3 Context | Resident minority share by tract, binomial SPDE, M = 1000 draws | `R/02_context.R` |
| 4-5 | T_dir over draws; T_dec = 51st of 1000; B = 499 fair-world resamples | `R/04_audit.R` |
| 6 Report | Tables, reference figure, frontier, LaTeX snippets | `R/05_report.R` |

Output goes to `output_hmda/`, including `hmda_audit.rds`, CSVs per step,
`tab_hmda_report.tex`, `figures/` and `manifest.txt`.
