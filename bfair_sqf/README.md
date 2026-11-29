# SQF audit: NYPD stops, 2025 (Chapter 7)

Among comparable stops, are people stopped where most of those stopped are
Black or Hispanic frisked more often than a fair practice would produce?
Frisk is the declared primary outcome; search and physical force are secondary
(Holm).

```sh
cd bfair_sqf
Rscript run_sqf.R --data ../data/sqf-2025.xlsx --quick   # smoke test
Rscript run_sqf.R --data ../data/sqf-2025.xlsx           # full audit
Rscript run_sqf.R --data ../data/sqf-2025.xlsx --sens    # with sensitivity analyses
```

`--no-inla` replaces the SPDE surface by a k-NN stand-in, for testing only.
The calibration is dense matrix algebra; an optimised BLAS (Accelerate on
macOS, OpenBLAS elsewhere) makes it much faster.

| Step | Declaration | File |
|---|---|---|
| 1 Comparability | Merit = recorded stop circumstances (suspected crime, background, actions, initiation, setting), all binary and not residualised. Not merit: demographics, officer, precinct, location. | `R/00_config.R`, `R/01_data.R` |
| 2 Fair world | logit p0 = g(merit) + gamma_0 + B_r(s)' zeta_r; g cross-fitted boosted trees; r = 3 declared, merit-only and r = 2..5 reported. One uniform per incident, shared by people stopped together. | `R/03_fair_world.R` |
| 3 Context | Bernoulli SPDE for A = Black or Hispanic among stops; M = 1000 draws | `R/02_context.R` |
| 4-5 | T_dir over draws; T_dec = 51st of 1000; peer graph k = 20 with random tie-breaking; B = 499 resamples per fair world | `R/04_audit.R` |
| 6 Report | Report table, reference figures, frontier, surface map, precinct table (descriptive) | `R/05_report.R` |

`run_sqf_multinomial.R` replaces the binary context by a four-category
multinomial SPDE surface (Black; Hispanic; Other; White as reference) and tests
the Black and Hispanic contexts jointly with single-step max-T calibration
(`R/06_multinomial.R`).

`R/bfair_core_subset.R` holds the functions of
`bfair_simulation/R/01_bfair_core.R` that the audits use. `--core PATH` sources
the full core instead.
