# Simulation study (Chapter 6, Appendix C)

Run every script from this folder. Modules are in `R/`.

| Script | Purpose |
|---|---|
| `run_all.R` | Exploratory study: Part I (oracle layer), Part II (feasible Bayesian layer) and the report. `--quick`, `--strict`, `--part1-only`, `--part2-only`, `--report-only` |
| `run_confirm.R` | Confirmatory run, stages C1–C5 (`R/06_confirm_b500.R`); writes `output_confirm/` |
| `run_b16.R` | B16: the feasible audit on the P4 data sets (`R/07_b16_matched.R`) |
| `run_condref.R` | Design-conditional reference for the feasible layer (`R/08_condref.R`) |
| `run_sweep.R` | Oracle-layer sweeps over delta, rho_out and n (`R/09_sweep.R`) |
| `diagnose.R` | Failure locator for a single replicate |

| Module | Contents |
|---|---|
| `R/00_setup.R` | Configuration, execution modes, seed map, utilities, parallel runner |
| `R/01_bfair_core.R` | Peer graph, functionals, SPDE fits, reference distributions, decision statistic |
| `R/02_dgp.R` | Data-generating process |
| `R/03_part1_oracle.R` | Part I scenarios and driver |
| `R/04_part2_bayes.R` | Part II scenarios and driver |
| `R/05_report.R` | Tables, intervals, paired tests and figures |

The order of a full reproduction is `run_all.R --strict`, then `run_confirm.R`,
then `run_b16.R`, `run_condref.R` and `run_sweep.R`. The last three read
`output_confirm/` from the earlier stages and check that they reproduce them.
Each accepts `--check-only` for a fast check that needs no INLA.

Part I and the sweeps need no INLA. Part II, C3, C4, B16 and the feasible
variants of the conditional reference need it.

Figures 6.1, 6.6 and C.2 of the thesis were drawn from these outputs with
separate plotting scripts that are not part of this folder.
