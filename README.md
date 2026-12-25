# snrmtlm

R code for the paper "Doubly robust g-estimation of structural nested restricted mean
time lost models under dependent censoring".

The repository has three folders.

| Folder | Content |
|---|---|
| `simulation/` | The estimator, the simulation study, and the scored summaries behind the simulation tables and figures. |
| `application/` | The analysis code for the CARRA Registry application. The registry data are not included. |
| `figures/` | Scripts that draw Figures 1-3 and Web Figure 1. |

## Requirements

- R (the simulations were run with R 4.5.1 inside an Apptainer container on a Slurm cluster).
- Base R only for the estimator and the simulations (`stats`, `splines`, `parallel`).
  `nnet` is optional and is used by one check in `gates_cat.R`. `childsds` is used by
  `jia_build_analytic.R` in the application.
- The `.sh` files are Slurm job scripts and are submitted from `simulation/`. The
  container image path in them is specific to our cluster. The `submit_*.sh` scripts use
  the partition named in the environment variable `PARTITION` when it is set, for example
  `PARTITION=<partition> bash submit_all.sh`; the other job scripts take the partition
  on the command line, for example `sbatch --partition=<partition> prep_cat.sh`.

## The estimator

| File | Content |
|---|---|
| `obs_pipeline.R` | The estimator for a binary treatment: treatment model, censoring model, two-stage centering recursion, survivor-conditioned augmentation, assembly and solve of the estimating equation, standardization to the marginal contrast, and the posterior bootstrap replicate. It also holds the data generator of layers G2 and G3 and the eight simulation cells V1-V8. |
| `cat_pipeline.R` | The extension to categorical treatments (Section 2.10). It is loaded after `obs_pipeline.R` and does not change it. It also holds the data generator of the G4 configurations and the cells K1-K8, K8c and K8d. |

Both files are in `simulation/`, and identical copies are in `application/`, because every
script loads the files it needs from its own folder.

## Simulation study

All scripts in `simulation/` are run from that folder. The replicate-level shard folders
(`shards_*`) and the `.rds` objects written by the scripts are not in the repository. The
scored summaries (`.txt` and `.tex`) are included.

### Binary treatment: layers G2 (null) and G3 (non-null)

| Step | Script | Output |
|---|---|---|
| Targets | `truths.R`, `array_truths_precise.R` (`truths_precise.sh`) | `array_truths_precise_G2.rds`, `array_truths_precise_G3.rds` |
| Production array | `run_array.R` (`array_cell.sh`, `submit_all.sh`) | `shards_array_<layer>/` |
| Scoring | `make_array_tables.R` | `array_tables_<layer>.txt`, `array_replevel_<layer>.rds`, `array_pbsd_<layer>.rds` |
| IPCW comparator | `make_hsm_table.R` | `hsm_table_<layer>.txt` |
| Web Tables 4 and 5 | `make_webtables_binary.R` | `webtables_binary.tex` |

Figures 1 and 2 of the main text show the numbers of Web Tables 4 and 5.

Checks and diagnostics for the binary layers:

| Script | Purpose | Output |
|---|---|---|
| `recursion_check.R` | The standardization recursion (Web Algorithm 5) against a hand calculation and against a closed-form contrast. | printed |
| `exact_design_check.R` | The whole estimator on a design in which the structural model holds exactly and the truth is known in closed form. | printed |
| `path_check.R` | Hand-computed path check of the timeline convention (Web Appendix C.5). | printed |
| `ice_stage1_check.R`, `ice_wiring_check.R` (`wiring_check.sh`) | Checks of the centering recursion against its oracle. | printed |
| `pilot_table.R` (`obs_pilot.sh`) | Pilot run (Web Appendix C.6). | `pilot_table.txt` |
| `oracle_cells.R`, `oracle_cells_v2.R`, `run_oracle.R` (`oracle_cell.sh`), `make_oracle_tables.R` | Oracle duplicate of cell V5 (Web Appendix C.2). | `oracle_tables_G3.txt`, `oracle_replevel_G3.rds` |
| `ridge_check.R` (`ridge_check.sh`) | Effect of the ridge in the solve. | `ridge_check_*.rds` |
| `hsm_benchmark_rerun.R` (`run_hsm_benchmark_rerun.sh`) | Benchmark on the simulation design of Hagiwara, Shinozaki and Matsuyama (2020). | `hsm_benchmark_results.txt`, `hsm_benchmark_results.rds` |

### Categorical treatment: configurations G4null, G4P, G4N, G4R

| Step | Script | Output |
|---|---|---|
| Preparation | `prep_cat.sh` runs `smoke_cat.R`, `calibrate_cat.R`, `gates_cat.R` and `array_truths_cat.R` in this order | `par_cat.rds`, `array_truths_cat_<config>.rds` |
| Precise targets | `truths_cat.R`, `array_truths_cat.R` (`truths_precise_cat.sh`) | `array_truths_cat_<config>.rds` |
| Production array | `run_array_cat.R` (`array_cell_cat.sh`, `submit_all_cat.sh`) | `shards_arraycat_<config>/` |
| Scoring | `make_tables_cat.R` | `array_tables_cat_<config>.txt`, `array_replevel_cat_<config>.rds` |
| Oracle duplicate of K2 in G4null | `oracle_k2_null_cat.R` | `oracle_k2_null_000.rds` |
| Web Tables 6 and 7 | `make_webtables_cat.R` | `webtables_cat.tex` |

Table 2 of the main text and Web Figure 1 show numbers of Web Table 6.

### Restricted-transition variant G4-S (Web Appendix C.4)

| Step | Script | Output |
|---|---|---|
| Preparation | `prep_g4s.sh` runs `g4s_cat.R calibrate`, `reduce`, `wiring` and `truths` | `par_cat_g4s.rds`, `array_truths_g4s.rds` |
| Cells K1-S and K2-S | `submit_g4s.sh` runs `g4s_cat.R run <cell> <task>` | `shards_g4s/` |
| Scoring | `g4s_cat.R tables` | `g4s_tables.txt` |
| Diagnostics for K1-S | `g4s_ridge_check.R`, `oracle_k1s_g4s.R`, `oracle_e_k1s_g4s.R`, `target_check_g4s.R`, `nscale_k1s_g4s.R` | `oracle_k1s_g4s_000.rds`, `oracle_e_k1s_g4s_000.rds`, `target_check_g4s.rds`, `nscale_k1s_g4s.rds` |

### Settings and seeds

Production cells use n = 6000, 500 replicates and S = 400 posterior bootstrap draws.
Replicate `rep` of the binary and G4 arrays uses data seed 70000 + `rep`, common to all
cells, and replicate `rep` of G4-S uses 80000 + `rep`. Other seeds are set in the scripts.

### Notes on the saved files

- Labels inside the result files. `PIPE_VERSION` (`2026-12-21`) and `CAT_VERSION`
  (`2026-10-21-cat-PROPOSED`) are internal labels that the scripts write into every
  result file.
- `array_tables_*.txt`, `g4s_tables.txt`, `oracle_tables_G3.txt`, `webtables_binary.tex`
  and `webtables_cat.tex` are the output of the scoring scripts in this repository.
- `hsm_table_<layer>.txt`, `pilot_table.txt` and `hsm_benchmark_results.txt` come from
  earlier runs and were not regenerated. The first two report the structural coefficients
  only, and the benchmark script has its own standardization step. One header label in
  `hsm_benchmark_results.txt` was shortened after the run; no number was changed.
- "Prespecified" means specified in the simulation plan before the production runs
  (Web Appendix C.4 and C.6).

## Application

The CARRA Registry data analyzed in Section 4 are not distributed with this code.
Researchers with authorized access to the registry data can rerun the analysis with the
scripts in `application/`.

| Analysis | Scripts | Paper |
|---|---|---|
| Binary treatment (continue or taper versus stop) | `jia_config.R`, `jia_build_analytic.R`, `jia_prepare.R`, `jia_adapter.R`, `jia_analysis.R`, `jia_run.R`, `jia_sensitivity.R` | Table 3, Figure 3, Section 4 |
| Three-level treatment (stop, taper, continue) | `jia_cat_config.R`, `jia_cat_prepare.R`, `jia_cat_adapter.R`, `jia_cat_analysis.R` | Web Table 3, Figure 3, Web Appendix C.7 |
| Tests on synthetic data | `jia_faketest.R`, `jia_cat_faketest.R` | |
| Counts describing the placement of the records on the six-month grid (totals only) | `jia_timeline_check.R` | |

Run order, from `application/`:

```
Rscript jia_build_analytic.R # analytic file from the registry extracts
Rscript jia_prepare.R        # analysis object and data audit
Rscript jia_analysis.R       # binary analysis
Rscript jia_sensitivity.R    # sensitivity analyses
Rscript jia_cat_prepare.R    # three-level recoding, after jia_prepare.R
Rscript jia_cat_analysis.R   # three-level analysis
```

The contrasts are RMTL differences relative to stopping at baseline, over m six-month
intervals; negative values favor staying on therapy.

## Figures

```
Rscript figures/make_figures.R       # Figures 1-3
Rscript figures/make_web_figure.R    # Web Figure 1
```

The numbers plotted are typed into the two scripts from the paper's tables, so the
scripts need no package and no data file.
