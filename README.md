# Robust Multi-Objective Decision Support under Stochastic Drivers

MATLAB code used to obtain the results of the paper:

**Robust Multi-Objective Decision Support for Water Resources Management under Stochastic Drivers**
L. Selicato, V. R. Coletta, F. Esposito, A. Panagopoulos, V. Pisinaras, A. Pagano, R. Giordano (submitted to *Water Resources Management*).

## Overview

The repository implements a simulation-optimization workflow for water resources management under uncertainty. A stock-and-flow model (SFM) of the Delta sub-area of the Pinios River Basin (Greece) is coupled with multi-objective optimization of groundwater availability (GWA), soil quality (SQ) and average agricultural sustainability (AAS), under a budget on additional intervention effort (`beta` = 0.25, 0.5, 1).

| Stage | Purpose | Scripts |
|---|---|---|
| A | Nominal optimization: 10 `gamultiobj` runs with different seeds | `STEPA_t1.m`, `make_ref.m` |
| B | Optimizer-induced variability (hypervolume, attainment surfaces) and candidate set | `STEPB_t1.m` |
| C | Prior-predictive robustness on 500 driver draws: PND, regret, CVaR, ranking | `STEPC_fix.m` |
| D | Crossed design (5 seeds x 20 draws), variance decomposition, value of re-optimization, sensitivity analyses | `STEP_CROSSED.m`, `CROSSED_ANALYSIS.m`, `CI_CHECK.m`, `BOOT_VARCOMP.m`, `PRIOR_WIDTH.m`, `RANK_SENS.m` |

`HV_COMMON.m` recomputes all hypervolumes with one reference point per budget level, normalized to [0,1].

## Requirements

- MATLAB R2024b
- Global Optimization Toolbox
- Statistics and Machine Learning Toolbox
- Parallel Computing Toolbox (the paper used 8 workers)

## Model files

- `obj_fun3.m`: SFM and objective functions, returned as `[-GWA, -SQ, -AAS]` (minimization)
- `default_theta.m`: baseline parameters
- `sample_theta.m`: sampling of the stochastic drivers from the prior distributions
- `hv3d_min.m`: three-objective hypervolume (minimization)

**Decision vector.** In the code `x` has 10 elements: `x(1)` is the recharge coefficient, fixed at 0.87 (parameter k17 in the paper), and `x(2)`–`x(10)` are the levers x1–x9 of the paper. Note that `theta.k17` in the code is a different quantity, the industrial water demand.

## How to run

Run all scripts from the main folder, in this order.

### 1. Optimization and robustness analysis

```matlab
RUN_BUDGET(0.25, true)          % Stages A-C and crossed design
RUN_BUDGET(0.50, true)
RUN_BUDGET(1.00, true)
RUN_BUDGET(0.25, true, true)    % normalized effort weights
RUN_BUDGET(0.50, true, true)    % normalized effort weights
```

Each call saves its results in a dedicated folder (`budget_025`, `budget_050`, `budget_100`, `budget_025_pesi`, `budget_050_pesi`), read by the scripts of step 2. With 8 workers, the crossed design took about 4.5 hours per budget level and Stage A about 25 minutes. `RUN_BUDGET(beta)` runs Stages A-C only.

### 2. Further analyses

| Script | Results in the paper |
|---|---|
| `VALIDAZIONE_SFM.m` | Model validation (Section 3.1) |
| `PRIOR_WIDTH.m` | Sensitivity to the width of the priors (Section 3.4) |
| `CI_CHECK.m` | Confidence intervals of the driver share and critical prior width (run after `PRIOR_WIDTH.m`) |
| `BOOT_VARCOMP.m` | Bootstrap confidence intervals of the value of re-optimization |
| `TARGET_CHECK.m` | Comparison with current management |
| `COMPROMISE_CHECK.m` | Comparison with the deterministic compromise (Table S7) |
| `RANK_SENS.m` | Number of runs and draws, sensitivity of the ranking (Tables S5-S6) |
| `CONVERGENCE_CHECK.m` | Convergence: `CONVERGENCE_CHECK(400,50)` (Table S4) and `CONVERGENCE_CHECK(800,100)` |

## Reproducibility

Random number streams are seeded explicitly: seeds 1–10 for the nominal runs, seed 1 for the 500 driver draws, and seeds 1–5 with the first 20 draws for the crossed design. Some code comments and log messages are in Italian.

## Citation

If you use this code, please cite the paper above. The full reference and DOI will be added upon publication.

## License

MIT License, see `LICENSE`.

