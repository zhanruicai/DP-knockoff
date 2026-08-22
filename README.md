# DP-knockoff

Code to reproduce the empirical results in the paper **"Knockoff Inference under Privacy Constraints"**, published in the *Journal of the Royal Statistical Society Series B: Statistical Methodology*.

> **Paper:** Zhanrui Cai, Yingying Fan, and Lan Gao. *Knockoff inference under privacy constraints*. **Journal of the Royal Statistical Society Series B: Statistical Methodology**, qkag120 (2026). DOI: `10.1093/jrsssb/qkag120`.
>
> **Preprint:** arXiv:2506.09690.

---

## Overview

The **model-X knockoff** framework provides finite-sample FDR control for variable selection, but standard knockoff pipelines can leak information about individual records. This repository contains implementations of the **differentially private knockoff (DP-knockoff)** workflows developed in the paper, together with scripts to reproduce the main simulation figures.

The code is organized by algorithm and figure target. Each folder is intended to be self-contained: it includes the simulation driver, DP-knockoff helper functions, SLURM submission scripts, saved results, and a `result_analyze.R` script for generating summary plots.

---

## Repository Structure

| Folder | Algorithm | Figure(s) | Original case name | Description |
| --- | --- | --- | --- | --- |
| `Algorithm2_Figures1-3_HDLinear/` | Algorithm 2 | Figures 1 and 3 | `CaseHDLinear` | High-dimensional linear model with varying signal strength/sample size |
| `Algorithm2_Figure2_HDLinearP/` | Algorithm 2 | Figure 2 | `CaseHDLinearP` | High-dimensional linear model with varying dimension |
| `Algorithm2_Figure4_BudgetN/` | Algorithm 2 | Figure 4 | `CaseBudgetN` | Privacy-budget comparison with varying sample size |
| `Algorithm2_Figure5_BudgetP/` | Algorithm 2 | Figure 5 | `CaseBudgetP` | Privacy-budget comparison with varying dimension |
| `Algorithm2_Figure10_Kn/` | Algorithm 2 | Figure 10 | `CaseKn` | Sensitivity to the value of `Kn` |
| `Algorithm1_Figure6_ScreenLinear/` | Algorithm 1 | Figure 6 | `CaseScreenLinear` | Screening experiment under a linear model |
| `Algorithm1_Figure7_ScreenNonlinear/` | Algorithm 1 | Figure 7 | `CaseScreenNonlinear` | Screening experiment under a nonlinear model |
| `Algorithm1_Figure8_SGDLogisticN/` | Algorithm 1 | Figure 8 | `CaseSGDlogisticN` | Logistic model with DP-SGD and varying sample size |
| `Algorithm1_Figure9_M/` | Algorithm 1 | Figure 9 | `caseM` | Sensitivity to the number of screened variables |

Common files inside each folder:

- `DPknockoff_functions.R`: helper functions used by the simulation.
- `main.R`, `main0.R`, or `main1.R`: simulation entry point.
- `submit.cmd`: SLURM job script.
- `submit.sh`: convenience script for submitting all jobs in the experiment grid.
- `result_analyze.R`: reads files from `results/` and generates PDF figures.
- `results/`: saved `.rda` outputs used by `result_analyze.R`.

---

## Requirements

- R, recommended version `>= 4.1`
- A standard build toolchain for installing R packages
- Optional: a SLURM-based cluster environment for running the provided `submit.sh` / `submit.cmd` scripts

R packages used across the experiments include:

- `knockoff`, `glmnet`, `mvtnorm`
- `foreach`, `doParallel`
- `energy`, `dHSIC`, `rmutil`
- `scriptName`

You may not need every package for every figure.

---

## Running Simulations

To run a full experiment grid on a SLURM cluster, enter the relevant folder and run:

```bash
cd Algorithm2_Figures1-3_HDLinear
bash submit.sh
```

The `submit.cmd` files use relative paths such as `./main1.R`, so they should be submitted from inside their own experiment folder.

---

## Generating Figures

Each `result_analyze.R` script expects to be run from inside its own experiment folder. For example:

```bash
cd Algorithm2_Figures1-3_HDLinear
Rscript result_analyze.R
```

The analysis scripts read saved `.rda` files from `results/` and write generated PDF figures to `results/figure/`.

---

## Organization Notes

This version renames the original case folders to make the algorithm and figure mapping explicit. The `result_analyze.R` scripts were updated from personal absolute Dropbox paths to local relative paths:

- Input data: `./results/`
- Generated figures: `./results/figure/`

Hidden local files such as `.DS_Store` and `.Rhistory` were removed from the organized copy.
