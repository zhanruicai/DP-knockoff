# DP-knockoff

Code to reproduce the empirical results in the paper **“Knockoffs Inference under Privacy Constraints”** (arXiv:2506.09690). :contentReference[oaicite:0]{index=0}

> **Paper:** Zhanrui Cai, Yingying Fan, Lan Gao. *Knockoffs Inference under Privacy Constraints*. arXiv:2506.09690 (2025). :contentReference[oaicite:1]{index=1}

---

## Overview

The **model-X knockoff** framework provides finite-sample FDR control for variable selection, but standard knockoff pipelines can leak information about individual records. This repository contains an implementation of the **differentially private knockoff (DP-knockoff)** workflow studied in the paper, together with scripts to generate the figures and supplementary experiments. :contentReference[oaicite:2]{index=2}

---

## Repository structure

The repository is organized by figure/appendix targets:

- `Figure1 & 3/` — scripts to reproduce Figures 1 and 3 in the paper
- `Figure2/` — scripts to reproduce Figure 2
- `Figure4/` — scripts to reproduce Figure 4
- `Figure5/` — scripts to reproduce Figure 5
- `supp/` — supplementary experiments / additional results

Each folder is intended to be **self-contained**: it includes the code to run simulations/experiments and to generate the corresponding plot(s)/table(s).

---

## Requirements

- **R** (recommended: R >= 4.1)
- A standard build toolchain for installing R packages (Rtools on Windows / Xcode CLT on macOS / build-essential on Linux)

Typical R packages used in knockoff + high-dimensional workflows include (you may not need all of them):
- `knockoff`, `glmnet`, `Matrix`, `MASS`, `mvtnorm`
- `ggplot2`, `dplyr`, `tidyr`, `data.table`
- `foreach`, `doParallel` (if parallel runs are enabled)

