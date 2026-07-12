rm(list = ls())
# Run from this experiment folder so relative paths resolve correctly.
source("DPknockoff_functions.R")
library(knockoff)

### Algorithm 1: Logistic regression with SGD.
### X in [-1, 1], beta = 1 on support.

### all the arguments you want to vary
args <- commandArgs(TRUE)
dp_budget <- as.numeric(args[[1]])       # simulation times
n <- as.numeric(args[[2]])        # sample size  

## Parameters
fdr_target <- 0.2
offset <- 1
#dp_budget <- 2
p <- 400
k <- 15
mu <- rep(0, p)
Sigma <- diag(p) / 3
signal <- 1.5
support <- nonzero <- 1:5
s0 <- length(support)
simutime <- 100

L1 <- sqrt(s0)
L2 <- s0 / 4
c1 <- 0.5

#n <- 1000
cat("n =", n, "dp_budget = ", dp_budget, "\n")

sens <- 4 * (L1 / L2) * n^(-c1)
cat("Sensitivity =", sens, "\n")

m <- length(support) + 5

## ---- Preallocate results ----
# Columns: sim_id | fdr_nonprivate | power_nonprivate | fdr_dp | power_dp
results_mat <- matrix(NA, nrow = simutime, ncol = 5)

## ---- Main simulation ----
for (jj in 1:simutime) {
  cat("Sim iteration:", jj, "\r")
  
  # X in [-1, 1]
  X <- matrix(runif(n * p, -1, 1), n, p)
  
  # Linear predictor with chosen support
  eta <- rowSums(X[, support] * signal)
  prob <- 1 / (1 + exp(-eta))   # logistic probability
  
  # Binary response
  y <- rbinom(n, size = 1, prob = prob)
  
  # Knockoff
  Xk <- create.gaussian(X, mu, Sigma, method = "equi")
  X_comb <- cbind(X, Xk)
  
  # Estimate coefficients via SGD logistic regression
  est_coef <- logistic_sgd(X_comb, y, c1 = c1, L2 = L2, n_epochs = 1)
  Z <- est_coef$beta
  
  # Non-private knockoff
  np_res <- nonprivate_knockoff(Z, p, support, fdr_target, offset)
  
  # DP knockoff
  dp_res <- dp_knockoff(Z, p, support, fdr_target, offset, m, sens, dp_budget)
  
  # Save results
  results_mat[jj, ] <- c(jj, np_res[1], np_res[2], dp_res[1], dp_res[2])
}

## ---- Convert to data frame ----
colnames(results_mat) <- c("sim_id", "fdr_nonprivate", "power_nonprivate", "fdr_dp", "power_dp")
results_df <- as.data.frame(results_mat)

## ---- Summary ----
means <- colMeans(results_df[ , -1])  # exclude sim_id
print(means)

filename_save = paste("./results/","n", n, "_", "dp_budget", dp_budget, ".rda", sep = "")
save(results_df, file = filename_save)

