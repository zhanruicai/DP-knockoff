rm(list = ls())
# Run from this experiment folder so relative paths resolve correctly.
source("DPknockoff_functions.R")

library(knockoff)
library(dHSIC)
library(energy)
library(rmutil)
library(foreach)
library(doParallel)

### Algorithm 1, case 5: Compare Distance Covariance vs Marginal Correlation screening.
### Data generation: uniform X, nonlinear y

## ---- Arguments ----
args <- commandArgs(TRUE)
n <- as.numeric(args[[1]])

cat("n =", n, "\n")

## ---- Parameters ----
fdr_target <- 0.2
offset <- 1
dp_budget <- 3
p <- 200
k <- 15

mu <- rep(0.5, p)
Sigma <- diag(p) / 12
support <- 1:5

simutime <- 100
ii <- 1
set.seed(ii)

K0 <- 1
sens_dc <- 8 * K0 / n
sens_mc <- 4 / n

m <- length(support) + 5

## ---- Setup parallel backend ----
ncores <- 8
cat("Using", ncores, "cores\n")

cl <- makeCluster(ncores)
registerDoParallel(cl)

## ---- Main simulation: parallel ----
results_list <- foreach(
  jj = 1:simutime,
  .combine = rbind,
  .packages = c("knockoff", "dHSIC", "energy", "rmutil")
) %dopar% {
  
  X <- matrix(runif(n * p, min = 0, max = 1), n, p)
  
  y <- 3 * sin(X[, 1]) +
    2 * X[, 2] +
    X[, 3]^3 +
    2 * X[, 4]^2 +
    1.5 * X[, 5] +
    rnorm(n)
  
  y <- (y - min(y)) / (max(y) - min(y))
  
  Xk <- create.gaussian(X, mu, Sigma, method = "equi")
  X_aug <- cbind(X, Xk)
  
  Z_DC <- DC_screening(X_aug, y)
  Z_MC <- MC_screening(X_aug, y)
  
  np_DC <- nonprivate_knockoff(Z_DC, p, support, fdr_target, offset)
  dp_DC <- dp_knockoff(Z_DC, p, support, fdr_target, offset, m, sens_dc, dp_budget)
  
  np_MC <- nonprivate_knockoff(Z_MC, p, support, fdr_target, offset)
  dp_MC <- dp_knockoff(Z_MC, p, support, fdr_target, offset, m, sens_mc, dp_budget)
  
  c(
    jj,
    np_DC[1], np_DC[2], dp_DC[1], dp_DC[2],
    np_MC[1], np_MC[2], dp_MC[1], dp_MC[2]
  )
}

stopCluster(cl)

## ---- Convert to data frame ----
colnames(results_list) <- c(
  "sim_id",
  "fdr_np_DC", "power_np_DC", "fdr_dp_DC", "power_dp_DC",
  "fdr_np_MC", "power_np_MC", "fdr_dp_MC", "power_dp_MC"
)

results_df <- as.data.frame(results_list)

## ---- Summary ----
means <- colMeans(results_df[, -1])
print(means)

filename_save <- paste("./results/", "n", n, ".rda", sep = "")
save(results_df, file = filename_save)
