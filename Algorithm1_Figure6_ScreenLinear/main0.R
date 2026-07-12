rm(list = ls())
# Run from this experiment folder so relative paths resolve correctly.
source("DPknockoff_functions.R")
library(knockoff)
library(foreach)
library(doParallel)
library(rmutil)

### Algorithm 1, case 5: Compare Distance Covariance vs Marginal Correlation screening.
### Data generation: uniform X, linear y.

### Arguments
args <- commandArgs(TRUE)
n <- as.numeric(args[[1]])        # sample size  

## Parameters
fdr_target <- 0.2
offset <- 1
dp_budget <- 3
p <- 200
k <- 15
mu <- rep(0.5, p)
Sigma <- diag(p)/12
support <- 1:5
simutime <- 100
ii <- 1
set.seed(ii)

cat("n =", n, ", ii =", ii, "\n")

K0 <- 1
sens_dc <- 8 * K0 / n
sens_mc <- 2*2 / n
m <- length(support) + 5

## ---- Setup parallel backend ----
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = 1))
ncores <- 8
cl <- makeCluster(ncores)
registerDoParallel(cl)

## ---- Main simulation (parallelized) ----
results_list <- foreach(jj = 1:simutime, .combine = rbind,
                        .packages = c("knockoff", "energy", "rmutil")) %dopar% {
                          # Generate X
                          X <- matrix(runif(n * p, min = 0, max = 1), n, p)
                          
                          # Linear signal in y
                          y <- 1.5*(X[,1] + X[,2] + X[,3] + X[,4] + X[,5]) + rnorm(n)
                          y <- (y - min(y)) / (max(y) - min(y))
                          
                          # Generate knockoffs
                          Xk <- create.gaussian(X, mu, Sigma, method = "equi")
                          X_aug <- cbind(X, Xk)
                          
                          # Screening statistics
                          Z_DC <- DC_screening(X_aug, y)   # distance covariance
                          Z_MC <- MC_screening(X_aug, y)   # marginal correlation
                          
                          # Knockoff inference: Distance Covariance
                          np_DC <- nonprivate_knockoff(Z_DC, p, support, fdr_target, offset)
                          dp_DC <- dp_knockoff(Z_DC, p, support, fdr_target, offset, m, sens_dc, dp_budget)
                          
                          # Knockoff inference: Marginal Correlation
                          np_MC <- nonprivate_knockoff(Z_MC, p, support, fdr_target, offset)
                          dp_MC <- dp_knockoff(Z_MC, p, support, fdr_target, offset, m, sens_mc, dp_budget)
                          
                          # Return result row
                          c(jj, np_DC[1], np_DC[2], dp_DC[1], dp_DC[2],
                            np_MC[1], np_MC[2], dp_MC[1], dp_MC[2])
                        }

stopCluster(cl)

## ---- Convert to data frame ----
colnames(results_list) <- c("sim_id",
                            "fdr_np_DC", "power_np_DC", "fdr_dp_DC", "power_dp_DC",
                            "fdr_np_MC", "power_np_MC", "fdr_dp_MC", "power_dp_MC")
results_df <- as.data.frame(results_list)

## ---- Summary ----
means <- colMeans(results_df[ , -1])  # exclude sim_id
print(means)

filename_save = paste("./results/","n", n, ".rda", sep = "")
save(results_df, file = filename_save)
