rm(list = ls())
# Run from this experiment folder so relative paths resolve correctly.
source("DPknockoff_functions.R")
library(knockoff)
library(glmnet)
library(mvtnorm)

### all the arguments you want to vary
args <- commandArgs(TRUE)
p <- as.numeric(args[[1]])              # dimension
dp.budget <- as.numeric(args[[2]])      # privacy budget

print(args)

### --- Global simulation parameters ---
signal    <- 1
n         <- 2000
fdr       <- 0.2
offset    <- 1
rho       <- 0.3
simutime  <- 100
support   <- 1:10
d0        <- 20                         # screening size

### Truncation / clipping parameters
clip_C    <- 1.5                        # clipping bound for X entries
Cy_factor <- 1.5                        # factor used for Y clipping
Cy        <- Cy_factor * sqrt(log(n))

### Bounds for DP calculations
X_entry_max  <- clip_C^2
XY_entry_max <- clip_C * Cy

### Coefficients
beta <- signal * (1:p %in% support)
best_lambda_dp <- d0 / sum(beta^2)

### Covariance structure
Sigma <- outer(1:p, 1:p, function(i, j) rho^abs(i - j)) / 4
mu    <- rep(0, p)

### --- Simulation loop ---
results <- matrix(NA, nrow = simutime, ncol = 4,
                  dimnames = list(NULL, c("fdr.np", "power.np",
                                          "fdr.dp", "power.dp")))

for (jj in 1:simutime) {
  cat("Iteration", jj, "\n")

  dat <- gen_data(n, mu, Sigma, beta, clip_C, Cy)

  res_np <- run_np_knockoff(
    X = dat$X, y = dat$y,
    support = support,
    Sigma = Sigma, mu_pop = mu,
    d0 = d0, clip_C = clip_C
  )

  res_dp <- run_dp_knockoff(
    X = dat$X, y = dat$y,
    support = support,
    Sigma = Sigma, mu_pop = mu,
    d0 = d0, clip_C = clip_C,
    dp_budget = dp.budget,
    best_lambda_dp = best_lambda_dp
  )

  results[jj, ] <- c(res_np$fdr, res_np$power,
                     res_dp$fdr, res_dp$power)
}

result_df <- as.data.frame(results)
print(colMeans(result_df))

filename_save <- paste("./results/", "p", p, "_", "bud", dp.budget, ".rda", sep = "")
save(result_df, file = filename_save)
