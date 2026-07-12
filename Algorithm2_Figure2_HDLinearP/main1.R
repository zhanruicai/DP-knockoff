rm(list = ls())
# Run from this experiment folder so relative paths resolve correctly.
source("DPknockoff_functions.R")
library(knockoff)
library(glmnet)
library(mvtnorm)

### all the arguments you want to vary
args <- commandArgs(TRUE)
p <- as.numeric(args[[1]])       # dimension
dp.budget <- as.numeric(args[[2]])        # sample size  

print(args)

### --- Global simulation parameters ---
signal     <- 1
n          <- 2000
fdr        <- 0.2
offset     <- 1
#dp.budget  <- 3
#p          <- 1000
rho        <- 0.3
simutime   <- 100
support    <- 1:10
d0         <- 20   # screening size

# Truncation / clipping parameters (clear names)
clip_C      <- 1.5           # used to clip X entries (original Cx/C1 confusion)
Cy_factor   <- 1.5           # original C1 used for Cy calculation
Cy          <- Cy_factor * sqrt(log(n))

# Bounds for DP (derived from clipping)
X_entry_max  <- clip_C^2
XY_entry_max <- clip_C * Cy

# Coefficients
beta <- signal * (1:p %in% support)
best_lambda_dp <- d0 / sum(beta^2)

# DP_SLR parameter C (previously called C1 <- 3 * sqrt(sum(beta^2)) )
# Use a clear name and pass it into DP_SLR_gdp as argument C
C_SLR <- 3 * sqrt(sum(beta^2))

# DP_SLR misc params
eta <- 5
iter <- 2
R <- NULL
s <- d0
ini <- rep(0, p)
B <- 0.5

# total mu budget per Monte-Carlo run for JMLR paper
mu_total <- dp.budget 
# split budget: fraction to DP_SLR vs DP_FDR (tunable)
frac_SLR <- 0.7
mu_SLR_total <- mu_total * frac_SLR
mu_FDR_total <- mu_total * (1 - frac_SLR)

# screening sensitivity used later (depends on clipping)
sens_screening <- clip_C * Cy / n

### --- Covariance structure ---
Sigma <- outer(1:p, 1:p, function(i, j) rho^abs(i - j)) / 4
mu    <- rep(0, p)

### --- Simulation loop ---
results <- matrix(NA, nrow = simutime, ncol = 6,
                  dimnames = list(NULL, c("fdr.np","power.np",
                                          "fdr.dp","power.dp",
                                          "fdr.dp1","power.dp1")))

for (jj in 1:simutime) {
  cat("Iteration", jj, "\n")
  dat <- gen_data(n, mu, Sigma, beta, clip_C, Cy)
  
  res_np   <- run_np_knockoff(dat$X, dat$y, support, Sigma, mu, d0, clip_C)
  res_dp   <- run_dp_knockoff(dat$X, dat$y, support, Sigma, mu, d0, clip_C, dp.budget, best_lambda_dp)
  res_dp1  <- run_dp_fdr(dat$X, dat$y, fdr, support, mu_SLR_total, mu_FDR_total, C_SLR, X_entry_max, XY_entry_max)
  
  results[jj, ] <- c(res_np$fdr, res_np$power,
                     res_dp$fdr, res_dp$power,
                     res_dp1$fdr, res_dp1$power)
}

result_df <- as.data.frame(results)
print(colMeans(result_df))


filename_save = paste("./results/","p", p, "dp.budget", dp.budget, ".rda", sep = "")
save(result_df, file = filename_save)
