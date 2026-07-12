rm(list = ls())
# Run from this experiment folder so relative paths resolve correctly.
source("DPknockoff_functions.R")
library(knockoff)
library(scriptName)

### Algorithm 1, use marginal correlation as the screening statistics. Vary the peeling size m.

### all the arguments you want to vary
args <- commandArgs(TRUE)
m <- as.numeric(args[[1]])        # the peeling size  
dp.budget <- as.numeric(args[[2]])       # dp budget

fdr = 0.2
offset = 1
#dp.budget = 1
p=200 
mu = rep(0,p); Sigma = diag(p)
signal <- 1
support <- 1:5
K0 = dnorm(0)
simutime = 100
n = 2000
Cx = 2
Cy = 2*sqrt(log(n))
sens = 4*Cx*Cy/n
#m = length(support)+5
print(paste("m =", m, ",", "dp.budget = ", dp.budget))

fdr.np0 <- power.np0 <- fdr.np1 <- power.np1 <- rep(0, simutime)

for(jj in 1:simutime)
{
  cat(jj, "\r")
  X = matrix(rnorm(n*p),n)
  X <- pmax(pmin(X, Cx), -Cx)
  nonzero = support
  y = rowSums(X[,support]*signal) + rnorm(n)
  y <- pmax(pmin(y, Cy), -Cy)
  
  ## generate knockoff
  Xk <- create.gaussian(X, mu, Sigma, method = "equi")
  Z <- MC_screening(cbind(X, Xk), y)
  orig = 1:p
  
  W <- abs(Z[orig]) - abs(Z[orig + p])
  
  ### DP knockoff: perform truncation on x*y
  
  MP_result = peeling(W, m = m, sensitivity = sens, budget = dp.budget)
  W.dp = MP_result$stat
  ind.dp = MP_result$ind
  t = knockoff.threshold(W.dp, fdr = fdr, offset = offset)
  selected = ind.dp[sort(which(W.dp >= t))]
  fdr1 <- (sum(!selected%in%nonzero))/max(1, length(selected))
  power1 <- sum(nonzero%in%selected)/length(nonzero)
  
  fdr.np1[jj] <- fdr1
  power.np1[jj] <- power1
  
}

result = list(fdr.np = fdr.np0, power.np = power.np0, 
              fdr.dp = fdr.np1, power.dp = power.np1)
filename_save = paste("./results/","m", m, "_", "dp.budget", dp.budget, ".rda", sep = "")
save(result, file = filename_save)
