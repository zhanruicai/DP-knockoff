rm(list = ls())
source("DPknockoff_functions.R")
library(knockoff)
library(glmnet)
library(mvtnorm)

### all the arguments you want to vary: Kn is the screening size 

args <- commandArgs(TRUE)
Kn <- as.numeric(args[[1]])       # simulation times
dp.budget <- as.numeric(args[[2]])        # sample size  

print(args)

signal = 1
n = 2000
fdr = 0.2
offset = 1
#dp.budget = 1
p = 1000
mu = rep(0,p)

### covariance matrix: AR structure
rho = 0.3
Sigma = outer(1:p, 1:p, function(i, j) rho^abs(i - j))
Sigma = Sigma/4 ## Let sd(X) = 1/2
#Hj <- min(2*min(eigen(Sigma)$values), 1)
#Sdiag <- diag(Hj, p)
support <- 1:10
simutime = 100

### screen size based on first half of the dataset
#Kn = 20

### truncation parameter for privacy
Cx = 1.5
C1 = 1.5
Cy = C1*sqrt(log(n))

nonzero = support
beta = signal * (1:p %in% nonzero)
best_lambda_dp <- length(support)/sum(beta^2)

### FDR and power for non-private knockoff
fdr.np0 <- power.np0 <- fdr.dp0 <- power.dp0 <- rep(0, simutime)

for(jj in 1:simutime)
{
  #cat(jj, "\r")
  print(jj)
  X = rmvnorm(n, mu, Sigma)
  X <- pmin(pmax(X, -Cx), Cx)
  y = X %*% beta + rnorm(n)
  y = pmin(pmax(y, -Cy), Cy)
  
  ind_split = sample(1:n, size = n/2, replace = F)
  X1 = X[ind_split,]
  X2 = X[-ind_split,]
  y1 = y[ind_split]
  y2 = y[-ind_split]
  
  ## feature screening on D1, use marginal correlation
  screen_stat =abs(t(X1)%*%y1)/(n/2)
  selected_ind_np = order(screen_stat, decreasing = TRUE)[1:Kn]
  
  ## filtered features
  X2sub = X2[,selected_ind_np]
  
  ## generate knockoff for subset 2
  Xk <- create.gaussian(X2, mu, Sigma, method = "equi")
  Xksub <- Xk[,selected_ind_np]
  Xksub2 <- pmin(pmax(Xksub, -Cx), Cx)
  X_comb <- cbind(X2sub, Xksub2)
  best_lambda = cv.glmnet(X_comb, y2, alpha = 0)$lambda.min
  ridge_model <- glmnet(X_comb, y2, alpha = 0, lambda = best_lambda)
  Z <- as.numeric(ridge_model$beta)
  
  ### NP knockoff
  W <- abs(Z[1:Kn]) - abs(Z[(1:Kn) + Kn])
  t = knockoff.threshold(W, fdr = fdr, offset = offset)
  selected = sort(selected_ind_np[which(W >= t)])
  
  fdr0 <- (sum(!selected%in%nonzero))/max(1, length(selected))
  power0 <- sum(nonzero%in%selected)/length(nonzero)
  fdr.np0[jj] <- fdr0
  power.np0[jj] <- power0
  
  ## conduct DP screening
  screen_stat = Pearson_screening(X1, y1)
  sens = Cx*Cy/n
  screen_result = screening_split(screen_stat, m = Kn,
                                  sensitivity = sens, budget = dp.budget)
  selected_ind_dp = screen_result$ind
  ## select sub matrix
  X2sub = X2[,selected_ind_dp]
  ## generate knockoff
  Xksub <- Xk[,selected_ind_dp]
  Xksub2 <- pmin(pmax(Xksub, -Cx), Cx)
  X_comb <- cbind(X2sub, Xksub2)
  #best_lambda = cv.glmnet(X_comb, y2, alpha = 0)$lambda.min
  ridge_model <- glmnet(X_comb, y2, alpha = 0, lambda = best_lambda_dp)
  Z <- as.numeric(ridge_model$beta)
  d1 <- length(Z)/2
  W <- abs(Z[1:d1]) - abs(Z[(1:d1) + d1])
  ### No need to peel. Just add the noise to W
  sens = Cx^2*Cy*d1*(1/best_lambda_dp)*(1/sqrt(best_lambda_dp))/(n/2)+
    2*Cx*Cy*sqrt(d1)*(1/best_lambda_dp)/(n/2)
  
  Gaussian_noise = rnorm(length(W), sd = sqrt(2*sens^2/dp.budget^2))
  W.dp = W + Gaussian_noise
  t = knockoff.threshold(W.dp, fdr = fdr, offset = offset)
  selected_dp = selected_ind_dp[which(W.dp >= t)]
  
  fdr.dp0[jj] <- (sum(!selected_dp%in%nonzero))/max(1, length(selected_dp))
  power.dp0[jj] <- sum(nonzero%in%selected_dp)/length(nonzero)
}

result = data.frame(fdr.np = fdr.np0, power.np = power.np0,
                    fdr.dp = fdr.dp0, power.dp = power.dp0)
colMeans(result)

filename_save = paste("./results/","Kn", Kn, "dp.budget", dp.budget, ".rda", sep = "")
save(result, file = filename_save)

