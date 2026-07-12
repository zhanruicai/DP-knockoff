library(dHSIC)
library(energy)
library(rmutil)

# Non-private knockoff inference
nonprivate_knockoff <- function(Z, p, support, fdr_target, offset) {
  W <- abs(Z[1:p]) - abs(Z[(p+1):(2*p)])
  t <- knockoff.threshold(W, fdr = fdr_target, offset = offset)
  sel <- sort(which(W >= t))
  
  fdr <- sum(!sel %in% support) / max(1, length(sel))
  power <- sum(support %in% sel) / length(support)
  return(c(fdr, power))
}

# DP knockoff inference with peeling
dp_knockoff <- function(Z, p, support, fdr_target, offset, m, sens, dp_budget) {
  W <- abs(Z[1:p]) - abs(Z[(p+1):(2*p)])
  peeling_out <- peeling(W, m = m, sensitivity = sens, budget = dp_budget)
  W.dp <- peeling_out$stat
  idx.dp <- peeling_out$ind
  
  t <- knockoff.threshold(W.dp, fdr = fdr_target, offset = offset)
  sel <- idx.dp[sort(which(W.dp >= t))]
  
  fdr <- sum(!sel %in% support) / max(1, length(sel))
  power <- sum(support %in% sel) / length(support)
  return(c(fdr, power))
}



peeling = function(W, m, sensitivity, budget = 1){
  ind1 <- c()
  W1 <- W
  for (j in 1:m) {
    ### Define eps_{mu, m} in Algorithm 1
    eps_mu = log(pnorm(budget/(2*sqrt(2*m)))/pnorm(-budget/(2*sqrt(2*m))))
    ### Add Laplace noise to ensure mu/sqrt(2)-GDP for the screening step
    Z = rlaplace(length(W), s = 2*sensitivity/eps_mu)
    ij = which.max(abs(W1) + Z)
    W1[ij] = NA
    ind1 <- c(ind1, ij)
  }
  W2 = W[ind1]
  Z = rnorm(length(W2), sd = sqrt(2*m*sensitivity^2/budget^2))
  return(list(ind = ind1, stat = W2+Z))
}


HSIC_screening = function(X, Y){
  d = ncol(X)
  Z = rep(0, d)
  for(ii in 1:d){
    Z[ii]  = dhsic(X[,ii], Y)$dHSIC
  }
  return(Z)
}

DC_screening = function(X, Y){
  d = ncol(X)
  Z = rep(0, d)
  for(ii in 1:d){
    Z[ii]  = dcov(X[,ii], Y)
  }
  return(Z)
}

Y_nonlinear = function(X, support, signal){
  Xsub = X[,support]
  n = nrow(X)
  y = rowSums(exp(Xsub*signal))+rnorm(n)
  y = (y-min(y))/(max(y)-min(y))
}

hsic_dcov_kernel <- function(X, Y) {
  # X, Y: matrices or vectors (rows = samples)
  if (is.vector(X)) X <- matrix(X, ncol = 1)
  if (is.vector(Y)) Y <- matrix(Y, ncol = 1)
  
  n <- nrow(X)
  
  # Function to compute distance-induced kernel matrix
  dcov_kernel_matrix <- function(Z) {
    norms <- sqrt(rowSums(Z^2))
    distmat <- as.matrix(dist(Z, method = "euclidean"))
    outer(norms, rep(1, n)) + 
      outer(rep(1, n), norms) - 
      distmat
  }
  
  # Compute Gram matrices
  K <- dcov_kernel_matrix(X)
  L <- dcov_kernel_matrix(Y)
  
  # Centering matrix
  H <- diag(n) - matrix(1, n, n)/n
  
  # HSIC (biased estimator)
  hsic_val <- (1/n^2) * sum(K * (H %*% L %*% H))
  
  return(hsic_val)
}

MC_screening <- function(X, Y) {
  n <- length(Y)
  
  # Center X and Y
  X_centered <- scale(X, center = TRUE, scale = FALSE)
  Y_centered <- Y - mean(Y)
  
  # Compute marginal covariance for each column of X
  Z <- t(X_centered) %*% Y_centered / n
  
  return(as.vector(Z))
}
