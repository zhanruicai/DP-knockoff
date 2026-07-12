library(dHSIC)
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

logistic_sgd <- function(X, y, c1, L2, n_epochs = 1) {
  n <- nrow(X)
  p <- ncol(X)
  
  # Initialize coefficients
  beta <- rep(0, p)
  
  # Store loss if needed
  losses <- numeric(n * n_epochs)
  
  # SGD loop
  iter <- 1
  for (epoch in 1:n_epochs) {
    for (t in 1:n) {
      # Step size
      eta_t <- t^(-c1) / L2
      
      # Take the t-th sample
      x_t <- X[t, ]
      y_t <- y[t]
      
      # Predicted probability
      p_t <- 1 / (1 + exp(-sum(x_t * beta)))
      
      # Gradient for logistic regression
      grad_t <- (p_t - y_t) * x_t
      
      # Update
      beta <- beta - eta_t * grad_t
      
      # Record instantaneous logistic loss
      losses[iter] <- - (y_t * log(p_t + 1e-12) + (1 - y_t) * log(1 - p_t + 1e-12))
      iter <- iter + 1
    }
  }
  
  return(list(beta = beta, losses = losses))
}


# Ridge Regression SGD function
ridge_sgd <- function(X, y, lambda, c1, L2, n_epochs = 1) {
  n <- nrow(X)
  p <- ncol(X)
  
  # Initialize coefficients
  beta <- rep(0, p)
  
  # Store loss if needed
  losses <- numeric(n * n_epochs)
  
  # SGD loop
  iter <- 1
  for (epoch in 1:n_epochs) {
    for (t in 1:n) {
      # Step size
      eta_t <- t^(-c1) / L2
      
      # Take the t-th sample
      x_t <- X[t, ]
      y_t <- y[t]
      
      # Gradient for ridge regression
      grad_t <- -2 * x_t * (y_t - sum(x_t * beta)) + 2 * lambda * beta
      
      # Update
      beta <- beta - eta_t * grad_t
      
      # Record instantaneous loss
      losses[iter] <- (y_t - sum(x_t * beta))^2 + lambda * sum(beta^2)
      iter <- iter + 1
    }
  }
  
  return(list(beta = beta, losses = losses))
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

MC_screening = function(X, Y){
  Z = t(X)%*%Y
  n = length(Y)
  return(Z/n)
}


Y_nonlinear = function(X, support, signal){
  Xsub = X[,support]
  n = nrow(X)
  #betas = runif(1)
  rowSums(exp(Xsub))+rnorm(n)
}



