library(dHSIC)
library(rmutil)

X_generate = function(n, p, rho){
  X = matrix(NA, nrow = n, ncol = p)
  X[,1] = rnorm(n)
  for (j in 2:p) {
    X[,j] = rho*X[,j-1] + sqrt(1-rho^2)*rnorm(n)
  }
  X
}

peeling = function(W, m, sensitivity, budget = 1){
  ind1 <- c()
  W1 <- W
  for (j in 1:m) {
    Z = rnorm(length(W), sd = sqrt(8*m*sensitivity^2/budget^2))
    ij = which.max(abs(W1) + Z)
    W1[ij] = NA
    ind1 <- c(ind1, ij)
  }
  W2 = W[ind1]
  Z = rnorm(length(W2), sd = sqrt(8*m*sensitivity^2/budget^2))
  return(list(ind = ind1, stat = W2+Z))
}

### Algorithm 2
screening_split_Lap = function(screen_stat, m, sensitivity, budget = 1){
  ind1 <- c()
  noisy_stat <- screen_stat
  for (j in 1:m) {
    ### Define eps_{mu, Kn} in Algorithm 2
    eps_mu = log(pnorm(budget/(2*sqrt(2*m)))/pnorm(-budget/(2*sqrt(2*m))))
    ### Add Laplace noise to ensure mu/sqrt(2)-GDP for the screening step
    Z = rlaplace(length(screen_stat), s = 2*sensitivity/eps_mu)
    ij = which.max(abs(noisy_stat) + Z)
    noisy_stat[ij] = NA
    ind1 <- c(ind1, ij)
  }
  ### For Algorithm 2 (screening), only return the index.
  return(list(ind = ind1))
}

screening_split = function(screen_stat, m, sensitivity, budget = 1){
  ind1 <- c()
  noisy_stat <- screen_stat
  for (j in 1:m) {
    Z = rnorm(length(screen_stat), sd = sqrt(16*m*sensitivity^2/budget^2))
    ij = which.max(abs(noisy_stat) + Z)
    noisy_stat[ij] = NA
    ind1 <- c(ind1, ij)
  }
  selected_stat = screen_stat[ind1]
  Z = rnorm(length(selected_stat), sd = sqrt(16*m*sensitivity^2/budget^2))
  return(list(ind = ind1, stat = selected_stat+Z))
}

Pearson_screening = function(X, Y){
  n1 = length(Y)
  Z = t(X)%*%Y/n1
  return(abs(Z))
}

HSIC_screening = function(X, Y){
  d = ncol(X)
  Z = rep(0, d)
  for(ii in 1:d){
    Z[ii]  = dhsic(X[,ii], Y)$dHSIC
  }
  return(Z)
}

Y_nonlinear = function(X, support, signal){
  Xsub = X[,support]
  n = nrow(X)
  rowSums(exp(Xsub*signal))+rnorm(n)
}


