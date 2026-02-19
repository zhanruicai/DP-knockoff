library(dHSIC)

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

#np_screen_knockoff = function()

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

# ---------------------------
# Helper: clipping utils
# ---------------------------
clip_vec <- function(v, lower, upper) {
  pmin(upper, pmax(lower, v))
}

# ---------------------------
# NHT_gdp: Noisy hard-thresholding under μ-GDP
# Single-noise-vector approach for simplicity and better composition.
# v: vector to select from
# s: number of nonzeros to keep
# mu_total_for_NHT: total μ budget allocated to this NHT call (per-call)
# sens_v: L2 or per-entry sensitivity for v; here we use per-entry sensitivity
# ---------------------------
NHT_gdp <- function(v, s, mu_total_for_NHT, sens_v) {
  d <- length(v)
  if (s <= 0) return(rep(0, d))
  # we treat sens_v as per-coordinate sensitivity (conservative)
  sd_noise <- sens_v / mu_total_for_NHT
  # add one Gaussian noise vector (independent across coordinates)
  w <- rnorm(n = d, mean = 0, sd = sd_noise)
  noisy_scores <- abs(v) + abs(w)
  S_idx <- order(noisy_scores, decreasing = TRUE)[1:s]
  
  out <- numeric(d)
  # add a fresh Gaussian perturbation to selected coordinates (same sd, independent)
  out[S_idx] <- v[S_idx] + rnorm(n = s, mean = 0, sd = sd_noise)
  return(out)
}

# ---------------------------
# DP_SLR_gdp: DP sparse linear regression under μ-GDP
# - Replaces NHT with NHT_gdp
# - Assumes input X,Y are already clipped to known bounds (so sens is computable)
# - mu_NHT_total: total μ allocated to the whole DP_SLR call (this will be split across iterations using sqrt composition)
# ---------------------------
DP_SLR_gdp <- function(X, Y, eta, mu_NHT_total, iter, R, s, ini, B) {
  n <- length(Y)
  p <- ncol(X)
  beta_ini <- ini
  
  # per-coordinate sensitivity of beta_grad (after update) is eta * B / n
  sens_v_per_coord <- eta * B / n
  
  # split mu_NHT_total across iterations using sqrt composition:
  # we want sqrt(sum mu_iter^2) = mu_NHT_total -> if all equal -> mu_iter = mu_NHT_total / sqrt(iter)
  mu_per_iter <- mu_NHT_total / sqrt(max(1, iter))
  
  for (t in 1:iter) {
    grad <- rep(0, p)
    # compute the clipped (coordinatewise) gradient sum
    for (i in 1:n) {
      gr <- as.vector(X[i, ]) * as.vector(X[i, ] %*% beta_ini - Y[i])
      # preserve sign: gr/abs(gr) * pmin(abs(gr), B)
      # handle zero coordinates safely
      sign_gr <- ifelse(abs(gr) == 0, 0, gr / abs(gr))
      grad <- grad + sign_gr * pmin(abs(gr), B)
    }
    beta_grad <- beta_ini - eta * grad / n
    
    # apply noisy hard thresholding with GDP calibration
    beta_ini <- NHT_gdp(v = beta_grad,
                        s = s,
                        mu_total_for_NHT = mu_per_iter,
                        sens_v = sens_v_per_coord)
    # optional projection to ball of radius C (uncomment if desired)
    # if (sqrt(sum(beta_ini^2)) > C) { beta_ini <- beta_ini / sqrt(sum(beta_ini^2)) * C }
  }
  return(beta_ini)
}

# ---------------------------
# DP_FDR_gdp: DP refit + FDR thresholding under μ-GDP
# - Adds GDP-calibrated Gaussian noise to SigX and SigY
# - Requires X and Y clipped so per-entry sensitivities are known
# - mu_SigX_total, mu_SigY_total: μ budget for SigX and SigY respectively
# ---------------------------
DP_FDR_gdp <- function(X, Y, fdr, mu_SigX_total, mu_SigY_total, q, S, beta_adaptive, X_entry_max, XY_entry_max) {
  # X: full design for the second stage (n x p_full)
  # S: indices selected from adaptive step (length pS)
  n <- nrow(X)
  pS <- length(S)
  if (pS == 0) return(integer(0))
  
  SigX <- t(X[, S]) %*% X[, S] / n       # pS x pS
  SigY <- t(X[, S]) %*% Y / n           # pS
  
  # per-entry sensitivities (conservative): entries of SigX (i,j) change by at most X_entry_max / n
  sens_SigX_entry <- X_entry_max / n
  sens_SigY_entry <- XY_entry_max / n
  
  # divide mu budgets between entries: we treat whole matrix/vector noise as separate mechanisms,
  # but simplest is to use mu_SigX_total as the μ for all entries (one vectorized mechanism)
  sd_SigX_entry <- sens_SigX_entry / mu_SigX_total
  sd_SigY_entry <- sens_SigY_entry / mu_SigY_total
  
  # symmetric noise matrix for SigX
  NXXe <- rnorm(n = pS * pS, mean = 0, sd = sd_SigX_entry)
  NXX <- matrix(data = NA, nrow = pS, ncol = pS)
  for (i in 1:pS) {
    for (j in i:pS) {
      NXX[i, j] <- NXXe[(i - 1) * pS + j]
      NXX[j, i] <- NXX[i, j]
    }
  }
  
  NXY <- rnorm(n = pS, mean = 0, sd = sd_SigY_entry)
  
  # compute noisy OLS
  beta_ols <- solve(SigX + NXX, SigY + NXY)
  
  M <- sign(beta_ols * beta_adaptive[S]) * (abs(beta_adaptive[S]) + abs(beta_ols))
  M <- as.numeric(M)
  tau_candi <- c(0, abs(M)[order(abs(M))])
  i <- 0
  eFDP <- 1
  ind <- TRUE
  while (ind) {
    i <- i + 1
    tau <- tau_candi[i]
    eFDP <- length(which(M < -tau)) / max(length(which(M > tau)), 1)
    if (eFDP < fdr) ind <- FALSE
    if (i >= length(tau_candi)) break
  }
  return(S[which(M > tau)])
}

# Data generation (clipping uses clip_C and Cy)
gen_data <- function(n, mu, Sigma, beta, clip_C, Cy) {
  X <- rmvnorm(n, mu, Sigma)
  X <- pmin(pmax(X, -clip_C), clip_C)
  y <- X %*% beta + rnorm(n)
  y <- pmin(pmax(y, -Cy), Cy)
  list(X = X, y = as.numeric(y))
}

# DP-FDR pipeline (uses DP_SLR_gdp and DP_FDR_gdp from your sourced file)
run_dp_fdr <- function(X, y, fdr, support, mu_SLR_total, mu_FDR_total, C_SLR, X_entry_max, XY_entry_max) {
  # Run DP-SLR (GDP version) 
  beta_adaptive <- DP_SLR_gdp(
    X = X, Y = y,
    eta = eta, mu_NHT_total = mu_SLR_total,
    iter = iter, R = R, s = s,
    ini = ini, B = B
  )
  
  S <- which(beta_adaptive != 0)
  if (length(S) == 0) return(list(fdr = 0, power = 0))
  
  mu_SigX <- mu_FDR_total / sqrt(2)
  mu_SigY <- mu_FDR_total / sqrt(2)
  
  DP_select <- DP_FDR_gdp(
    X = X, Y = y, fdr = fdr,
    mu_SigX_total = mu_SigX,
    mu_SigY_total = mu_SigY,
    q = NULL, S = S, beta_adaptive = beta_adaptive,
    X_entry_max = X_entry_max, XY_entry_max = XY_entry_max
  )
  
  fdr1   <- if (length(DP_select) == 0) 0 else sum(!DP_select %in% support) / max(1, length(DP_select))
  power1 <- sum(DP_select %in% support) / length(support)
  list(fdr = fdr1, power = power1)
}

# Non-private knockoff pipeline
run_np_knockoff <- function(X, y, support, Sigma, mu_pop, d0, clip_C) {
  n <- nrow(X)
  idx <- sample(1:n, n/2)
  X1 <- X[idx, ];  X2 <- X[-idx, ]
  y1 <- y[idx];    y2 <- y[-idx]
  
  screen_stat <- abs(t(X1) %*% y1) / (n/2)
  selected <- order(screen_stat, decreasing = TRUE)[1:d0]
  
  X2sub <- X2[, selected, drop = FALSE]
  Xk    <- create.gaussian(X2, mu_pop, Sigma, method = "equi")
  Xksub <- pmin(pmax(Xk[, selected, drop = FALSE], -clip_C), clip_C)
  X_comb <- cbind(X2sub, Xksub)
  
  best_lambda <- cv.glmnet(X_comb, y2, alpha = 0)$lambda.min
  ridge_model <- glmnet(X_comb, y2, alpha = 0, lambda = best_lambda)
  Z <- as.numeric(ridge_model$beta)
  
  dsel <- length(selected)
  W <- abs(Z[1:dsel]) - abs(Z[(1:dsel) + dsel])
  t <- knockoff.threshold(W, fdr = fdr, offset = offset)
  selected_final <- selected[which(W >= t)]
  
  fdr0   <- if (length(selected_final) == 0) 0 else sum(!selected_final %in% support) / length(selected_final)
  power0 <- sum(selected_final %in% support) / length(support)
  list(fdr = fdr0, power = power0)
}

# DP knockoff pipeline (screening -> knockoff with DP noise)
run_dp_knockoff <- function(X, y, support, Sigma, mu_pop, d0, clip_C, dp_budget, best_lambda_dp) {
  n <- nrow(X)
  idx <- sample(1:n, n/2)
  X1 <- X[idx, ];  X2 <- X[-idx, ]
  y1 <- y[idx];    y2 <- y[-idx]
  
  # DP screening (using your screening_split wrapper)
  screen_stat <- Pearson_screening(X1, y1)
  sens <- clip_C * Cy / n
  screen_result <- screening_split(
    screen_stat, m = length(support) + 10,
    sensitivity = sens, budget = dp_budget
  )
  selected <- screen_result$ind
  if (length(selected) == 0) return(list(fdr = 0, power = 0))
  
  X2sub <- X2[, selected, drop = FALSE]
  Xk    <- create.gaussian(X2, mu_pop, Sigma, method = "equi")
  Xksub <- pmin(pmax(Xk[, selected, drop = FALSE], -clip_C), clip_C)
  X_comb <- cbind(X2sub, Xksub)
  
  ridge_model <- glmnet(X_comb, y2, alpha = 0, lambda = best_lambda_dp)
  Z <- as.numeric(ridge_model$beta)
  d1 <- length(Z) / 2
  W <- abs(Z[1:d1]) - abs(Z[(1:d1) + d1])
  
  # sensitivity for W (same formula as in your original code)
  sensW <- clip_C^2 * Cy * d1 * (1/best_lambda_dp) * (1/sqrt(best_lambda_dp)) / (n/2) +
    2 * clip_C * Cy * sqrt(d1) * (1/best_lambda_dp) / (n/2)
  
  W.dp <- W + rnorm(length(W), sd = sqrt(2 * sensW^2 / dp_budget^2))
  t <- knockoff.threshold(W.dp, fdr = fdr, offset = offset)
  selected_dp <- selected[which(W.dp >= t)]
  
  fdr.dp   <- if (length(selected_dp) == 0) 0 else sum(!selected_dp %in% support) / length(selected_dp)
  power.dp <- sum(selected_dp %in% support) / length(support)
  list(fdr = fdr.dp, power = power.dp)
}

