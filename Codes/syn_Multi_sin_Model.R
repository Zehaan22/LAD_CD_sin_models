### Fitting METHODOLOGY

weighted_median <- function(x, w) {
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  
  cum_w <- cumsum(w) / sum(w)
  return(x[which(cum_w >= 0.5)[1]])
}

lad_multi_sin_cos_fit <- function(t, y, p,
                                  max_iter = 50,
                                  tol = 1e-4,
                                  grid_size = 200,
                                  start_A = NaN, 
                                  start_B = NaN,
                                  start_theta = NaN) {
  
  n <- length(y)
  
  # --- Initialization ---
  theta <- seq(pi/(p+1), p*pi/(p+1), length.out = p)  # uniform spacing
  A <- runif(p, min(y), max(y))
  B <- runif(p, min(y), max(y))
  
  if (!is.na(start_theta[1])) {
    theta <- start_theta
  }
  if (!is.na(start_A[1])) {
    A <- start_A
  }
  if (!is.na(start_B[1])) {
    B <- start_B
  }
  
  # --- Precompute ---
  sin_mat <- function(theta_vec) {
    sapply(theta_vec, function(th) sin(th * t))
  }
  
  cos_mat <- function(theta_vec) {
    sapply(theta_vec, function(th) cos(th * t))
  }
  
  # Initial fitted values
  S <- sin_mat(theta)
  C <- cos_mat(theta)
  y_hat <- rowSums(S * matrix(A, n, p, byrow = TRUE) +
                     C * matrix(B, n, p, byrow = TRUE))
  
  for (k in 1:max_iter) {
    
    A_old <- A
    B_old <- B
    theta_old <- theta
    
    for (j in 1:p) {
      
      # --- Remove current component ---
      y_hat <- y_hat - (A[j] * sin(theta[j] * t) +
                          B[j] * cos(theta[j] * t))
      
      r <- y - y_hat   # partial residual
      
      # --- Update A_j ---
      x_A <- sin(theta[j] * t)
      idx <- abs(x_A) > 1e-8
      
      A[j] <- weighted_median(r[idx] / x_A[idx], abs(x_A[idx]))
      
      # --- Update B_j ---
      x_B <- cos(theta[j] * t)
      idx <- abs(x_B) > 1e-8
      
      B[j] <- weighted_median(r[idx] / x_B[idx], abs(x_B[idx]))
      
      # --- Update theta_j ---
      theta_grid <- seq(0.01, pi - 0.01, length.out = grid_size)
      
      obj_vals <- sapply(theta_grid, function(th) {
        sum(abs(r - A[j] * sin(th * t) - B[j] * cos(th * t)))
      })
      
      theta[j] <- theta_grid[which.min(obj_vals)]
      
      # --- Add updated component back ---
      y_hat <- y_hat + (A[j] * sin(theta[j] * t) +
                          B[j] * cos(theta[j] * t))
    }
    
    # --- Convergence check (ALL parameters) ---
    if (max(abs(theta - theta_old)) < tol &&
        max(abs(A - A_old)) < tol &&
        max(abs(B - B_old)) < tol) {
      break
    }
  }
  
  return(list(A = A, B = B, theta = theta, fitted = y_hat))
}

### DATA
set.seed(1)

n <- 100
t <- 1:n

p <- 3

A_true <- c(3, 2, 1.5)
B_true <- c(1, -2, 0.5)
theta_true <- c(0.4, 0.9, 1.5)

y_true <- rep(0, n)

for (j in 1:p) {
  y_true <- y_true +
    A_true[j] * sin(theta_true[j] * t) +
    B_true[j] * cos(theta_true[j] * t)
}

y <- y_true + rt(n, df = 3)

fit <- lad_multi_sin_cos_fit(t, y, p = 3)

pdf("../Plots/syn_Multi_sin_cos_fit.pdf", width = 8, height = 5)
plot(t, y, col = "gray", pch = 16)
lines(t, y_true, col = "blue", lwd = 2)
lines(t, fit$fitted, col = "red", lwd = 2)
legend("bottom", legend = c("Noisy Data", "True Signal", "Fitted Signal"),
       col = c("gray", "blue", "red"), lwd = c(NA, 2, 2), pch = c(16, NA, NA))
dev.off()


############# Trying to break the algorithm over P ###################

set.seed(42)

n <- 500
t <- 1:n

p_values <- c(1, 5, 10, 20, 50, 100, 200, 500, 1000)

results <- data.frame(
  p = integer(),
  MAD_true = numeric(),
  MAD_fit = numeric(),
  MAD_fit_01 = numeric(),
  MAD_fit_1 = numeric(),
  MAD_fit_2 = numeric(),
  MAD_fit_10 = numeric()
)

## To ensure bounds on theta
clip_theta <- function(theta) {
  pmin(pmax(theta, 0.01), pi - 0.01)
}

for (p in p_values) {
  
  cat("Running for p =", p, "\n")
  
  # --- Generate parameters ---
  theta_true <- runif(p, 0.05, pi - 0.05)
  A_true <- runif(p, -3, 3)
  B_true <- runif(p, -3, 3)
  
  # --- Generate true signal ---
  y_true <- rep(0, n)
  for (j in 1:p) {
    y_true <- y_true +
      A_true[j] * sin(theta_true[j] * t) +
      B_true[j] * cos(theta_true[j] * t)
  }
  
  # --- Noise ---
  eps <- rt(n, df = 3)
  y <- y_true + eps
  
  # --- Baseline fit ---
  fit <- lad_multi_sin_cos_fit(t, y, p = p, max_iter = 30)
  y_hat <- fit$fitted
  
  # --- Warm start SD = 0.1 ---
  start_theta <- clip_theta(theta_true + rnorm(p, sd = 0.1))
  start_A <- A_true + rnorm(p, sd = 0.1)
  start_B <- B_true + rnorm(p, sd = 0.1)
  
  fit_01 <- lad_multi_sin_cos_fit(t, y, p = p,
                                  start_theta = start_theta,
                                  start_A = start_A,
                                  start_B = start_B)
  
  y_hat_01 <- fit_01$fitted
  
  # --- SD = 1 ---
  start_theta <- clip_theta(theta_true + rnorm(p, sd = 1))
  start_A <- A_true + rnorm(p, sd = 1)
  start_B <- B_true + rnorm(p, sd = 1)
  
  fit_1 <- lad_multi_sin_cos_fit(t, y, p = p,
                                 start_theta = start_theta,
                                 start_A = start_A,
                                 start_B = start_B)
  
  y_hat_1 <- fit_1$fitted
  
  # --- SD = 2 ---
  start_theta <- clip_theta(theta_true + rnorm(p, sd = 2))
  start_A <- A_true + rnorm(p, sd = 2)
  start_B <- B_true + rnorm(p, sd = 2)
  
  fit_2 <- lad_multi_sin_cos_fit(t, y, p = p,
                                 start_theta = start_theta,
                                 start_A = start_A,
                                 start_B = start_B)
  
  y_hat_2 <- fit_2$fitted
  
  # --- SD = sqrt(10) ---
  start_theta <- clip_theta(theta_true + rnorm(p, sd = sqrt(10)))
  start_A <- A_true + rnorm(p, sd = sqrt(10))
  start_B <- B_true + rnorm(p, sd = sqrt(10))
  
  fit_10 <- lad_multi_sin_cos_fit(t, y, p = p,
                                  start_theta = start_theta,
                                  start_A = start_A,
                                  start_B = start_B)
  
  y_hat_10 <- fit_10$fitted
  
  # --- Metrics ---
  MAD_true <- mean(abs(y - y_true))
  MAD_fit  <- mean(abs(y - y_hat))
  MAD_fit_01 <- mean(abs(y - y_hat_01))
  MAD_fit_1  <- mean(abs(y - y_hat_1))
  MAD_fit_2  <- mean(abs(y - y_hat_2))
  MAD_fit_10 <- mean(abs(y - y_hat_10))
  
  # --- Store ---
  results <- rbind(results, data.frame(
    p = p,
    MAD_true = MAD_true,
    MAD_fit = MAD_fit,
    MAD_fit_01 = MAD_fit_01,
    MAD_fit_1 = MAD_fit_1,
    MAD_fit_2 = MAD_fit_2,
    MAD_fit_10 = MAD_fit_10
  ))
}

### Final results 
print(results)
write.csv(results, "../Results/syn_Multi_sin_cos_fit_results.csv", row.names = FALSE)
