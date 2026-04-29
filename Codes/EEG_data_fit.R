### Loading the data
dat <- read.csv("../Data/MIT_usable_100_ekg.csv")

subset_cols <- c("X", "MLII")
dat <- dat[, subset_cols]
subset_rows <- 1:4000
dat <- dat[subset_rows, ]

## Converting to time in seconds
dat$X <- (dat$X - 1) 

t <- dat$X
y <- 10 * dat$MLII # Scaling up the signal to make it more visible
y <- y - mean(y)

plot(t, y, type = "l", 
     main = "ECG Signal from MIT-BIH Arrhythmia Database", 
     xlab = "Time (s)", ylab = "Amplitude")


############ Fitting METHODOLOGY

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
                                  grid_size = 400,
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

#################### Fitting the model
p <- 5
fit_result_5 <- lad_multi_sin_cos_fit(t, y, p)

p <- 10
fit_result_10 <- lad_multi_sin_cos_fit(t, y, p)

p <- 20
fit_result_20 <- lad_multi_sin_cos_fit(t, y, p)

p <- 50
fit_result_50 <- lad_multi_sin_cos_fit(t, y, p)

p <- 100
fit_result_100 <- lad_multi_sin_cos_fit(t, y, p)

p <- 200
fit_result_200 <- lad_multi_sin_cos_fit(t, y, p)

p <- 300
fit_result_300 <- lad_multi_sin_cos_fit(t, y, p)

p <- 400
fit_result_400 <- lad_multi_sin_cos_fit(t, y, p)

plot(t, y, type = "l", xlab = "Time (s)", ylab = "Amplitude")
lines(t, fit_result_5$fitted, col = "red", lwd = 2)
lines(t, fit_result_10$fitted, col = "blue", lwd = 2)
lines(t, fit_result_20$fitted, col = "green", lwd = 2)
lines(t, fit_result_50$fitted, col = "purple", lwd =2)
lines(t, fit_result_100$fitted, col = "orange", lwd = 2)
lines(t, fit_result_200$fitted, col = "cyan", lwd = 2)
lines(t, fit_result_300$fitted, col = "magenta", lwd = 2)
lines(t, fit_result_400$fitted, col = "brown", lwd = 2)

