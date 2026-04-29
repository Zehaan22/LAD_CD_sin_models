#####################################################################  
### Fitting the model on the Mauna Lao data
### Injecting outliers into the data to gauge model capacity
##################################################################### 

## Loading the data
dat <- read.csv("../Data/CO2_Levels_Mauana_loa.csv")

## Visualizing the data
plot(dat$t, dat$y, type = "l", 
     main = "CO2 Levels at Mauna Loa", 
     xlab = "Year", ylab = "CO2 (ppm)")

## detrending the data
detrend <- function(t, y) {
  fit <- lm(y ~ t)
  resid(fit)
}
y <- detrend(dat$t, dat$y)

plot(dat$t, y, type = "l", 
     main = "Detrended CO2 Levels at Mauna Loa", 
     xlab = "Year", ylab = "Detrended CO2 (ppm)")

t <- dat$t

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

#################### Fitting the model
fit_5 <- lad_multi_sin_cos_fit(t, y, p = 5)
fit_10 <- lad_multi_sin_cos_fit(t, y, p = 10)
fit_20 <- lad_multi_sin_cos_fit(t, y, p = 20)
fit_50 <- lad_multi_sin_cos_fit(t, y, p = 50)

pdf("../Plots/Mauana_Loa_fit.pdf", width = 8, height = 6)
# Base plot (lighter actual data)
plot(dat$t, y, type = "l",
     col = "gray50", lwd = 1,
     xlab = "Year", ylab = "Detrended CO2 (ppm)")

# Colors (ordered)
cols <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")

# Add fits with increasing emphasis
lines(dat$t, fit_5$fitted,  col = cols[1], lwd = 2,   lty = 1)
lines(dat$t, fit_10$fitted, col = cols[2], lwd = 2.5, lty = 2)
lines(dat$t, fit_20$fitted, col = cols[3], lwd = 3,   lty = 3)
lines(dat$t, fit_50$fitted, col = cols[4], lwd = 3.5, lty = 1)

# Legend (cleaner)
legend("bottomright",
       legend = c("Actual", "p = 5", "p = 10", "p = 20", "p = 50"),
       col = c("gray50", cols),
       lwd = c(1, 2, 2.5, 3, 3.5),
       lty = c(1, 1, 2, 3, 1),
       bty = "n")
dev.off()

#################### Smart initialization 
p <- 5
theta_init <- seq(0.05, pi - 0.05, length.out = p)
# Smart A/B init
B_init <- rep(0,p) 
fit_5_smart <- lad_multi_sin_cos_fit(t, y, p,
                                     start_theta = theta_init,
                                     start_B = B_init)
p <- 10
theta_init <- seq(0.05, pi - 0.05, length.out = p)
# Smart A/B init
B_init <- rep(0,p)
fit_10_smart <- lad_multi_sin_cos_fit(t, y, p,
                                      start_theta = theta_init,
                                      start_B = B_init)
p <- 20
theta_init <- seq(0.05, pi - 0.05, length.out = p)
# Smart A/B init
B_init <- rep(0,p)
fit_20_smart <- lad_multi_sin_cos_fit(t, y, p,
                                      start_theta = theta_init,
                                      start_B = B_init)

p <- 50
theta_init <- seq(0.05, pi - 0.05, length.out = p)
# Smart A/B init
B_init <- rep(0,p)
fit_50_smart <- lad_multi_sin_cos_fit(t, y, p,
                                      start_theta = theta_init,
                                      start_B = B_init)

# Base plot (lighter actual data)
pdf("../Plots/Mauana_Loa_fit_smart.pdf", width = 8, height = 6)
plot(dat$t, y, type = "l",
     col = "gray50", lwd = 1,
     xlab = "Year", ylab = "Detrended CO2 (ppm)")

# Colors (ordered)
cols <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")

# Add fits with increasing emphasis
lines(dat$t, fit_5_smart$fitted,  col = cols[1], lwd = 2,   lty = 1)
lines(dat$t, fit_10_smart$fitted, col = cols[2], lwd = 2.5, lty = 2)
lines(dat$t, fit_20_smart$fitted, col = cols[3], lwd = 3,   lty = 3)
lines(dat$t, fit_50_smart$fitted, col = cols[4], lwd = 3.5, lty = 1)

# Legend (cleaner)
legend("bottomright",
       legend = c("Actual", "p = 5", "p = 10", "p = 20", "p = 50"),
       col = c("gray50", cols),
       lwd = c(1, 2, 2.5, 3, 3.5),
       lty = c(1, 1, 2, 3, 1),
       bty = "n")
dev.off()

#################### Just sin fit

LAD_only_sin_Model <- function(
    t, y,
    p,
    theta_init = runif(p, 0, pi),
    a_init = rep(1, p),
    max_iter = 30,
    tol = 1e-6,
    grid_size = 150,
    refine_steps = 2,
    trim_q = 0.2,
    store_history = TRUE
) {
  
  n <- length(t)
  
  theta <- theta_init
  a <- a_init
  
  loss_hist <- numeric(max_iter)
  beta_hist <- if (store_history)
    array(NA, dim = c(max_iter, p, 2)) else NULL
  
  ## ----- helpers -----
  signal_hat <- function(theta, a) {
    rowSums(sapply(1:p, function(j) a[j] * sin(theta[j] * t)))
  }
  
  LAD_loss <- function(theta, a) {
    mean(abs(y - signal_hat(theta, a)))
  }
  
  curr_loss <- LAD_loss(theta, a)
  
  for (iter in 1:max_iter) {
    
    ## ===============================
    ## Step 1: update amplitudes A_j
    ## ===============================
    for (j in 1:p) {
      
      r_j <- y - signal_hat(theta, a) + 
        a[j] * sin(theta[j] * t)
      
      s <- sin(theta[j] * t)
      s_abs <- abs(s)
      
      tau <- quantile(s_abs, trim_q)
      idx <- s_abs >= tau
      
      if (sum(idx) < 10)
        stop("Too few points after trimming — reduce trim_q")
      
      z <- r_j[idx] / s[idx]
      w <- s_abs[idx]
      
      a[j] <- weightedMedian(z, w)
    }
    
    ## ===============================
    ## Step 2: update frequencies θ_j
    ## ===============================
    for (j in 1:p) {
      
      r_j <- y - signal_hat(theta, a) + 
        a[j] * sin(theta[j] * t)
      
      theta_grid <- seq(0, pi, length.out = grid_size)
      theta_curr <- theta[j]
      loss_best <- curr_loss
      
      for (ref in 1:refine_steps) {
        
        losses <- sapply(theta_grid, function(th) {
          mean(abs(r_j - a[j] * sin(th * t)))
        })
        
        k <- which.min(losses)
        theta_candidate <- theta_grid[k]
        loss_candidate <- losses[k]
        
        if (loss_candidate < loss_best - tol) {
          theta_curr <- theta_candidate
          loss_best <- loss_candidate
        }
        
        grid_width <- diff(theta_grid)[1]
        theta_grid <- seq(
          max(0, theta_curr - 2 * grid_width),
          min(pi, theta_curr + 2 * grid_width),
          length.out = grid_size
        )
      }
      
      theta[j] <- theta_curr
      curr_loss <- loss_best
    }
    
    ## ===============================
    ## Convergence check
    ## ===============================
    loss_hist[iter] <- curr_loss
    if (store_history)
      beta_hist[iter, , ] <- cbind(theta, a)
    
    if (iter > 1 && abs(loss_hist[iter - 1] - curr_loss) < tol) {
      loss_hist <- loss_hist[1:iter]
      if (store_history)
        beta_hist <- beta_hist[1:iter, , ]
      break
    }
  }
  
  list(
    theta = theta,
    a = a,
    loss = curr_loss,
    loss_history = loss_hist,
    beta_history = beta_hist,
    fitted = signal_hat(theta, a),
    residuals = y - signal_hat(theta, a)
  )
}

## Fitting the model with smarter pre-values
p <- 10
theta_init <- seq(0.1, 2 * pi, length.out = p)
fit_10_only_sin <- LAD_only_sin_Model(t, y, p, theta_init = theta_init)
fitted_signal_10_smart <- rowSums(
  sapply(1:p, 
         function(j) fit_10_only_sin$a[j] * sin(fit_10_only_sin$theta[j] * t))
)

# Base plot (lighter actual data)
pdf("../Plots/Mauana_Loa_fit_only_sin.pdf", width = 8, height = 6)
plot(dat$t, y, type = "l",
     col = "gray50", lwd = 1,
     xlab = "Year", ylab = "Detrended CO2 (ppm)")

# Colors (ordered)
cols <- c("#ff7f0e")

# Add fits with increasing emphasis
lines(dat$t, fitted_signal_10_smart, col = cols[1], lwd = 2.5, lty = 1)

# Legend (cleaner)
legend("bottomright",
       legend = c("Actual", "p = 10"),
       col = c("gray50", cols),
       lwd = c(1, 2.5),
       lty = c(1, 1),
       bty = "n")
dev.off()


#################### Outlier analysis

## 5% added outliers

out_size <- floor(length(y) * 0.05)
y_samp <- sample(1:length(y), size = out_size, replace = FALSE)
y_05 <- y
y_05[y_samp] <- y_05[y_samp] + rt(out_size, df = 3) * 3  # Adding large outliers

p <- 10
theta_init <- seq(0.1, 2 * pi, length.out = p)
fit_out_05<- LAD_only_sin_Model(t, y_05, p, theta_init = theta_init)
fitted_signal_out_05 <- rowSums(
  sapply(1:p, 
         function(j) fit_out_05$a[j] * sin(fit_out_05$theta[j] * t))
)



## 10% added outliers
out_size <- floor(length(y) * 0.10)
y_samp <- sample(1:length(y), size = out_size, replace = FALSE)
y_10 <- y
y_10[y_samp] <- y_10[y_samp] + rt(out_size, df = 3) * 3  # Adding large outliers

p <- 10
theta_init <- seq(0.1, 2 * pi, length.out = p)
fit_out_10<- LAD_only_sin_Model(t, y_10, p, theta_init = theta_init)
fitted_signal_out_10 <- rowSums(
  sapply(1:p, 
         function(j) fit_out_10$a[j] * sin(fit_out_10$theta[j] * t))
)

## 20% added outliers
out_size <- floor(length(y) * 0.20)
y_samp <- sample(1:length(y), size = out_size, replace = FALSE)
y_20 <- y
y_20[y_samp] <- y_20[y_samp] + rt(out_size, df = 3) * 3  # Adding large outliers

p <- 10
theta_init <- seq(0.1, 2 * pi, length.out = p)
fit_out_20<- LAD_only_sin_Model(t, y_20, p, theta_init = theta_init)
fitted_signal_out_20 <- rowSums(
  sapply(1:p, 
         function(j) fit_out_20$a[j] * sin(fit_out_20$theta[j] * t))
)

## 30% added outliers
out_size <- floor(length(y) * 0.30)
y_samp <- sample(1:length(y), size = out_size, replace = FALSE)
y_30 <- y
y_30[y_samp] <- y_30[y_samp] + rt(out_size, df = 3) * 3  # Adding large outliers

p <- 10
theta_init <- seq(0.1, 2 * pi, length.out = p)
fit_out_30<- LAD_only_sin_Model(t, y_30, p, theta_init = theta_init)
fitted_signal_out_30 <- rowSums(
  sapply(1:p, 
         function(j) fit_out_30$a[j] * sin(fit_out_30$theta[j] * t))
)

## Sample plot
# Colors (ordered)
cols <- c("#ff7f0e")

pdf("../Plots/Mauana_Loa_fit_outliers.pdf", width = 10, height = 8)
par(mfrow = c(2, 2))

# 5%
plot(dat$t, y_05, type = "l", main = "5% Added Outliers",
     col = "gray50", lwd = 1,
     xlab = "Year", ylab = "Detrended CO2 (ppm)",
     ylim = c(-20, 20))
lines(dat$t, fitted_signal_out_05, col = cols[1], lwd = 2.5, lty = 1)

# 10%
plot(dat$t, y_10, type = "l", main = "10% Added Outliers",
     col = "gray50", lwd = 1,
     xlab = "Year", ylab = "Detrended CO2 (ppm)",
     ylim = c(-20, 20))
lines(dat$t, fitted_signal_out_10, col = cols[1], lwd = 2.5, lty = 1)

# 20%
plot(dat$t, y_20, type = "l", main = "20% Added Outliers",
     col = "gray50", lwd = 1,
     xlab = "Year", ylab = "Detrended CO2 (ppm)",
     ylim = c(-20, 20))
lines(dat$t, fitted_signal_out_20, col = cols[1], lwd = 2.5, lty = 1)

# 30%
plot(dat$t, y_30, type = "l", main = "30% Added Outliers",
     col = "gray50", lwd = 1,
     xlab = "Year", ylab = "Detrended CO2 (ppm)",
     ylim = c(-20, 20))
lines(dat$t, fitted_signal_out_30, col = cols[1], lwd = 2.5, lty = 1)
dev.off()

### comparable MAE metric
loss_05 <- mean(abs(y - fitted_signal_out_05))
loss_10 <- mean(abs(y - fitted_signal_out_10))
loss_20 <- mean(abs(y - fitted_signal_out_20))
loss_30 <- mean(abs(y - fitted_signal_out_30))
loss_main <- mean(abs(y - fitted_signal_10_smart))

### parameter recovery
base_params_thetas <- fit_10_only_sin$theta
base_params_a <- fit_10_only_sin$a

theta_recovery_05 <- mean(abs(fit_out_05$theta - base_params_thetas))
a_recovery_05 <- mean(abs(fit_out_05$a - base_params_a))

theta_recovery_10 <- mean(abs(fit_out_10$theta - base_params_thetas))
a_recovery_10 <- mean(abs(fit_out_10$a - base_params_a))

theta_recovery_20 <- mean(abs(fit_out_20$theta - base_params_thetas))
a_recovery_20 <- mean(abs(fit_out_20$a - base_params_a))

theta_recovery_30 <- mean(abs(fit_out_30$theta - base_params_thetas))
a_recovery_30 <- mean(abs(fit_out_30$a - base_params_a))

### reporting all results in a table
results <- data.frame(
  Outlier_Percentage = c(0, 5, 10, 20, 30),
  MAE_on_data = c(loss_main, loss_05, loss_10, loss_20, loss_30),
  MAE_on_theta = c(0, theta_recovery_05, theta_recovery_10, theta_recovery_20, theta_recovery_30),
  MAE_on_A = c(0, a_recovery_05, a_recovery_10, a_recovery_20, a_recovery_30)
)

results
write.csv(results, "../Results/Mauana_Loa_fit_outlier_analysis.csv", row.names = FALSE)
