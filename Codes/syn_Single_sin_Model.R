### Fitting METHODOLOGY

weighted_median <- function(x, w) {
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  
  cum_w <- cumsum(w) / sum(w)
  return(x[which(cum_w >= 0.5)[1]])
}

lad_sin_cos_fit <- function(t, y, theta_init, max_iter = 50, tol = 1e-4) {
  
  theta <- theta_init
  A <- 0
  B <- 0
  
  n <- length(y)
  
  for (k in 1:max_iter) {
    
    # --- Update A ---
    r_A <- y - B * cos(theta * t)
    x_A <- sin(theta * t)
    
    idx <- abs(x_A) > 1e-8
    A_new <- weighted_median(r_A[idx] / x_A[idx], abs(x_A[idx]))
    
    # --- Update B ---
    r_B <- y - A_new * sin(theta * t)
    x_B <- cos(theta * t)
    
    idx <- abs(x_B) > 1e-8
    B_new <- weighted_median(r_B[idx] / x_B[idx], abs(x_B[idx]))
    
    # --- Update theta (grid search) ---
    theta_grid <- seq(0.01, pi - 0.01, length.out = 200)
    
    obj_vals <- sapply(theta_grid, function(th) {
      sum(abs(y - A_new * sin(th * t) - B_new * cos(th * t)))
    })
    
    theta_new <- theta_grid[which.min(obj_vals)]
    
    # --- Convergence check ---
    if (abs(theta_new - theta) < tol){
      if(abs(A_new - A) < tol && abs(B_new - B) < tol) {
        break
      }
    }
    
    theta <- theta_new
    A <- A_new
    B <- B_new
  }
  
  return(list(A = A, B = B, theta = theta))
}

### DATA 
set.seed(1)

n <- 100
t <- 1:n

A0 <- 5
B0 <- 1.2
theta0 <- 2 * pi / 15

y_true <- A0 * sin(theta0 * t) + B0 * cos(theta0 * t)

# Heavy-tailed noise
eps <- rt(n, df = 3)
y <- y_true + eps

plot(t, y, 
     main = "Noisy Data with Heavy-tailed Noise", 
     xlab = "t", ylab = "y")
lines(t, y_true, col = "red", lwd = 2)
legend("topright", legend = c("Noisy Data", "True Signal"))


### FITTING
fit <- lad_sin_cos_fit(t, y, theta_init = 1)

y_hat <- fit$A * sin(fit$theta * t) + fit$B * cos(fit$theta * t)

pdf("../Plots/syn_Single_Frequency_LAD_Fit.pdf", width = 7, height = 5)
plot(t, y, col = "gray", pch = 16)
lines(t, y_true, col = "blue", lwd = 2)
lines(t, y_hat, col = "red", lwd = 2)

legend("bottomright",
       legend = c("Noisy Data", "True Signal", "Fitted Signal"),
       col = c("gray", "blue", "red"),
       lty = 1)
dev.off()

mean(abs(y - y_hat))   # MAE