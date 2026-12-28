# Utilities
# Rolling diagnostics, periodogram and standardization helpers.
# Source functions are preserved from the supplied implementation.

rolling_volatility <- function(x, h = 20) {
  n <- length(x)
  volatility <- rep(NA_real_, n)
  
  for (i in seq_len(n)) {
    if (i - h >= 1 && i + h <= n) {
      volatility[i] <- sd(x[(i - h):(i + h)], na.rm = TRUE)
    }
  }
  
  return(volatility)
}
rolling_correlation <- function(X, h = 20) {
  
  n <- nrow(X)
  correlation <- rep(NA_real_, n)
  
  for (i in seq_len(n)) {
    if (i - h >= 1 && i + h <= n) {
      correlation[i] <- cor(X[(i - h):(i + h), 1],
                            X[(i - h):(i + h), 2],
                            use = "complete.obs")
    }
  }
  
  return(correlation)
}
periodogram <- function(y) {
  
  y <- y - mean(y)
  t <- length(y)
  w <- numeric(floor(t/2))
  k <- c(0:(length(w)))
  alpha <- 2*pi*k/t
  
  I <- numeric(length(alpha))
  
  v <- c(0:(t-1)) 
  for (j in 1:length(alpha)) {
    X <- sum(y * exp(-1i * alpha[j] * v))
    I[j] <- (1/t) * Mod(X)^2
  }
  
  return(list(alpha = alpha, freq = k / t, I = I))
}
zscore <- function(X) {
  
  means <- numeric(ncol(X))
  vars <- numeric(ncol(X))
  X_scored <- X
  for (i in 1:ncol(X)) {
    
    means[i] <- mean(X[, i])
    vars[i] <- max(1e-12, var(X[, i]))
    X_scored[, i] <- (X[, i] - means[i]) / sqrt(vars[i])
  }
  
  return(X_scored)
}
