# Inverse parameter transformation
# Maps interpretable starting values into the optimizer parameterization.
# Source functions are preserved from the supplied implementation.

inverse_reparametrization <- function(specs, model = c("GARCH", "DCC")) { 
  
  model <- match.arg(model)
  
  out <- specs
  
  
  inv_tanh <- function(x) {
    if (any(!is.finite(x)) || any(abs(x) >= 1)) {
      stop("AR, MA and skew parameters must lie strictly inside (-1, 1).")
    }
    atanh(x)
  }
  
  
  inv_exp <- function(x, name = "parameter") {
    if (any(!is.finite(x)) || any(x <= 0)) {
      stop(name, " must be strictly positive.")
    }
    log(x)
  }
  
  
  inv_df <- function(x) {
    if (any(!is.finite(x)) || any(x <= 2)) {
      stop("Degrees of freedom must be greater than 2.")
    }
    log(x - 2)
  }
  
  
  inv_softmax <- function(masses) {
    
    if (length(masses) == 0) {
      return(numeric(0))
    }
    
    if (any(!is.finite(masses)) || any(masses <= 0)) {
      stop("All transformed persistence components must be positive.")
    }
    
    slack <- 1 - sum(masses)
    
    if (!is.finite(slack) || slack <= 0) {
      stop("Persistence constraint violated: remaining mass must be positive.")
    }
    
    log(masses / slack)
  }
  
  
  hansen_kappa <- function(df, skew) {
    
    s_minus <- 1 - skew
    s_plus <- 1 + skew
    
    K <- (df - 2) / (df - 1)
    
    c_ <- gamma((df + 1) / 2) /
      (sqrt(pi * (df - 2)) * gamma(df / 2))
    
    a <- 4 * skew * c_ * K
    b <- sqrt(1 + 3 * skew^2 - a^2)
    
    moment_0 <- function(x) {
      pt(x * sqrt(df / (df - 2)), df) / c_
    }
    
    moment_1 <- function(x) {
      -K * (1 + x^2 / (df - 2))^(-(df - 1) / 2)
    }
    
    moment_2 <- function(x) {
      (df - 2) * (
        pt(x, df - 2) /
          (gamma((df - 1) / 2) /
             (sqrt(pi * (df - 2)) * gamma((df - 2) / 2))) -
          moment_0(x)
      )
    }
    
    L <- c_ * s_minus / b^2 * (
      s_minus^2 / (2 * c_) +
        2 * a * s_minus * K +
        a^2 / (2 * c_)
    )
    
    R <- c_ * s_plus / b^2 * (
      s_plus^2 * (
        moment_2(a / (1 + skew)) - moment_2(0)
      ) -
        2 * a * s_plus * (
          moment_1(a / (1 + skew)) - moment_1(0)
        ) +
        a^2 * (
          moment_0(a / (1 + skew)) - moment_0(0)
        )
    )
    
    L + R
  }
  
  
  if (model == "GARCH") {
    
    if (!specs$density %in% c("norm", "t", "skewed-t")) {
      stop("Unsupported GARCH density.")
    }
    
    # Mean equation
    out$start_ar <- inv_tanh(specs$start_ar)
    out$start_ma <- inv_tanh(specs$start_ma)
    
    # Variance intercept
    out$omega <- inv_exp(specs$omega, "omega")
    
    # Distribution parameters
    if (specs$density %in% c("t", "skewed-t")) {
      
      out$start_df <- inv_df(specs$start_df)
    }
    
    if (specs$density == "skewed-t") {
      
      out$start_skew <- inv_tanh(specs$start_skew)
      
      c_ <- hansen_kappa(
        df = specs$start_df,
        skew = specs$start_skew
      )
      
      if (!is.finite(c_) || c_ <= 0) {
        stop("Invalid Hansen kappa.")
      }
      
    } else {
      
      c_ <- 0.5
    }
    
    # Persistence parameters
    alpha <- specs$start_alpha
    beta  <- specs$start_beta
    GJR   <- specs$start_GJR
    
    if (length(c(alpha, beta, GJR)) > 0) {
      
      # The actual simplex masses are:
      # alpha, beta, c_ * GJR
      
      masses <- c(
        alpha,
        beta,
        c_ * GJR
      )
      
      raw <- inv_softmax(masses)
      
      k <- length(alpha)
      m <- length(beta)
      
      out$start_alpha <- if (k > 0) {
        raw[seq_len(k)]
      } else {
        numeric(0)
      }
      
      out$start_beta <- if (m > 0) {
        raw[k + seq_len(m)]
      } else {
        numeric(0)
      }
      
      out$start_GJR <- if (length(GJR) > 0) {
        raw[k + m + seq_along(GJR)]
      } else {
        numeric(0)
      }
    }
  }
  
  
  if (model == "DCC") {
    
    if (!specs$density %in% c("norm", "t")) {
      stop("Unsupported DCC density.")
    }
    
    alpha <- specs$start_alpha
    beta  <- specs$start_beta
    gamma <- specs$start_gamma
    
    k <- length(alpha)
    m <- length(beta)
    r <- length(gamma)
    
    asymmetric <- r > 0
    
    # Calculate delta using the same moments
    # as in DCC_estimator()
    
    if (asymmetric) {
      
      data <- as.matrix(specs$data)
      volatility <- as.matrix(specs$volatility)
      
      if (!identical(dim(data), dim(volatility))) {
        stop("Data and volatility must have identical dimensions.")
      }
      
      if (any(!is.finite(volatility)) || any(volatility <= 0)) {
        stop("Volatility must contain finite positive values.")
      }
      
      z <- data / volatility
      
      if (any(!is.finite(z))) {
        stop("Standardized residuals contain non-finite values.")
      }
      
      T <- nrow(z)
      N <- ncol(z)
      
      if (T <= 1) {
        stop("At least two observations are required.")
      }
      
      n_asym <- z
      n_asym[z >= 0] <- 0
      
      Nbar <- crossprod(n_asym) / T
      
      ridge <- if (is.null(specs$ridge)) {
        1e-8
      } else {
        specs$ridge
      }
      
      if (length(ridge) != 1 ||
          !is.finite(ridge) ||
          ridge < 0) {
        stop("Ridge must be a finite non-negative scalar.")
      }
      
      Qbar <- cov(z)
      Qbar <- (Qbar + t(Qbar)) / 2
      diag(Qbar) <- diag(Qbar) + ridge
      
      Q_eigen <- eigen(Qbar, symmetric = TRUE)
      
      if (any(!is.finite(Q_eigen$values)) ||
          any(Q_eigen$values <= 0)) {
        stop("Qbar must be positive definite.")
      }
      
      Q_inv_sqrt <- Q_eigen$vectors %*%
        diag(
          1 / sqrt(Q_eigen$values),
          nrow = N
        ) %*%
        t(Q_eigen$vectors)
      
      delta_matrix <- Q_inv_sqrt %*%
        Nbar %*%
        Q_inv_sqrt
      
      delta_matrix <- (delta_matrix + t(delta_matrix)) / 2
      
      delta <- max(
        eigen(
          delta_matrix,
          symmetric = TRUE,
          only.values = TRUE
        )$values
      )
      
      if (!is.finite(delta) || delta <= 0) {
        stop("The asymmetric component is not identified: delta must be positive.")
      }
      
    } else {
      
      delta <- NA_real_
    }
    
    
    # The actual simplex masses are:
    # alpha, beta, delta * gamma
    
    masses <- c(
      alpha,
      beta,
      if (asymmetric) delta * gamma
    )
    
    if (length(masses) > 0) {
      
      raw <- inv_softmax(masses)
      
      out$start_alpha <- if (k > 0) {
        raw[seq_len(k)]
      } else {
        numeric(0)
      }
      
      out$start_beta <- if (m > 0) {
        raw[k + seq_len(m)]
      } else {
        numeric(0)
      }
      
      out$start_gamma <- if (r > 0) {
        raw[k + m + seq_len(r)]
      } else {
        numeric(0)
      }
      
    } else {
      
      out$start_alpha <- numeric(0)
      out$start_beta <- numeric(0)
      out$start_gamma <- numeric(0)
    }
    
    
    if (specs$density == "t") {
      
      out$start_df <- inv_df(specs$start_df)
    }
  }
  
  
  return(out)
}
