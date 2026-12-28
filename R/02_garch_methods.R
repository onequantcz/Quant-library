# Univariate GARCH methods
# Multistart estimation, filtering, Monte Carlo forecasting, IRFs, tests and summaries.
# Source functions are preserved from the supplied implementation.

multistart <- function(specs_list, k = 5) {
  
  results <- vector("list", length(specs_list))
  
  for (i in seq_along(specs_list)) {
    
    cat("Estimating specification:", i, "/", length(specs_list), "\n")
    
    fit <- tryCatch(
      GARCH_estimator(specs_list[[i]]),
      error = function(e) {
        cat("Error in specification", i, ":", conditionMessage(e), "\n")
        NULL
      }
    )
    
    if (is.null(fit)) next
    
    if (length(fit$log_likelihood) != 1 ||
        !is.finite(fit$log_likelihood)) next
    
    results[[i]] <- list(
      model = fit,
      specs = specs_list[[i]],
      log_likelihood = fit$log_likelihood
    )
  }
  
  # Remove unsuccessful estimations
  results <- Filter(Negate(is.null), results)
  
  if (length(results) == 0) {
    stop("No successful model estimations.")
  }
  
  # Sort by log-likelihood
  ord <- order(
    vapply(results, function(x) x$log_likelihood, numeric(1)),
    decreasing = TRUE
  )
  
  results <- results[ord]
  
  # Keep the best k models
  results <- head(results, k)
  
  names(results) <- paste0("Model_", seq_along(results))
  
  return(results)
}
fit <- function(model) {
  
  data <- model$specs$data
  X_level <- model$specs$level_exog
  X_var <- model$specs$var_exog
  warmup <- max(length(model$specs$start_ar), length(model$specs$start_ma), length(model$specs$start_alpha), length(model$specs$start_GJR), length(model$specs$start_beta), 2)
  
  if (model$specs$fracdiff == TRUE) {
    d <- model$specs$d
    weights <- numeric(length(data))
    weights[1] <- 1
    for (i in 2:length(weights)) {
      weights[i] <- weights[i-1] * (i - 1 - d) / i
    }
    for (i in seq_along(model$specs$data)) {
      s <- numeric(i)
      for(j in 1:i) {
        s[j] <- model$specs$data[i - j + 1] * weights[j]
      }
      data[i] <- sum(s)
    }
  }
  
  if (model$specs$density == "norm") {
    
    params <- list(drift = model$estimated_params$drift, ar = model$estimated_params$ar,  
                   ma = model$estimated_params$ma, level_exog = model$estimated_params$level_exog, 
                   omega = model$estimated_params$omega, alpha = model$estimated_params$alpha, 
                   beta = model$estimated_params$beta, 
                   var_exog = model$estimated_params$var_exog, GJR = model$estimated_params$GJR)
    
    estimate <- function(params) {
      
      errors <- numeric(length(data))
      vars <- numeric(length(data))
      if (sum(params$alpha) + sum(params$beta) + 0.5 * sum(params$GJR) >= 1) {
        vars[1:warmup] <- var(data)
      } else {vars[1:warmup] <- params$omega / (1 - sum(params$alpha) - sum(params$beta) - 0.5 * sum(params$GJR))}
      l <- numeric(length(data))
      level <- numeric(length(data))
      
      for (i in seq_along(data)[-(1:warmup)]) {
        
        if (is.null(params$drift)) {
          drift <- 0
        } else {
          drift <- params$drift
        }
        ar <- params$ar
        ma <- params$ma
        level_exog <- params$level_exog
        omega <- params$omega
        alpha <- params$alpha
        beta <- params$beta
        var_exog <- params$var_exog
        GJR <- params$GJR
        
        for (j in seq_along(ar)) {
          ar[j] <- ar[j] * data[i - j]
        }
        
        for (j in seq_along(ma)) {
          ma[j] <- ma[j] * errors[i - j]
        }
        
        for (j in seq_along(level_exog)) {
          level_exog[j] <- level_exog[j] * X_level[i, j]
        }

        for (j in seq_along(alpha)) {
          alpha[j] <- alpha[j] * (errors[i - j])^2
        }
        
        for (j in seq_along(GJR)) {
          if (errors[i - j] < 0) {indicator <- 1} else {indicator <- 0}
          GJR[j] <- GJR[j] * (errors[i - j])^2 * indicator
        }
        
        for (j in seq_along(beta)) {
          beta[j] <- beta[j] * vars[i - j]
        }
        
        for (j in seq_along(var_exog)) {
          var_exog[j] <- var_exog[j] * X_var[i, j]
        }

        level[i] <- sum(drift) + sum(ar) + sum(ma) + sum(level_exog)
        errors[i] <- data[i] - level[i]
        vars[i] <- omega + sum(alpha) + sum(GJR) + sum(beta) + sum(var_exog)
      }
      
      return(list(level = level, errors = errors, vars = vars))
    }
  }  
  
  if (model$specs$density == "t") {
    
    params <- list(drift = model$estimated_params$drift, ar = model$estimated_params$ar,  
                   ma = model$estimated_params$ma, level_exog = model$estimated_params$level_exog, 
                   omega = model$estimated_params$omega, alpha = model$estimated_params$alpha, 
                   beta = model$estimated_params$beta,  var_exog = model$estimated_params$var_exog, 
                   df = model$estimated_params$df, GJR = model$estimated_params$GJR)
    
    estimate <- function(params) {
      
      errors <- numeric(length(data))
      vars <- numeric(length(data))
      
      if ((sum(params$alpha) + sum(params$beta) + 0.5 * sum(params$GJR)) >= 1) {
        vars[1:warmup] <- var(data)
      } else {
        vars[1:warmup] <- params$omega / (1 - sum(params$alpha) - sum(params$beta) - 0.5 * sum(params$GJR))
      }
      
      l <- numeric(length(data))
      level <- numeric(length(data))
      
      for (i in seq_along(data)[-(1:warmup)]) {
        
        if (is.null(params$drift)) {
          drift <- 0
        } else {
          drift <- params$drift
        }
        
        ar <- params$ar
        ma <- params$ma
        level_exog <- params$level_exog
        omega <- params$omega
        alpha <- params$alpha
        beta <- params$beta
        var_exog <- params$var_exog
        df <- params$df
        GJR <- params$GJR
        
        for (j in seq_along(ar)) {
          ar[j] <- ar[j] * data[i - j]
        }
        
        for (j in seq_along(ma)) {
          ma[j] <- ma[j] * errors[i - j]
        }
        
        for (j in seq_along(level_exog)) {
          level_exog[j] <- level_exog[j] * X_level[i, j]
        }
        
        for (j in seq_along(alpha)) {
          alpha[j] <- alpha[j] * (errors[i - j])^2
        }
        
        for (j in seq_along(GJR)) {
          if (errors[i - j] < 0) {indicator <- 1} else {indicator <- 0}
          GJR[j] <- GJR[j] * (errors[i - j])^2 * indicator
        }
        
        for (j in seq_along(beta)) {
          beta[j] <- beta[j] * vars[i - j]
        }
        
        for (j in seq_along(var_exog)) {
          var_exog[j] <- var_exog[j] * X_var[i, j]
        }
        
        level[i] <- sum(drift) + sum(ar) + sum(ma) + sum(level_exog)
        errors[i] <- data[i] - level[i]
        vars[i] <- omega + sum(alpha) + sum(GJR) + sum(beta) + sum(var_exog)
      }
      
      return(list(level = level, errors = errors, vars = vars))
    }
  }
  
  if (model$specs$density == "skewed-t") {
    
    params <- list(drift = model$estimated_params$drift, ar = model$estimated_params$ar,  
                   ma = model$estimated_params$ma, level_exog = model$estimated_params$level_exog, 
                   omega = model$estimated_params$omega, alpha = model$estimated_params$alpha, 
                   beta = model$estimated_params$beta,  var_exog = model$estimated_params$var_exog, 
                   df = model$estimated_params$df, skew = model$estimated_params$skew, 
                   GJR = model$estimated_params$GJR)

    kappa <- function(df, skew) {
      s_minus <- 1 - skew
      s_plus <- 1 + skew
      K <- (df - 2) / (df - 1)
      c_ <- (gamma((df + 1) / 2) / (sqrt(pi * (df - 2)) * gamma(df / 2)))
      a <- 4 * skew * c_ * K
      b <- sqrt(1 + 3 * skew^2 - a^2)
      
      moment_0 <- function(x) {
        return(pt((x * sqrt(df / (df - 2))), df) / c_)
      }
      
      moment_1 <- function(x) {
        return(-K * (1 + x^2 / (df - 2))^(-(df - 1) / 2))
      }
      
      moment_2 <- function(x) {
        return((df - 2) * ((pt(x, (df - 2)) / (gamma((df - 1) / 2) / (sqrt(pi * (df - 2)) * gamma((df - 2) / 2)))) - moment_0(x)))
      }
      
      L <- c_ * s_minus / b^2 * (s_minus^2 / (2 * c_) + 2 * a * s_minus * K + a^2 / (2 * c_))
      R <- c_ * s_plus / b^2 * (s_plus^2 * (moment_2(a / (1 + skew)) - moment_2(0)) - 2 * a * s_plus * (moment_1(a / (1 + skew)) - moment_1(0)) + a^2 * (moment_0(a / (1 + skew)) - moment_0(0)))
      
      kappa <- L + R
      
      return(kappa)
    }
    
    estimate <- function(params) {
      
      errors <- numeric(length(data))
      vars <- numeric(length(data))
      if (params$skew >= 0) {kappa_ <- kappa(df = params$df, skew = params$skew)} else {kappa_ <- 1 - kappa(df = params$df, skew = -params$skew)}
      
      if ((sum(params$alpha) + sum(params$beta) + kappa_ * sum(params$GJR)) >= 1) {
        vars[1:warmup] <- var(data)
      } else {
        vars[1:warmup] <- params$omega / (1 - sum(params$alpha) - sum(params$beta) - kappa_ * sum(params$GJR))
      }
      
      l <- numeric(length(data))
      
      level <- numeric(length(data))
      
      for (i in seq_along(data)[-(1:warmup)]) {
        
        if (is.null(params$drift)) {
          drift <- 0
        } else {
          drift <- params$drift
        }
        
        ar <- params$ar
        ma <- params$ma
        level_exog <- params$level_exog
        omega <- params$omega
        alpha <- params$alpha
        GJR <- params$GJR
        beta <- params$beta
        var_exog <- params$var_exog
        df <- params$df
        skew <- params$skew
        
        for (j in seq_along(ar)) {
          ar[j] <- ar[j] * data[i - j]
        }
        
        for (j in seq_along(ma)) {
          ma[j] <- ma[j] * errors[i - j]
        }
        
        for (j in seq_along(level_exog)) {
          level_exog[j] <- level_exog[j] * X_level[i, j]
        }
        
        for (j in seq_along(alpha)) {
          alpha[j] <- alpha[j] * (errors[i - j])^2
        }
        
        for (j in seq_along(GJR)) {
          if (errors[i - j] < 0) {indicator <- 1} else {indicator <- 0}
          GJR[j] <- GJR[j] * (errors[i - j])^2 * indicator
        }
        
        for (j in seq_along(beta)) {
          beta[j] <- beta[j] * vars[i - j]
        }
        
        for (j in seq_along(var_exog)) {
          var_exog[j] <- var_exog[j] * X_var[i, j]
        }
        
        level[i] <- sum(drift) + sum(ar) + sum(ma) + sum(level_exog)
        errors[i] <- data[i] - level[i]
        vars[i] <- omega + sum(alpha) + sum(GJR) + sum(beta) + sum(var_exog)
      }
      
      return(list(level = level, errors = errors, vars = vars))
    }
  }
  
  tmp <- estimate(params)
  
  return(list(fitted = tmp))
}
predict_GARCH_MC <- function(model, h, alpha = 0.05, M = 1000,
                             X_predict = list(level_exog = NULL, var_exog = NULL)) { #if any X_predict is NULL, it extrapolates with linear trend
  
  if (h < 1 || h != floor(h)) stop("h must be a positive integer")
  if (alpha <= 0 || alpha >= 1) stop("alpha must be between 0 and 1")
  if (M < 2 || M != floor(M)) stop("M must be an integer >= 2")
  if (!is.list(X_predict)) stop("X_predict must be a list")
  
  if (!model$specs$density %in% c("norm", "t", "skewed-t")) {
    stop("Unsupported density")
  }
  
  data_original <- model$specs$data
  data <- data_original
  params <- model$estimated_params
  fitted <- fit(model)$fitted
  T <- length(data)
  
  #### fractional differencing
  
  if (model$specs$fracdiff == TRUE) {
    
    d <- model$specs$d
    weights <- numeric(T + h)
    weights[1] <- 1
    
    for (i in 2:length(weights)) {
      weights[i] <- weights[i-1] * (i - 1 - d) / i
    }
    
    for (i in seq_along(data)) {
      s <- numeric(i)
      for(j in 1:i) {
        s[j] <- data_original[i - j + 1] * weights[j]
      }
      data[i] <- sum(s)
    }
  }
  
  #### level exogenous
  
  if (length(params$level_exog) > 0) {
    
    X_level <- as.matrix(model$specs$level_exog)
    
    if (nrow(X_level) != T || ncol(X_level) != length(params$level_exog)) {
      stop("Level exogenous dimension mismatch")
    }
    
    if (is.null(X_predict$level_exog) || nrow(as.matrix(X_predict$level_exog)) == 0) {
      
      if (T < 2) stop("At least two observations are required for exogenous trend")
      
      X_level_predict <- matrix(0, h, ncol(X_level))
      
      for (j in seq_along(params$level_exog)) {
        
        trend <- lm(X_level[,j] ~ seq_len(T))
        
        X_level_predict[,j] <- coef(trend)[1] + coef(trend)[2] * (T + seq_len(h))
      }
      
    } else {
      
      X_level_predict <- as.matrix(X_predict$level_exog)
      
      if (nrow(X_level_predict) != h || ncol(X_level_predict) != ncol(X_level)) {
        stop("Level X_predict dimension mismatch")
      }
    }
    
    X_level <- rbind(X_level, X_level_predict)
    
  } else {
    X_level <- NULL
  }
  
  #### variance exogenous
  
  if (length(params$var_exog) > 0) {
    
    X_var <- as.matrix(model$specs$var_exog)
    
    if (nrow(X_var) != T || ncol(X_var) != length(params$var_exog)) {
      stop("Variance exogenous dimension mismatch")
    }
    
    if (is.null(X_predict$var_exog) || nrow(as.matrix(X_predict$var_exog)) == 0) {
      
      if (T < 2) stop("At least two observations are required for exogenous trend")
      
      X_var_predict <- matrix(0, h, ncol(X_var))
      
      for (j in seq_along(params$var_exog)) {
        
        trend <- lm(X_var[,j] ~ seq_len(T))
        
        X_var_predict[,j] <- coef(trend)[1] + coef(trend)[2] * (T + seq_len(h))
      }
      
    } else {
      
      X_var_predict <- as.matrix(X_predict$var_exog)
      
      if (nrow(X_var_predict) != h || ncol(X_var_predict) != ncol(X_var)) {
        stop("Variance X_predict dimension mismatch")
      }
    }
    
    X_var <- rbind(X_var, X_var_predict)
    
  } else {
    X_var <- NULL
  }
  
  #### initialize MC states
  
  data_sim <- matrix(rep(data, M), nrow = T, ncol = M)
  errors <- matrix(rep(fitted$errors, M), nrow = T, ncol = M)
  vars <- matrix(rep(fitted$vars, M), nrow = T, ncol = M)
  
  data_sim <- rbind(data_sim, matrix(0, h, M))
  errors <- rbind(errors, matrix(0, h, M))
  vars <- rbind(vars, matrix(0, h, M))
  
  if (any(!is.finite(fitted$vars)) || any(fitted$vars <= 0)) {
    stop("Invalid historical conditional variance")
  }
  
  #### Hansen skewed-t setup
  
  bc_M <- NULL
  
  if (model$specs$density == "skewed-t") {
    
    if (!requireNamespace("sstvars", quietly = TRUE)) {
      stop("Package sstvars is required for Hansen skewed-t simulations")
    }
    
    bc_M <- sstvars::bounding_const_M(
      nu = params$df,
      lambda = params$skew
    )
  }
  
  #### Monte Carlo recursion
  
  for (i in seq_len(h)) {
    
    t <- T + i
    
    #### level
    
    level <- rep(sum(params$drift), M)
    
    for (j in seq_along(params$ar)) {
      level <- level + params$ar[j] * data_sim[t - j,]
    }
    
    for (j in seq_along(params$ma)) {
      level <- level + params$ma[j] * errors[t - j,]
    }
    
    for (j in seq_along(params$level_exog)) {
      level <- level + params$level_exog[j] * X_level[t,j]
    }
    
    #### variance
    
    vars[t,] <- params$omega
    
    for (j in seq_along(params$alpha)) {
      vars[t,] <- vars[t,] + params$alpha[j] * errors[t - j,]^2
    }
    
    for (j in seq_along(params$GJR)) {
      vars[t,] <- vars[t,] + params$GJR[j] *
        errors[t - j,]^2 * as.numeric(errors[t - j,] < 0)
    }
    
    for (j in seq_along(params$beta)) {
      vars[t,] <- vars[t,] + params$beta[j] * vars[t - j,]
    }
    
    for (j in seq_along(params$var_exog)) {
      vars[t,] <- vars[t,] + params$var_exog[j] * X_var[t,j]
    }
    
    if (any(!is.finite(vars[t,])) || any(vars[t,] <= 0)) {
      stop("Non-positive conditional variance during simulation")
    }
    
    #### innovations
    
    if (model$specs$density == "norm") {
      z <- rnorm(M)
    }
    
    if (model$specs$density == "t") {
      z <- rt(M, df = params$df) * sqrt((params$df - 2) / params$df)
    }
    
    if (model$specs$density == "skewed-t") {
      z <- sstvars::generate_skewed_t(
        n = M,
        nu = params$df,
        lambda = params$skew,
        bc_M = bc_M
      )
    }
    
    errors[t,] <- sqrt(vars[t,]) * z
    
    #### reconstruct series
    
    data_sim[t,] <- level + errors[t,]
    
  }
  
  #### inverse fractional differencing
  
  if (model$specs$fracdiff == TRUE) {
    
    data_raw <- matrix(rep(data_original, M), nrow = T, ncol = M)
    data_raw <- rbind(data_raw, matrix(0, h, M))
    
    for (i in seq_len(h)) {
      
      t <- T + i
      data_raw[t,] <- data_sim[t,]
      
      for (j in 2:t) {
        data_raw[t,] <- data_raw[t,] - weights[j] * data_raw[t - j + 1,]
      }
    }
    
    level_MC <- data_raw[(T + 1):(T + h),,drop = FALSE]
    
  } else {
    
    level_MC <- data_sim[(T + 1):(T + h),,drop = FALSE]
    
  }
  
  vars_MC <- vars[(T + 1):(T + h),,drop = FALSE]
  
  #### prediction intervals
  
  level_interval <- t(apply(
    level_MC, 1, quantile,
    probs = c(alpha / 2, 1 - alpha / 2)
  ))
  
  vars_interval <- t(apply(
    vars_MC, 1, quantile,
    probs = c(alpha / 2, 1 - alpha / 2)
  ))
  
  colnames(level_interval) <- c("lower", "upper")
  colnames(vars_interval) <- c("lower", "upper")
  
  return(list(
    level = rowMeans(level_MC),
    vars = rowMeans(vars_MC),
    X_level = X_level,
    X_var = X_var,
    level_interval = level_interval,
    vars_interval = vars_interval
  ))
}
IRF_GARCH <- function(model, h, shock = 1, M = 5000,
                      X_predict = list(level_exog = NULL, var_exog = NULL)) { #shock is added to model error
  
  if (h < 1 || h != floor(h)) stop("h must be a positive integer")
  if (M < 2 || M != floor(M)) stop("M must be an integer >= 2")
  if (length(shock) != 1 || !is.finite(shock)) stop("Invalid shock")
  
  if (!model$specs$density %in% c("norm", "t", "skewed-t")) {
    stop("Unsupported density")
  }
  
  data_original <- as.numeric(model$specs$data)
  data <- data_original
  
  X_level <- model$specs$level_exog
  X_var <- model$specs$var_exog
  
  params <- model$estimated_params
  fitted <- fit(model)$fitted
  
  T <- length(data)
  
  #### fractional differencing
  
  if (model$specs$fracdiff == TRUE) {
    
    d <- model$specs$d
    
    weights <- numeric(T + h)
    weights[1] <- 1
    
    for (i in 2:length(weights)) {
      weights[i] <- weights[i-1] * (i - 1 - d) / i
    }
    
    for (i in seq_along(data)) {
      s <- numeric(i)
      for(j in 1:i) {
        s[j] <- data_original[i - j + 1] * weights[j]
      }
      data[i] <- sum(s)
    }
  }
  
  #### level exogenous
  
  if (length(params$level_exog) > 0) {
    
    X_level <- as.matrix(X_level)
    
    if (nrow(X_level) != T || ncol(X_level) != length(params$level_exog)) {
      stop("Level exogenous dimension mismatch")
    }
    
    if (is.null(X_predict$level_exog) ||
        nrow(as.matrix(X_predict$level_exog)) == 0) {
      
      X_level_predict <- matrix(0, h, ncol(X_level))
      
      for (j in seq_along(params$level_exog)) {
        
        trend <- lm(X_level[,j] ~ seq_len(T))
        
        X_level_predict[,j] <- coef(trend)[1] +
          coef(trend)[2] * (T + seq_len(h))
      }
      
    } else {
      
      X_level_predict <- as.matrix(X_predict$level_exog)
      
      if (nrow(X_level_predict) != h ||
          ncol(X_level_predict) != ncol(X_level)) {
        stop("Level X_predict dimension mismatch")
      }
    }
    
    X_level <- rbind(X_level, X_level_predict)
    
  } else {
    X_level <- NULL
  }
  
  #### variance exogenous
  
  if (length(params$var_exog) > 0) {
    
    X_var <- as.matrix(X_var)
    
    if (nrow(X_var) != T || ncol(X_var) != length(params$var_exog)) {
      stop("Variance exogenous dimension mismatch")
    }
    
    if (is.null(X_predict$var_exog) ||
        nrow(as.matrix(X_predict$var_exog)) == 0) {
      
      X_var_predict <- matrix(0, h, ncol(X_var))
      
      for (j in seq_along(params$var_exog)) {
        
        trend <- lm(X_var[,j] ~ seq_len(T))
        
        X_var_predict[,j] <- coef(trend)[1] +
          coef(trend)[2] * (T + seq_len(h))
      }
      
    } else {
      
      X_var_predict <- as.matrix(X_predict$var_exog)
      
      if (nrow(X_var_predict) != h ||
          ncol(X_var_predict) != ncol(X_var)) {
        stop("Variance X_predict dimension mismatch")
      }
    }
    
    X_var <- rbind(X_var, X_var_predict)
    
  } else {
    X_var <- NULL
  }
  
  #### generate innovations
  
  if (model$specs$density == "norm") {
    z <- matrix(rnorm((h + 1) * M), nrow = h + 1, ncol = M)
  }
  
  if (model$specs$density == "t") {
    z <- matrix(
      rt((h + 1) * M, df = params$df) *
        sqrt((params$df - 2) / params$df),
      nrow = h + 1, ncol = M
    )
  }
  
  if (model$specs$density == "skewed-t") {
    
    if (!requireNamespace("sstvars", quietly = TRUE)) {
      stop("Package sstvars is required for Hansen skewed-t simulations")
    }
    
    z <- matrix(
      sstvars::generate_skewed_t(
        n = (h + 1) * M,
        nu = params$df,
        lambda = params$skew,
        bc_M = NULL
      ),
      nrow = h + 1, ncol = M
    )
  }
  
  #### Monte Carlo
  
  level_MC <- matrix(0, h, M)
  vars_MC <- matrix(0, h, M)
  
  for (m in seq_len(M)) {
    
    #### baseline
    
    data_base <- data
    errors_base <- fitted$errors
    vars_base <- fitted$vars
    
    #### impulse
    
    data_imp <- data
    errors_imp <- fitted$errors
    vars_imp <- fitted$vars
    
    #### current shock
    
    errors_base[T] <- sqrt(vars_base[T]) * z[1,m]
    errors_imp[T] <- sqrt(vars_imp[T]) * shock
    
    data_base[T] <- fitted$level[T] + errors_base[T]
    data_imp[T] <- fitted$level[T] + errors_imp[T]
    
    #### recursion
    
    for (i in seq_len(h)) {
      
      t <- T + i
      
      #### level
      
      level_base <- sum(params$drift)
      level_imp <- sum(params$drift)
      
      for (j in seq_along(params$ar)) {
        
        level_base <- level_base + params$ar[j] * data_base[t - j]
        level_imp <- level_imp + params$ar[j] * data_imp[t - j]
      }
      
      for (j in seq_along(params$ma)) {
        
        level_base <- level_base + params$ma[j] * errors_base[t - j]
        level_imp <- level_imp + params$ma[j] * errors_imp[t - j]
      }
      
      for (j in seq_along(params$level_exog)) {
        
        level_base <- level_base + params$level_exog[j] * X_level[t,j]
        level_imp <- level_imp + params$level_exog[j] * X_level[t,j]
      }
      
      #### variance
      
      vars_base[t] <- params$omega
      vars_imp[t] <- params$omega
      
      for (j in seq_along(params$alpha)) {
        
        vars_base[t] <- vars_base[t] +
          params$alpha[j] * errors_base[t - j]^2
        
        vars_imp[t] <- vars_imp[t] +
          params$alpha[j] * errors_imp[t - j]^2
      }
      
      for (j in seq_along(params$GJR)) {
        
        if (errors_base[t - j] < 0) {
          indicator <- 1
        } else {
          indicator <- 0
        }
        
        vars_base[t] <- vars_base[t] +
          params$GJR[j] * errors_base[t - j]^2 * indicator
        
        if (errors_imp[t - j] < 0) {
          indicator <- 1
        } else {
          indicator <- 0
        }
        
        vars_imp[t] <- vars_imp[t] +
          params$GJR[j] * errors_imp[t - j]^2 * indicator
      }
      
      for (j in seq_along(params$beta)) {
        
        vars_base[t] <- vars_base[t] +
          params$beta[j] * vars_base[t - j]
        
        vars_imp[t] <- vars_imp[t] +
          params$beta[j] * vars_imp[t - j]
      }
      
      for (j in seq_along(params$var_exog)) {
        
        vars_base[t] <- vars_base[t] +
          params$var_exog[j] * X_var[t,j]
        
        vars_imp[t] <- vars_imp[t] +
          params$var_exog[j] * X_var[t,j]
      }
      
      if (any(!is.finite(c(vars_base[t], vars_imp[t]))) ||
          any(c(vars_base[t], vars_imp[t]) <= 0)) {
        stop("Invalid conditional variance during simulation")
      }
      
      #### innovations
      
      errors_base[t] <- sqrt(vars_base[t]) * z[i + 1,m]
      errors_imp[t] <- sqrt(vars_imp[t]) * z[i + 1,m]
      
      #### reconstruct series
      
      data_base[t] <- level_base + errors_base[t]
      data_imp[t] <- level_imp + errors_imp[t]
      
      #### impulse response
      
      level_MC[i,m] <- data_imp[t] - data_base[t]
      vars_MC[i,m] <- vars_imp[t] - vars_base[t]
      
    }
  }
  
  #### inverse fractional differencing
  
  if (model$specs$fracdiff == TRUE) {
    
    level_MC <- rbind(
      matrix(0, T - 1, M),
      matrix(sqrt(fitted$vars[T]) * (shock - z[1,]), nrow = 1),
      level_MC
    )
    
    for (i in T:(T + h)) {
      
      for (j in 2:i) {
        level_MC[i,] <- level_MC[i,] -
          weights[j] * level_MC[i - j + 1,]
      }
    }
    
    level_MC <- level_MC[(T + 1):(T + h),,drop = FALSE]
  }
  
  #### expected impulse responses
  
  irf_level <- rowMeans(level_MC)
  irf_vars <- rowMeans(vars_MC)
  
  #### half-life of volatility shock
  
  half <- which(abs(irf_vars) <= abs(irf_vars[1]) / 2)[1]
  
  if (length(half) == 0) half <- NA_integer_
  
  return(list(
    level = irf_level,
    vars = irf_vars,
    half_life = half
  ))
}
LR_test <- function(model_full, model_null, alpha = 0.05) {
  
  LR <- 2 * (model_full$log_likelihood - model_null$log_likelihood)
  
  df <- sum(lengths(model_full$estimated_params)) - sum(lengths(model_null$estimated_params))
  p_value <- pchisq(LR, df = df, lower.tail = FALSE)
  reject_H0 <- p_value <= alpha
  
  interpretation <- if (reject_H0) {
    "Reject H0: model_full provides a statistically significant improvement in log-likelihood."
  } else {
    "Do not reject H0: insufficient evidence that model_full improves log-likelihood significantly."
  }
  return(list(p_value = p_value, interpretation = interpretation))
}
summary_GARCH <- function(model, alpha = 0.05, lags = 10) { #Lags for Ljung-box test
  
  specs <- model$specs
  params <- model$estimated_params
  
  k <- sum(lengths(params))
  T <- length(specs$data)
  
  warmup <- max(length(specs$start_ar), length(specs$start_ma), length(specs$start_alpha), 
                length(specs$start_GJR), length(specs$start_beta), 2)
  
  n <- T - warmup
  LH <- model$log_likelihood
  AIC <- -2 * LH + 2 * k
  
  AICc <- if (n > k + 1) {AIC + 2 * k * (k + 1) / (n - k - 1)} else {NA_real_}
  BIC <- -2 * LH + k * log(n)
  HQIC <- -2 * LH + 2 * k * log(log(n))
  
  information_criteria <- c(AIC = AIC, AICc = AICc, BIC = BIC, HQIC = HQIC)
  
  estimates <- unlist(params, use.names = TRUE)
  V <- model$params_var
  if (is.null(V) || !is.matrix(V) || !identical(dim(V), c(k, k))) {
    se <- rep(NA_real_, k)
  } else {
    se <- sqrt(ifelse(diag(V) >= 0, diag(V), NA_real_))
  }
  z_value <- estimates / se
  p_value <- 2 * pnorm(-abs(z_value))
  critical_value <- qnorm(1 - alpha / 2)
  coefficient_table <- data.frame(
    Estimate = estimates,
    Std.Error = se,
    z.value = z_value,
    p.value = p_value,
    CI.lower = estimates - critical_value * se,
    CI.upper = estimates + critical_value * se
  )
  coefficient_table$Significant <- coefficient_table$p.value < alpha
  
  fitted <- fit(model)$fitted
  level <- fitted$level
  errors <- fitted$errors
  vars <- fitted$vars
  idx <- seq.int(warmup + 1, T)
  residuals <- errors[idx]
  fitted_values <- level[idx]
  conditional_variance <- vars[idx]
  standardized_residuals <- residuals / sqrt(conditional_variance)
  
  MSE <- mean(residuals^2)
  RMSE <- sqrt(MSE)
  MAE <- mean(abs(residuals))
  
  residual_statistics <- c(
    MSE = MSE,
    RMSE = RMSE,
    MAE = MAE,
    Mean = mean(residuals),
    SD = sd(residuals),
    Min = min(residuals),
    Max = max(residuals)
  )
  
  # --------------------------------------------------
  # Error diagnostics
  # --------------------------------------------------
  
  normality_test <- tseries::jarque.bera.test(standardized_residuals)
  stationarity_test <- tseries::adf.test(standardized_residuals)
  autocorrelation_test <- Box.test(standardized_residuals, lag = lags, type = "Ljung-Box")
  volatility_test <- Box.test(standardized_residuals^2, lag = lags, type = "Ljung-Box")
  
  error_diagnostics <- list(
    Normality = list(
      Test = "Jarque-Bera",
      Statistic = unname(normality_test$statistic),
      P.value = normality_test$p.value,
      Interpretation = if (normality_test$p.value < alpha) {
        "Reject H0: residuals are not normally distributed"
      } else {
        "Fail to reject H0: no evidence against normality"
      }
    ),
    Stationarity = list(
      Test = "Augmented Dickey-Fuller",
      Statistic = unname(stationarity_test$statistic),
      P.value = stationarity_test$p.value,
      Interpretation = if (stationarity_test$p.value < alpha) {
        "Reject H0: residuals are stationary"
      } else {
        "Fail to reject H0: insufficient evidence of stationarity"
      }
    ),
    Autocorrelation = list(
      Test = "Ljung-Box",
      Statistic = unname(autocorrelation_test$statistic),
      P.value = autocorrelation_test$p.value,
      Interpretation = if (autocorrelation_test$p.value < alpha) {
        "Reject H0: serial autocorrelation detected"
      } else {
        "Fail to reject H0: no significant serial autocorrelation detected"
      }
    ),
    Volatility_dependence = list(
      Test = "Ljung-Box on squared standardized residuals",
      Statistic = unname(volatility_test$statistic),
      P.value = volatility_test$p.value,
      Interpretation = if (volatility_test$p.value < alpha) {
        "Reject H0: remaining volatility dependence detected"
      } else {
        "Fail to reject H0: no significant volatility dependence detected"
      }
    )
  )
  
  # --------------------------------------------------
  # Model metadata
  # --------------------------------------------------
  
  model_information <- list(
    Observations = T,
    Effective_observations = n,
    Parameters = k,
    Log_likelihood = LH,
    Log_likelihood_per_observation = LH / n,
    Density = specs$density,
    Method = specs$method,
    Fractional_differencing = specs$fracdiff
  )
  
  return(list(
    model = model_information,
    coefficients = coefficient_table,
    information_criteria = information_criteria,
    residual_statistics = residual_statistics,
    error_diagnostics = error_diagnostics
  ))
}
