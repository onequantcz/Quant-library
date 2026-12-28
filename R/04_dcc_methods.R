# Multivariate DCC methods
# Filtering, Monte Carlo forecasts, summaries, likelihood-ratio tests and multistart.
# Source functions are preserved from the supplied implementation.

fit_DCC <- function(model) {
  
  if (!is.null(model$model) && is.null(model$estimated_params)) {
    model <- model$model
  }
  
  data <- as.matrix(model$specs$data)
  volatility <- as.matrix(model$specs$volatility)
  
  T <- nrow(data)
  N <- ncol(data)
  
  errors <- data
  vars <- matrix(0, T, N)
  
  R_t <- simplify2array(model$R_t)
  H_t <- simplify2array(model$H_t)
  
  standardized_errors <- data / volatility
  
  for (i in seq_len(T)) {
    
    vars[i, ] <- diag(model$H_t[[i]])
    
  }
  
  tmp <- list(
    errors = errors,
    vars = vars,
    volatility = volatility,
    standardized_errors = standardized_errors,
    R_t = R_t,
    H_t = H_t
  )
  
  return(list(fitted = tmp))
}
predict_DCC_MC <- function(model, models, h, alpha = 0.05, M = 1000,
                           X_predict = NULL) { #if any X_predict is NULL, it extrapolates with linear trend
                                               #models is list of models used in marginal GARCHes, order matters
  
  if (!is.null(model$model) && is.null(model$estimated_params)) {
    model <- model$model
  }
  
  if (h < 1 || h != floor(h)) stop("h must be a positive integer")
  if (alpha <= 0 || alpha >= 1) stop("alpha must be between 0 and 1")
  if (M < 2 || M != floor(M)) stop("M must be an integer >= 2")
  
  data <- as.matrix(model$specs$data)
  volatility <- as.matrix(model$specs$volatility)
  
  T <- nrow(data)
  N <- ncol(data)
  
  params <- model$estimated_params
  
  if (!is.list(models) || length(models) != N) {
    stop("models must contain one GARCH model per column of data")
  }
  
  if (N < 2 || nrow(volatility) != T || ncol(volatility) != N) {
    stop("Data and volatility dimensions do not match")
  }
  
  if (any(!is.finite(data)) || any(!is.finite(volatility)) ||
      any(volatility <= 0)) {
    stop("Invalid historical data or volatility")
  }
  
  if (!model$specs$density %in% c("norm", "t")) {
    stop("Unsupported DCC density")
  }
  
  warmup <- max(
    length(params$alpha),
    length(params$beta),
    length(params$gamma),
    1
  )
  
  if (warmup >= T) {
    stop("The maximum lag order must be smaller than the sample size")
  }
  
  #### standardized errors
  
  z <- data / volatility
  
  n_asym <- z
  n_asym[z >= 0] <- 0
  
  #### Qbar
  
  ridge <- if (is.null(model$specs$ridge)) 1e-8 else model$specs$ridge
  
  Qbar <- cov(z)
  Qbar <- (Qbar + t(Qbar)) / 2
  diag(Qbar) <- diag(Qbar) + ridge
  
  Nbar <- model$Nbar
  
  #### historical Q recursion
  
  Q_history <- vector("list", T)
  
  for (i in seq_len(warmup)) {
    Q_history[[i]] <- Qbar
  }
  
  for (i in seq_len(T)[-(1:warmup)]) {
    
    Qt <- (1 - sum(params$alpha) - sum(params$beta)) * Qbar -
      sum(params$gamma) * Nbar
    
    #### alpha
    
    for (j in seq_along(params$alpha)) {
      Qt <- Qt + params$alpha[j] * tcrossprod(z[i - j, ])
    }
    
    #### beta
    
    for (j in seq_along(params$beta)) {
      Qt <- Qt + params$beta[j] * Q_history[[i - j]]
    }
    
    #### gamma
    
    for (j in seq_along(params$gamma)) {
      Qt <- Qt + params$gamma[j] * tcrossprod(n_asym[i - j, ])
    }
    
    Qt <- (Qt + t(Qt)) / 2
    Q_history[[i]] <- Qt
  }
  
  #### marginal GARCH parameters
  
  marginal_params <- lapply(models, function(x) x$estimated_params)
  
  #### variance exogenous
  
  if (is.null(X_predict)) {
    X_predict <- vector("list", N)
  }
  
  if (!is.list(X_predict) || length(X_predict) != N) {
    stop("X_predict must be a list with one element per marginal model")
  }
  
  X_var <- vector("list", N)
  
  for (i in seq_len(N)) {
    
    if (length(marginal_params[[i]]$var_exog) > 0) {
      
      X_var[[i]] <- as.matrix(models[[i]]$specs$var_exog)
      
      if (nrow(X_var[[i]]) != T ||
          ncol(X_var[[i]]) != length(marginal_params[[i]]$var_exog)) {
        stop("Marginal variance exogenous dimension mismatch")
      }
      
      if (is.null(X_predict[[i]]) || nrow(as.matrix(X_predict[[i]])) == 0) {
        
        if (T < 2) stop("At least two observations are required for exogenous trend")
        
        X_var_predict <- matrix(0, h, ncol(X_var[[i]]))
        
        for (j in seq_along(marginal_params[[i]]$var_exog)) {
          
          trend <- lm(X_var[[i]][,j] ~ seq_len(T))
          
          X_var_predict[,j] <- coef(trend)[1] +
            coef(trend)[2] * (T + seq_len(h))
        }
        
      } else {
        
        X_var_predict <- as.matrix(X_predict[[i]])
        
        if (nrow(X_var_predict) != h ||
            ncol(X_var_predict) != ncol(X_var[[i]])) {
          stop("Marginal X_predict dimension mismatch")
        }
      }
      
      X_var[[i]] <- rbind(X_var[[i]], X_var_predict)
      
    } else {
      
      if (!is.null(X_predict[[i]]) && length(X_predict[[i]]) > 0) {
        stop("X_predict supplied for a model without variance exogenous variables")
      }
      
      X_var[i] <- list(NULL)
    }
  }
  
  #### Monte Carlo matrices
  
  R_MC <- array(0, dim = c(N, N, h, M))
  H_MC <- array(0, dim = c(N, N, h, M))
  
  #### Monte Carlo recursion
  
  for (m in seq_len(M)) {
    
    errors <- rbind(data, matrix(0, h, N))
    vars <- rbind(volatility^2, matrix(0, h, N))
    
    z <- rbind(data / volatility, matrix(0, h, N))
    
    n_asym <- z
    n_asym[n_asym >= 0] <- 0
    
    Q <- Q_history
    
    for (i in seq_len(h)) {
      
      t <- T + i
      
      #### DCC recursion
      
      Qt <- (1 - sum(params$alpha) - sum(params$beta)) * Qbar -
        sum(params$gamma) * Nbar
      
      #### alpha
      
      for (j in seq_along(params$alpha)) {
        Qt <- Qt + params$alpha[j] * tcrossprod(z[t - j, ])
      }
      
      #### beta
      
      for (j in seq_along(params$beta)) {
        Qt <- Qt + params$beta[j] * Q[[t - j]]
      }
      
      #### gamma
      
      for (j in seq_along(params$gamma)) {
        Qt <- Qt + params$gamma[j] * tcrossprod(n_asym[t - j, ])
      }
      
      Qt <- (Qt + t(Qt)) / 2
      
      #### R_t
      
      d <- sqrt(diag(Qt))
      
      if (any(!is.finite(d)) || any(d <= 0)) {
        stop("Invalid Q matrix during simulation")
      }
      
      Rt <- Qt / outer(d, d)
      Rt <- (Rt + t(Rt)) / 2
      
      #### marginal GARCH recursion
      
      for (k in seq_len(N)) {
        
        params_m <- marginal_params[[k]]
        
        vars[t,k] <- params_m$omega
        
        for (j in seq_along(params_m$alpha)) {
          vars[t,k] <- vars[t,k] +
            params_m$alpha[j] * errors[t - j,k]^2
        }
        
        for (j in seq_along(params_m$GJR)) {
          
          if (errors[t - j,k] < 0) {
            indicator <- 1
          } else {
            indicator <- 0
          }
          
          vars[t,k] <- vars[t,k] +
            params_m$GJR[j] * errors[t - j,k]^2 * indicator
        }
        
        for (j in seq_along(params_m$beta)) {
          vars[t,k] <- vars[t,k] +
            params_m$beta[j] * vars[t - j,k]
        }
        
        for (j in seq_along(params_m$var_exog)) {
          vars[t,k] <- vars[t,k] +
            params_m$var_exog[j] * X_var[[k]][t,j]
        }
      }
      
      if (any(!is.finite(vars[t,])) || any(vars[t,] <= 0)) {
        stop("Invalid marginal conditional variance during simulation")
      }
      
      #### H_t
      
      D <- diag(sqrt(vars[t,]))
      Ht <- D %*% Rt %*% D
      
      #### Cholesky
      
      U <- tryCatch(
        chol(Rt),
        error = function(e) NULL
      )
      
      if (is.null(U)) {
        stop("R_t is not positive definite during simulation")
      }
      
      #### innovations
      
      if (model$specs$density == "norm") {
        z[t,] <- as.numeric(t(U) %*% rnorm(N))
      }
      
      if (model$specs$density == "t") {
        z[t,] <- as.numeric(t(U) %*% rnorm(N)) *
          sqrt((params$df - 2) / rchisq(1, df = params$df))
      }
      
      #### reconstruct errors
      
      errors[t,] <- sqrt(vars[t,]) * z[t,]
      
      #### asymmetric component
      
      n_asym[t,] <- z[t,]
      n_asym[t, z[t,] >= 0] <- 0
      
      #### update Q
      
      Q[[t]] <- Qt
      
      #### save matrices
      
      R_MC[,,i,m] <- Rt
      H_MC[,,i,m] <- Ht
      
    }
  }
  
  #### point forecasts
  
  R_t <- lapply(seq_len(h), function(i) {
    apply(R_MC[,,i,,drop = FALSE], c(1,2), mean)
  })
  
  H_t <- lapply(seq_len(h), function(i) {
    apply(H_MC[,,i,,drop = FALSE], c(1,2), mean)
  })
  
  #### prediction intervals
  
  R_interval <- lapply(seq_len(h), function(i) {
    list(
      lower = apply(
        R_MC[,,i,,drop = FALSE], c(1,2), quantile,
        probs = alpha / 2
      ),
      upper = apply(
        R_MC[,,i,,drop = FALSE], c(1,2), quantile,
        probs = 1 - alpha / 2
      )
    )
  })
  
  H_interval <- lapply(seq_len(h), function(i) {
    list(
      lower = apply(
        H_MC[,,i,,drop = FALSE], c(1,2), quantile,
        probs = alpha / 2
      ),
      upper = apply(
        H_MC[,,i,,drop = FALSE], c(1,2), quantile,
        probs = 1 - alpha / 2
      )
    )
  })
  
  return(list(
    R_t = R_t,
    H_t = H_t,
    R_interval = R_interval,
    H_interval = H_interval
  ))
}
summary_DCC <- function(model, alpha = 0.05, lags = 10) { # Lags for Ljung-box test
  
  specs <- model$specs
  params <- model$estimated_params
  
  k <- sum(lengths(params))
  
  T <- nrow(specs$data)
  N <- ncol(specs$data)
  
  warmup <- max(length(specs$start_alpha),
                length(specs$start_beta), 1)
  
  n <- T - warmup
  
  LH <- model$log_likelihood
  
  AIC <- -2 * LH + 2 * k
  
  AICc <- if (n > k + 1) {
    AIC + 2 * k * (k + 1) / (n - k - 1)
  } else {
    NA_real_
  }
  
  BIC <- -2 * LH + k * log(n)
  
  HQIC <- -2 * LH + 2 * k * log(log(n))
  
  information_criteria <- c(
    AIC = AIC,
    AICc = AICc,
    BIC = BIC,
    HQIC = HQIC
  )
  
  #### coefficients
  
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
  
  #### residual statistics
  
  idx <- seq.int(warmup + 1, T)
  
  residuals <- specs$data[idx, , drop = FALSE]
  
  standardized_residuals <- residuals /
    specs$volatility[idx, , drop = FALSE]
  
  MSE <- colMeans(residuals^2)
  
  RMSE <- sqrt(MSE)
  
  MAE <- colMeans(abs(residuals))
  
  #### Model metadata
  
  model_information <- list(
    Observations = T,
    Effective_observations = n,
    Series = N,
    DCC_order = c(
      alpha = length(specs$start_alpha),
      beta = length(specs$start_beta),
      gamma = length(specs$start_gamma)
    ),
    Parameters = k,
    Log_likelihood = LH,
    Log_likelihood_per_observation = LH / n,
    Density = specs$density,
    Method = specs$method
  )
  
  return(list(
    model = model_information,
    coefficients = coefficient_table,
    information_criteria = information_criteria
  ))
  
}
LR_test_DCC <- function(model_full, model_null, alpha = 0.05) {
  
  if (!is.null(model_full$model) &&
      is.null(model_full$estimated_params)) {
    model_full <- model_full$model
  }
  
  if (!is.null(model_null$model) &&
      is.null(model_null$estimated_params)) {
    model_null <- model_null$model
  }
  
  
  n_full <- sum(lengths(model_full$estimated_params))
  n_null <- sum(lengths(model_null$estimated_params))
  
  df <- n_full - n_null
  
  if (df <= 0) {
    stop("Full model must contain more parameters than null model.")
  }
  
  # Likelihood Ratio
  LR <- 2 * (
    model_full$log_likelihood -
      model_null$log_likelihood
  )
  
  # Check whether the comparison is DCC versus aDCC
  gamma_full <- length(model_full$specs$start_gamma) > 0
  gamma_null <- length(model_null$specs$start_gamma) > 0
  
  boundary_test <- gamma_full && !gamma_null && df == 1
  
  if (!is.finite(LR) || LR < 0) {
    warning("Full model has lower log-likelihood than null model.")
    p_value <- NA_real_
    reject_H0 <- NA
  } else {
    
    if (boundary_test) {
      
      p_value <- if (LR == 0) {
        1
      } else {
        0.5 * pchisq(
          LR,
          df = 1,
          lower.tail = FALSE
        )
      }
      
    } else {
      
      p_value <- pchisq(
        LR,
        df = df,
        lower.tail = FALSE
      )
      
    }
    
    reject_H0 <- p_value <= alpha
  }
  
  interpretation <- if (is.na(reject_H0)) {
    
    "LR test is not valid for this comparison."
    
  } else if (reject_H0) {
    
    "Reject H0: model_full provides a statistically significant improvement in log-likelihood."
    
  } else {
    
    "Do not reject H0: insufficient evidence that model_full improves log-likelihood significantly."
    
  }
  
  return(list(
    LR = LR,
    df = df,
    boundary_test = boundary_test,
    p_value = p_value,
    interpretation = interpretation
  ))
}
multistart_DCC <- function(specs_list, k = 5) {
  
  results <- vector("list", length(specs_list))
  
  for (i in seq_along(specs_list)) {
    
    cat("Estimating specification:", i, "/", length(specs_list), "\n")
    
    fit <- tryCatch(
      DCC_estimator(specs_list[[i]]),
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
