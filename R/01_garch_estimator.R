# Univariate ARMA-GARCH estimator
# Maximum-likelihood estimation and optimizer backends.
# Source functions are preserved from the supplied implementation.

GARCH_estimator <- function(specs) {
  
  data <- specs$data
  X_level <- specs$level_exog
  X_var <- specs$var_exog
  warmup <- max(length(specs$start_ar), length(specs$start_ma), length(specs$start_alpha), length(specs$start_GJR), length(specs$start_beta), 2)
  
  if (specs$fracdiff == TRUE) {
    d <- specs$d
    weights <- numeric(length(data))
    weights[1] <- 1
    for (i in 2:length(weights)) {
      weights[i] <- weights[i-1] * (i - 1 - d) / i
    }
    for (i in seq_along(specs$data)) {
      s <- numeric(i)
      for(j in 1:i) {
        s[j] <- specs$data[i - j + 1] * weights[j]
      }
      data[i] <- sum(s)
    }
  }
  
  if (specs$density == "norm") {
    
    params <- list(drift = specs$drift, ar = specs$start_ar, ma = specs$start_ma, level_exog = specs$start_level_exog, 
                   omega = specs$omega, alpha = specs$start_alpha, beta = specs$start_beta, 
                   var_exog = specs$start_var_exog, GJR = specs$start_GJR)
    
    idx <- sapply(params, length)
    
    params_vector <- as.numeric(unlist(params))
    
    unpack <- function(params) {
      out <- list()
      pos <- 1
      for (name in names(idx)) {
        len <- idx[name]
        if (len == 0) {
          out[[name]] <- numeric(0)
        } else {
          out[[name]] <- params[pos:(pos+len-1)]
        }
        pos <- pos + len
      }
      return(out)
    }
    
    reparametrization <- function(params) {
      
      params_re <- params
      params_re$ar <- tanh(params$ar)
      params_re$ma <- tanh(params$ma)
      params_re$omega <- exp(params$omega)
      
      if (length(c(params$alpha, params$beta, params$GJR)) > 0) {
        c_ <- 0.5
        tmp <- exp(c(params$alpha, params$beta, params$GJR))
        tmp <- tmp / (1 + sum(tmp))
        
        k <- length(params$alpha)
        m <- length(params$beta)
        
        
        params_re$alpha <- tmp[seq_len(k)]
        
        if (length(params$beta) > 0) {
          params_re$beta <- tmp[(k+1):(k+m)]
        } else {
          params_re$beta <- numeric(0)
        }
        
        if (length(params$GJR) > 0) {
          params_re$GJR <- tmp[(k+m+1):length(tmp)] / c_
        } else {
          params_re$GJR <- numeric(0)
        }
        
      } else {
        params_re$alpha <- numeric(0)
        params_re$beta  <- numeric(0)
        params_re$GJR   <- numeric(0)
      }
      return(params_re)
    }
    
    #names <- names(unlist(params))
    
    log_likelihood <- function(params) {
      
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
        #if (length(level_exog) != ncol(X_level)) stop("Level exog dimension mismatch")
        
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
        #if (length(var_exog) != ncol(X_var)) stop("Var exog dimension mismatch")
        
        level[i] <- sum(drift) + sum(ar) + sum(ma) + sum(level_exog)
        errors[i] <- data[i] - level[i]
        vars[i] <- omega + sum(alpha) + sum(GJR) + sum(beta) + sum(var_exog)
        l[i] <- -1/2 * (log(2 * pi) + log(vars[i]) + ((errors[i]^2) / vars[i]))
        #l[i] <- -(log(vars[i]) + ((errors[i]^2) / vars[i]))
      }
      
      log_likelihood <- sum(l[-(1:warmup)])
      
      return(log_likelihood)
    }
  }  
  
  if (specs$density == "t") {
    
    params <- list(drift = specs$drift, ar = specs$start_ar, ma = specs$start_ma, level_exog = specs$start_level_exog, 
                   omega = specs$omega, alpha = specs$start_alpha, beta = specs$start_beta, 
                   var_exog = specs$start_var_exog, df = specs$start_df, GJR = specs$start_GJR)
    
    idx <- sapply(params, length)
    
    params_vector <- as.numeric(unlist(params))
    
    unpack <- function(params) {
      out <- list()
      pos <- 1
      for (name in names(idx)) {
        len <- idx[name]
        if (len == 0) {
          out[[name]] <- numeric(0)
        } else {
          out[[name]] <- params[pos:(pos+len-1)]
        }
        pos <- pos + len
      }
      return(out)
    }
    
    reparametrization <- function(params) {
      
      params_re <- params
      params_re$ar <- tanh(params$ar)
      params_re$ma <- tanh(params$ma)
      params_re$omega <- exp(params$omega)
      
      if (length(c(params$alpha, params$beta, params$GJR)) > 0) {
        c_ <- 0.5
        tmp <- exp(c(params$alpha, params$beta, params$GJR))
        tmp <- tmp / (1 + sum(tmp))
        
        k <- length(params$alpha)
        m <- length(params$beta)
        
        params_re$alpha <- tmp[seq_len(k)]
        
        if (length(params$beta) > 0) {
          params_re$beta <- tmp[(k+1):(k+m)]
        } else {
          params_re$beta <- numeric(0)
        }
        
        if (length(params$GJR) > 0) { 
          params_re$GJR <- tmp[(k+m+1):length(tmp)] / c_ 
        } else { 
          params_re$GJR <- numeric(0) 
        }
        
      } else {
        params_re$alpha <- numeric(0)
        params_re$beta  <- numeric(0)
        params_re$GJR   <- numeric(0)
      }
      
      params_re$df <- 2 + exp(params$df)
      
      return(params_re)
    }
    
    log_likelihood <- function(params) {
      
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
        
        z2 <- errors[i]^2
        
        l[i] <- lgamma((df + 1)/2) - lgamma(df/2) -
          0.5 * log((df - 2) * pi * vars[i]) -
          ((df + 1)/2) * log(1 + z2 / ((df - 2) * vars[i]))
        
      }
      
      log_likelihood <- sum(l[-(1:warmup)])
      
      return(log_likelihood)
    }
  }
 
  if (specs$density == "skewed-t") {
    
    params <- list(drift = specs$drift, ar = specs$start_ar, ma = specs$start_ma,
      level_exog = specs$start_level_exog, omega = specs$omega, alpha = specs$start_alpha, beta = specs$start_beta, 
      var_exog = specs$start_var_exog, df = specs$start_df, skew = specs$start_skew, GJR = specs$start_GJR)
    
    idx <- sapply(params, length)
    
    params_vector <- as.numeric(unlist(params))
    
    unpack <- function(params) {
      out <- list()
      pos <- 1
      for (name in names(idx)) {
        len <- idx[name]
        if (len == 0) {
          out[[name]] <- numeric(0)
        } else {
          out[[name]] <- params[pos:(pos + len - 1)]
        }
        pos <- pos + len
      }
      return(out)
    }
    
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
    
    reparametrization <- function(params) {
      
      params_re <- params
      params_re$ar <- tanh(params$ar)
      params_re$ma <- tanh(params$ma)
      params_re$omega <- exp(params$omega)
      params_re$df <- 2 + exp(params$df)
      params_re$skew <- tanh(params$skew)
      if (params_re$skew >= 0) {kappa_ <- kappa(df = params_re$df, skew = params_re$skew)} else {kappa_ <- 1 - kappa(df = params_re$df, skew = -params_re$skew)}
      
      if (length(c(params$alpha, params$beta, params$GJR)) > 0) {
        c_ <- kappa_
        tmp <- exp(c(params$alpha, params$beta, params$GJR))
        tmp <- tmp / (1 + sum(tmp))
        
        k <- length(params$alpha)
        m <- length(params$beta)
        
        params_re$alpha <- tmp[seq_len(k)]
        
        if (length(params$beta) > 0) {
          params_re$beta <- tmp[(k+1):(k+m)]
        } else {
          params_re$beta <- numeric(0)
        }
        
        if (length(params$GJR) > 0) { 
          params_re$GJR <- tmp[(k+m+1):length(tmp)] / c_ 
        } else { 
          params_re$GJR <- numeric(0) 
        }
        
      } else {
        params_re$alpha <- numeric(0)
        params_re$beta  <- numeric(0)
        params_re$GJR   <- numeric(0)
      }
      
      return(params_re)
    }
    
    log_likelihood <- function(params) {
      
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
        
        z <- errors[i] / sqrt(vars[i])
        
        c_ <- (gamma((df + 1) / 2) / (sqrt(pi * (df - 2)) * gamma(df / 2)))
        a <- 4 * skew * c_ * ((df - 2) / (df - 1))
        b <- sqrt(1 + 3 * skew^2 - a^2)
        if (z >= (-a / b)) {s <- -1} else {s <- 1}
        
        l[i] <- log(b) + log(c_) - ((df + 1) / 2) * log(1 + (1 / (df - 2)) * ((b * z + a) / (1 - s * skew))^2) - 0.5 * log(vars[i])
      }
      
      log_likelihood <- sum(l[-(1:warmup)])
      
      return(log_likelihood)
    }
  }
   

  if (specs$method == "GD") {
    
    if (specs$gradient == "numeric") {
      
      gradient <- function(params_vector) {
      
      gradient <- params_vector
      
      for (i in seq_along(gradient)) {
        
        tmp_plus <- params_vector
        tmp_plus[i] <- params_vector[i] + 1e-5
        tmp_plus <- unpack(tmp_plus)
        tmp_minus <- params_vector
        tmp_minus[i] <- params_vector[i] - 1e-5
        tmp_minus <- unpack(tmp_minus)
        gradient[i] <- (log_likelihood(reparametrization(tmp_plus)) - log_likelihood(reparametrization(tmp_minus))) / (2 * 1e-5)
      }
      
      return(gradient)
    }
    }
    
    if (specs$gradient == "analytic") {
      
      if (specs$density == "norm") {
        gradient <- function(params_vector){
          
          params_raw <- unpack(params_vector)
          params <- reparametrization(params_raw)
          
          drift <- if(length(params$drift)==0) 0 else params$drift
          ar <- params$ar
          ma <- params$ma
          level_exog <- params$level_exog
          
          alpha <- params$alpha
          beta <- params$beta
          var_exog <- params$var_exog
          
          omega <- params$omega
          
          p <- length(ar)
          q <- length(ma)
          kx <- length(level_exog)
          
          r <- length(alpha)
          s <- length(beta)
          kz <- length(var_exog)
          
          T <- length(data)
          k <- length(params_vector)
          
          errors <- numeric(T)
          vars <- numeric(T)
          
          score <- numeric(k)
          
          #### derivative states
          d_e <- numeric(k)
          d_h <- numeric(k)
          
          if(sum(alpha)+sum(beta)>=1){
            vars[1:warmup] <- var(data)
          } else {
            vars[1:warmup] <- omega/(1-sum(alpha)-sum(beta))
          }
          
          for(t in seq_along(data)[-(1:warmup)]){
            
            #### mean
            
            mu <- drift
            
            if(p>0){
              for(i in 1:p){
                mu <- mu + ar[i]*data[t-i]
              }
            }
            
            if(q>0){
              for(i in 1:q){
                mu <- mu + ma[i]*errors[t-i]
              }
            }
            
            if(kx>0){
              for(i in 1:kx){
                mu <- mu + level_exog[i]*X_level[t,i]
              }
            }
            
            errors[t] <- data[t] - mu
            
            #### variance
            
            h <- omega
            
            if(r>0){
              for(i in 1:r){
                h <- h + alpha[i]*errors[t-i]^2
              }
            }
            
            if(s>0){
              for(i in 1:s){
                h <- h + beta[i]*vars[t-i]
              }
            }
            
            if(kz>0){
              for(i in 1:kz){
                h <- h + var_exog[i]*X_var[t,i]
              }
            }
            
            vars[t] <- h
            
            #### derivative recursion
            
            new_d_e <- numeric(k)
            new_d_h <- numeric(k)
            
            idx <- 1
            
            #### drift
            if(length(params_raw$drift)>0){
              
              new_d_e[idx] <- -1
              
              if(q>0){
                for(j in 1:q){
                  new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                }
              }
              
              idx <- idx+1
            }
            
            #### AR
            if(p>0){
              for(i in 1:p){
                
                new_d_e[idx] <- -data[t-i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### MA
            if(q>0){
              for(i in 1:q){
                
                new_d_e[idx] <- -errors[t-i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### level exog
            if(kx>0){
              for(i in 1:kx){
                
                new_d_e[idx] <- -X_level[t,i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### omega
            new_d_h[idx] <- 1
            
            if(s>0){
              for(j in 1:s){
                new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
              }
            }
            
            idx <- idx+1
            
            #### alpha
            if(r>0){
              for(i in 1:r){
                
                new_d_h[idx] <- errors[t-i]^2
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### beta
            if(s>0){
              for(i in 1:s){
                
                new_d_h[idx] <- vars[t-i]
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### variance exog
            if(kz>0){
              for(i in 1:kz){
                
                new_d_h[idx] <- X_var[t,i]
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### score update
            
            for(j in 1:k){
              
              score[j] <- score[j] +
                (errors[t]/vars[t]) * (-new_d_e[j]) +
                0.5*(errors[t]^2/vars[t]-1)/vars[t] * new_d_h[j]
              
            }
            
            d_e <- new_d_e
            d_h <- new_d_h
            
          }
          
          #### chain rule
          
          idx <- 1
          
          if(length(params_raw$drift)>0){
            idx <- idx+1
          }
          
          if(p>0){
            for(i in 1:p){
              score[idx] <- score[idx]*(1 - tanh(params_raw$ar[i])^2)
              idx <- idx+1
            }
          }
          
          if(q>0){
            for(i in 1:q){
              score[idx] <- score[idx]*(1 - tanh(params_raw$ma[i])^2)
              idx <- idx+1
            }
          }
          
          idx <- idx + kx
          
          score[idx] <- score[idx]*exp(params_raw$omega)
          idx <- idx+1
          
          if(r+s>0){
            
            tmp <- exp(c(params_raw$alpha, params_raw$beta))
            S <- 1 + sum(tmp)
            
            soft <- tmp / S
            
            score_ab <- score[idx:(idx+r+s-1)]
            
            new_grad <- numeric(r+s)
            
            for(i in 1:(r+s)){
              for(j in 1:(r+s)){
                
                if(i==j){
                  d <- soft[i]*(1-soft[j])
                } else {
                  d <- -soft[i]*soft[j]
                }
                
                new_grad[i] <- new_grad[i] + score_ab[j]*d
                
              }
            }
            
            score[idx:(idx+r+s-1)] <- new_grad
          }
          
          return(score)
          
        }
      }
      
      if (specs$density == "t") {
        gradient <- function(params_vector){
        
        params_raw <- unpack(params_vector)
        params <- reparametrization(params_raw)
        
        drift <- if(length(params$drift)==0) 0 else params$drift
        ar <- params$ar
        ma <- params$ma
        level_exog <- params$level_exog
        
        alpha <- params$alpha
        beta <- params$beta
        var_exog <- params$var_exog
        
        omega <- params$omega
        df <- params$df
        
        p <- length(ar)
        q <- length(ma)
        kx <- length(level_exog)
        
        r <- length(alpha)
        s <- length(beta)
        kz <- length(var_exog)
        
        T <- length(data)
        k <- length(params_vector)
        
        errors <- numeric(T)
        vars <- numeric(T)
        
        score <- numeric(k)
        
        #### derivative states
        d_e <- numeric(k)
        d_h <- numeric(k)
        
        if(sum(alpha)+sum(beta)>=1){
          vars[1:warmup] <- var(data)
        } else {
          vars[1:warmup] <- omega/(1-sum(alpha)-sum(beta))
        }
        
        for(t in seq_along(data)[-(1:warmup)]){
          
          #### mean
          
          mu <- drift
          
          if(p>0){
            for(i in 1:p){
              mu <- mu + ar[i]*data[t-i]
            }
          }
          
          if(q>0){
            for(i in 1:q){
              mu <- mu + ma[i]*errors[t-i]
            }
          }
          
          if(kx>0){
            for(i in 1:kx){
              mu <- mu + level_exog[i]*X_level[t,i]
            }
          }
          
          errors[t] <- data[t] - mu
          
          #### variance
          
          h <- omega
          
          if(r>0){
            for(i in 1:r){
              h <- h + alpha[i]*errors[t-i]^2
            }
          }
          
          if(s>0){
            for(i in 1:s){
              h <- h + beta[i]*vars[t-i]
            }
          }
          
          if(kz>0){
            for(i in 1:kz){
              h <- h + var_exog[i]*X_var[t,i]
            }
          }
          
          vars[t] <- h
          
          #### derivative recursion
          
          new_d_e <- numeric(k)
          new_d_h <- numeric(k)
          
          idx <- 1
          
          #### drift
          if(length(params_raw$drift)>0){
            
            new_d_e[idx] <- -1
            
            if(q>0){
              for(j in 1:q){
                new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
              }
            }
            
            idx <- idx+1
          }
          
          #### AR
          if(p>0){
            for(i in 1:p){
              
              new_d_e[idx] <- -data[t-i]
              
              if(q>0){
                for(j in 1:q){
                  new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                }
              }
              
              idx <- idx+1
            }
          }
          
          #### MA
          if(q>0){
            for(i in 1:q){
              
              new_d_e[idx] <- -errors[t-i]
              
              if(q>0){
                for(j in 1:q){
                  new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                }
              }
              
              idx <- idx+1
            }
          }
          
          #### level exog
          if(kx>0){
            for(i in 1:kx){
              
              new_d_e[idx] <- -X_level[t,i]
              
              if(q>0){
                for(j in 1:q){
                  new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                }
              }
              
              idx <- idx+1
            }
          }
          
          #### omega
          new_d_h[idx] <- 1
          
          if(s>0){
            for(j in 1:s){
              new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
            }
          }
          
          idx <- idx+1
          
          #### alpha
          if(r>0){
            for(i in 1:r){
              
              new_d_h[idx] <- errors[t-i]^2
              
              if(s>0){
                for(j in 1:s){
                  new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                }
              }
              
              idx <- idx+1
            }
          }
          
          #### beta
          if(s>0){
            for(i in 1:s){
              
              new_d_h[idx] <- vars[t-i]
              
              if(s>0){
                for(j in 1:s){
                  new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                }
              }
              
              idx <- idx+1
            }
          }
          
          #### variance exog
          if(kz>0){
            for(i in 1:kz){
              
              new_d_h[idx] <- X_var[t,i]
              
              if(s>0){
                for(j in 1:s){
                  new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                }
              }
              
              idx <- idx+1
            }
          }
          
          #### Student-t score weights
          
          z2 <- errors[t]^2 / vars[t]
          
          w1 <- (df + 1)/(df - 2 + z2)
          
          w2 <- 0.5*((df + 1)*z2/(df - 2 + z2) - 1)
          
          #### score update
          
          for(j in 1:k){
            
            score[j] <- score[j] +
              w1*(errors[t]/vars[t])*(-new_d_e[j]) +
              (w2/vars[t])*new_d_h[j]
            
          }
          
          #### df derivative
          
          term1 <- 0.5*(digamma((df+1)/2) - digamma(df/2))
          term2 <- -1/(2*(df-2))
          term3 <- -0.5*log(1 + z2/(df-2))
          term4 <- (df+1)*z2/(2*(df-2)*(df-2+z2))
          
          score[k] <- score[k] + term1 + term2 + term3 + term4
          
          d_e <- new_d_e
          d_h <- new_d_h
          
        }
        
        #### chain rule
        
        idx <- 1
        
        if(length(params_raw$drift)>0){
          idx <- idx+1
        }
        
        if(p>0){
          for(i in 1:p){
            score[idx] <- score[idx]*(1 - tanh(params_raw$ar[i])^2)
            idx <- idx+1
          }
        }
        
        if(q>0){
          for(i in 1:q){
            score[idx] <- score[idx]*(1 - tanh(params_raw$ma[i])^2)
            idx <- idx+1
          }
        }
        
        idx <- idx + kx
        
        score[idx] <- score[idx]*exp(params_raw$omega)
        idx <- idx+1
        
        if(r+s>0){
          
          tmp <- exp(c(params_raw$alpha, params_raw$beta))
          S <- 1 + sum(tmp)
          
          soft <- tmp / S
          
          score_ab <- score[idx:(idx+r+s-1)]
          
          new_grad <- numeric(r+s)
          
          for(i in 1:(r+s)){
            for(j in 1:(r+s)){
              
              if(i==j){
                d <- soft[i]*(1-soft[j])
              } else {
                d <- -soft[i]*soft[j]
              }
              
              new_grad[i] <- new_grad[i] + score_ab[j]*d
              
            }
          }
          
          score[idx:(idx+r+s-1)] <- new_grad
        }
        
        #### df chain rule
        
        score[k] <- score[k]*exp(params_raw$df)
        
        return(score)
        
      }
      }
      
      
    }
    
    likelihood_history <- numeric(specs$iterations)
    
    params_old <- params_vector
    params_lookahead <- params_vector
    v <- numeric(length(params_vector))
    v_old <- v
    learning_rate <- rep(specs$learning_rate, length(params_vector))
    inert <- specs$inert
    eta_plus <- specs$eta_plus
    eta_minus <- specs$eta_minus
    gradient_old <- gradient(params_vector)
    
    for (iter in 1:specs$iterations) {
      
      params_lookahead <- params_old + inert * v_old
      gradient_new <- gradient(params_lookahead)
      v <- inert * v_old + learning_rate * gradient_new
      params_new <- params_old + v
      sign <- sign(gradient_old) == sign(gradient_new)
      sign[!is.finite(sign)] <- FALSE
      learning_rate[sign] <- pmin((learning_rate[sign] * eta_plus), 1)
      learning_rate[!sign] <- pmin((learning_rate[!sign] * eta_minus), 1)
      gradient_old <- gradient_new
      v_old <- v
      ll_old <- log_likelihood(reparametrization(unpack(params_old)))
      ll_new <- log_likelihood(reparametrization(unpack(params_new)))
      ll_change <- abs(ll_new - ll_old) / (1 + abs(ll_old))
      
      if(any(!is.finite(params_new))) {
        cat("Parameters became non-finite\n")
        break
      }
      
      if(all(abs(params_old - params_new) < specs$convergence, na.rm = TRUE)) {
        cat("Parameter convergence reached at iteration ", iter, "\n")
        params_old <- params_new
        break
      }
      
      if (ll_change < specs$convergence_ll) {
        cat("Log-likelihood convergence reached at iteration ", iter, "\n")
        params_old <- params_new
        break
      }
      
      params_old <- params_new
      likelihood_history[iter] <- log_likelihood(reparametrization(unpack(params_old)))
      #cat(log_likelihood(split(params_new, rep(names(idx), idx))), "\n")
      cat(params_new, "\n")
    }
    
    estimated_params <- unpack(params_old)
    estimated_params <- reparametrization(estimated_params)
    
    hessian <- function(params_vector) {
      
      H <- matrix(nrow = length(params_vector), ncol = length(params_vector))
      
      for (i in seq_along(params_vector)) {
        
        for (j in seq_along(params_vector)) {
          
          if (i == j) {
            tmp <- params_vector
            tmp <- unpack(tmp)
            tmp_plus <- params_vector
            tmp_minus <- params_vector
            tmp_plus[i] <- tmp_plus[i] + 1e-4
            tmp_plus <- unpack(tmp_plus)
            tmp_minus[i] <- tmp_minus[i] - 1e-4
            tmp_minus <- unpack(tmp_minus)
            H[i, j] <- (log_likelihood(reparametrization(tmp_plus))  - 2 * log_likelihood(reparametrization(tmp))  + log_likelihood(reparametrization(tmp_minus))) / ((1e-4)^2)
          }
          
          if (i != j) {
            tmp_plus_plus <- params_vector
            tmp_plus_plus[i] <- tmp_plus_plus[i] + 1e-4
            tmp_plus_plus[j] <- tmp_plus_plus[j] + 1e-4
            tmp_plus_plus <- unpack(tmp_plus_plus)
            tmp_plus_minus <- params_vector
            tmp_plus_minus[i] <- tmp_plus_minus[i] + 1e-4
            tmp_plus_minus[j] <- tmp_plus_minus[j] - 1e-4
            tmp_plus_minus <- unpack(tmp_plus_minus)
            tmp_minus_plus <- params_vector
            tmp_minus_plus[i] <- tmp_minus_plus[i] - 1e-4
            tmp_minus_plus[j] <- tmp_minus_plus[j] + 1e-4
            tmp_minus_plus <- unpack(tmp_minus_plus)
            tmp_minus_minus <- params_vector
            tmp_minus_minus[i] <- tmp_minus_minus[i] - 1e-4
            tmp_minus_minus[j] <- tmp_minus_minus[j] - 1e-4
            tmp_minus_minus <- unpack(tmp_minus_minus)
            H[i, j] <- (log_likelihood(reparametrization(tmp_plus_plus)) - log_likelihood(reparametrization(tmp_plus_minus)) - log_likelihood(reparametrization(tmp_minus_plus)) 
                        + log_likelihood(reparametrization(tmp_minus_minus))) / (4 * (1e-4)^2)
          }
        }
      }
      
      return(H)
    }
    
    jacobian <- function(params_vector, eps = 1e-5) {
      
      theta <- unlist(reparametrization(unpack(params_vector)))
      
      k <- length(params_vector)
      J <- matrix(0, k, k)
      
      for (j in seq_len(k)) {
        
        plus <- params_vector
        minus <- params_vector
        
        plus[j] <- plus[j] + eps
        minus[j] <- minus[j] - eps
        
        theta_plus <-
          unlist(reparametrization(unpack(plus)))
        
        theta_minus <-
          unlist(reparametrization(unpack(minus)))
        
        J[, j] <-
          (theta_plus - theta_minus) / (2 * eps)
      }
      
      return(J)
    }
    
    params_var <- tryCatch(
      jacobian(params_old) %*% solve(-hessian(params_old)) %*% t(jacobian(params_old)),
      error = function(e) {
        warning("Hessian is singular: covariance matrix unavailable")
        NULL
      }
    )
    
    LH <- log_likelihood(estimated_params)
  }
  
  if (specs$method == "SPSA") {
    
    gradient <- function(params_vector, eps) {
      
      gradient <- params_vector
      v <- sample(c(-1, 1), length(params_vector), replace = TRUE)
      L_plus <- log_likelihood(reparametrization(unpack(params_vector + eps * v)))
      L_minus <- log_likelihood(reparametrization(unpack(params_vector - eps * v)))
      
      gradient <- ((L_plus - L_minus) / (2 * eps)) * v * length(params_vector)
      
      return(gradient)
    }
    
    likelihood_history <- numeric(specs$iterations)
    tmp <- matrix(nrow = 1, ncol = length(params_vector))
    tmp[1, ] <- params_vector
    
    params_old <- params_vector
    c <- specs$eps
    learning_rate <- specs$learning_rate
    
    for (iter in 1:specs$iterations) {
      
      eps <- c / (iter^(0.166))
      learning_rate <- specs$learning_rate / ((iter + 0.1 * specs$iterations)^(0.602))
      params_new <- params_old + learning_rate * gradient(params_old, eps)
      ll_old <- log_likelihood(reparametrization(unpack(params_old)))
      ll_new <- log_likelihood(reparametrization(unpack(params_new)))
      ll_change <- abs(ll_new - ll_old) / (1 + abs(ll_old))
      
      if(any(!is.finite(params_new))) {
        cat("Parameters became non-finite\n")
        break
      }
      
      if(all(abs(params_old - params_new) < specs$convergence, na.rm = TRUE)) {
        cat("Parameter convergence reached at iteration ", iter, "\n")
        params_old <- params_new
        break
      }
      
      if (ll_change < specs$convergence_ll) {
        cat("Log-likelihood convergence reached at iteration ", iter, "\n")
        params_old <- params_new
        break
      }
      
      params_old <- params_new
      tmp <- rbind(tmp, params_old)
      likelihood_history[iter] <- log_likelihood(reparametrization(unpack(params_old)))
      #cat(log_likelihood(split(params_new, rep(names(idx), idx))), "\n")
      cat(params_old, "\n")
    }
    
    params_old <- colMeans(tmp[((nrow(tmp) - specs$mean_last + 1):nrow(tmp)), ])
    
    estimated_params <- unpack(params_old)
    estimated_params <- reparametrization(estimated_params)
    
    hessian <- function(params_vector) {
      
      H <- matrix(nrow = length(params_vector), ncol = length(params_vector))
      
      for (i in seq_along(params_vector)) {
        
        for (j in seq_along(params_vector)) {
          
          if (i == j) {
            tmp <- params_vector
            tmp <- unpack(tmp)
            tmp_plus <- params_vector
            tmp_minus <- params_vector
            tmp_plus[i] <- tmp_plus[i] + 1e-4
            tmp_plus <- unpack(tmp_plus)
            tmp_minus[i] <- tmp_minus[i] - 1e-4
            tmp_minus <- unpack(tmp_minus)
            H[i, j] <- (log_likelihood(reparametrization(tmp_plus))  - 2 * log_likelihood(reparametrization(tmp))  + log_likelihood(reparametrization(tmp_minus))) / ((1e-4)^2)
          }
          
          if (i != j) {
            tmp_plus_plus <- params_vector
            tmp_plus_plus[i] <- tmp_plus_plus[i] + 1e-4
            tmp_plus_plus[j] <- tmp_plus_plus[j] + 1e-4
            tmp_plus_plus <- unpack(tmp_plus_plus)
            tmp_plus_minus <- params_vector
            tmp_plus_minus[i] <- tmp_plus_minus[i] + 1e-4
            tmp_plus_minus[j] <- tmp_plus_minus[j] - 1e-4
            tmp_plus_minus <- unpack(tmp_plus_minus)
            tmp_minus_plus <- params_vector
            tmp_minus_plus[i] <- tmp_minus_plus[i] - 1e-4
            tmp_minus_plus[j] <- tmp_minus_plus[j] + 1e-4
            tmp_minus_plus <- unpack(tmp_minus_plus)
            tmp_minus_minus <- params_vector
            tmp_minus_minus[i] <- tmp_minus_minus[i] - 1e-4
            tmp_minus_minus[j] <- tmp_minus_minus[j] - 1e-4
            tmp_minus_minus <- unpack(tmp_minus_minus)
            H[i, j] <- (log_likelihood(reparametrization(tmp_plus_plus)) - log_likelihood(reparametrization(tmp_plus_minus)) - log_likelihood(reparametrization(tmp_minus_plus)) 
                        + log_likelihood(reparametrization(tmp_minus_minus))) / (4 * (1e-4)^2)
          }
        }
      }
      
      return(H)
    }
    
    jacobian <- function(params_vector, eps = 1e-5) {
      
      theta <- unlist(reparametrization(unpack(params_vector)))
      
      k <- length(params_vector)
      J <- matrix(0, k, k)
      
      for (j in seq_len(k)) {
        
        plus <- params_vector
        minus <- params_vector
        
        plus[j] <- plus[j] + eps
        minus[j] <- minus[j] - eps
        
        theta_plus <-
          unlist(reparametrization(unpack(plus)))
        
        theta_minus <-
          unlist(reparametrization(unpack(minus)))
        
        J[, j] <-
          (theta_plus - theta_minus) / (2 * eps)
      }
      
      return(J)
    }
    
    params_var <- tryCatch(
      jacobian(params_old) %*% solve(-hessian(params_old)) %*% t(jacobian(params_old)),
      error = function(e) {
        warning("Hessian is singular: covariance matrix unavailable")
        NULL
      }
    )
    
    LH <- log_likelihood(estimated_params)
    
  }
  
  if (specs$method == "BFGS") {
    
    if (specs$gradient == "numeric") {
      
      gradient <- function(params_vector) {
        
        gradient <- params_vector
        
        for (i in seq_along(gradient)) {
          
          tmp_plus <- params_vector
          tmp_plus[i] <- params_vector[i] + 1e-5
          tmp_plus <- unpack(tmp_plus)
          tmp_minus <- params_vector
          tmp_minus[i] <- params_vector[i] - 1e-5
          tmp_minus <- unpack(tmp_minus)
          gradient[i] <- (log_likelihood(reparametrization(tmp_plus)) - log_likelihood(reparametrization(tmp_minus))) / (2 * 1e-5)
        }
        
        return(gradient)
      }
    }
    
    if (specs$gradient == "analytic") {
      
      if (specs$density == "norm") {
        gradient <- function(params_vector){
          
          params_raw <- unpack(params_vector)
          params <- reparametrization(params_raw)
          
          drift <- if(length(params$drift)==0) 0 else params$drift
          ar <- params$ar
          ma <- params$ma
          level_exog <- params$level_exog
          
          alpha <- params$alpha
          beta <- params$beta
          var_exog <- params$var_exog
          
          omega <- params$omega
          
          p <- length(ar)
          q <- length(ma)
          kx <- length(level_exog)
          
          r <- length(alpha)
          s <- length(beta)
          kz <- length(var_exog)
          
          T <- length(data)
          k <- length(params_vector)
          
          errors <- numeric(T)
          vars <- numeric(T)
          
          score <- numeric(k)
          
          #### derivative states
          d_e <- numeric(k)
          d_h <- numeric(k)
          
          if(sum(alpha)+sum(beta)>=1){
            vars[1:warmup] <- var(data)
          } else {
            vars[1:warmup] <- omega/(1-sum(alpha)-sum(beta))
          }
          
          for(t in seq_along(data)[-(1:warmup)]){
            
            #### mean
            
            mu <- drift
            
            if(p>0){
              for(i in 1:p){
                mu <- mu + ar[i]*data[t-i]
              }
            }
            
            if(q>0){
              for(i in 1:q){
                mu <- mu + ma[i]*errors[t-i]
              }
            }
            
            if(kx>0){
              for(i in 1:kx){
                mu <- mu + level_exog[i]*X_level[t,i]
              }
            }
            
            errors[t] <- data[t] - mu
            
            #### variance
            
            h <- omega
            
            if(r>0){
              for(i in 1:r){
                h <- h + alpha[i]*errors[t-i]^2
              }
            }
            
            if(s>0){
              for(i in 1:s){
                h <- h + beta[i]*vars[t-i]
              }
            }
            
            if(kz>0){
              for(i in 1:kz){
                h <- h + var_exog[i]*X_var[t,i]
              }
            }
            
            vars[t] <- h
            
            #### derivative recursion
            
            new_d_e <- numeric(k)
            new_d_h <- numeric(k)
            
            idx <- 1
            
            #### drift
            if(length(params_raw$drift)>0){
              
              new_d_e[idx] <- -1
              
              if(q>0){
                for(j in 1:q){
                  new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                }
              }
              
              idx <- idx+1
            }
            
            #### AR
            if(p>0){
              for(i in 1:p){
                
                new_d_e[idx] <- -data[t-i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### MA
            if(q>0){
              for(i in 1:q){
                
                new_d_e[idx] <- -errors[t-i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### level exog
            if(kx>0){
              for(i in 1:kx){
                
                new_d_e[idx] <- -X_level[t,i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### omega
            new_d_h[idx] <- 1
            
            if(s>0){
              for(j in 1:s){
                new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
              }
            }
            
            idx <- idx+1
            
            #### alpha
            if(r>0){
              for(i in 1:r){
                
                new_d_h[idx] <- errors[t-i]^2
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### beta
            if(s>0){
              for(i in 1:s){
                
                new_d_h[idx] <- vars[t-i]
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### variance exog
            if(kz>0){
              for(i in 1:kz){
                
                new_d_h[idx] <- X_var[t,i]
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### score update
            
            for(j in 1:k){
              
              score[j] <- score[j] +
                (errors[t]/vars[t]) * (-new_d_e[j]) +
                0.5*(errors[t]^2/vars[t]-1)/vars[t] * new_d_h[j]
              
            }
            
            d_e <- new_d_e
            d_h <- new_d_h
            
          }
          
          #### chain rule
          
          idx <- 1
          
          if(length(params_raw$drift)>0){
            idx <- idx+1
          }
          
          if(p>0){
            for(i in 1:p){
              score[idx] <- score[idx]*(1 - tanh(params_raw$ar[i])^2)
              idx <- idx+1
            }
          }
          
          if(q>0){
            for(i in 1:q){
              score[idx] <- score[idx]*(1 - tanh(params_raw$ma[i])^2)
              idx <- idx+1
            }
          }
          
          idx <- idx + kx
          
          score[idx] <- score[idx]*exp(params_raw$omega)
          idx <- idx+1
          
          if(r+s>0){
            
            tmp <- exp(c(params_raw$alpha, params_raw$beta))
            S <- 1 + sum(tmp)
            
            soft <- tmp / S
            
            score_ab <- score[idx:(idx+r+s-1)]
            
            new_grad <- numeric(r+s)
            
            for(i in 1:(r+s)){
              for(j in 1:(r+s)){
                
                if(i==j){
                  d <- soft[i]*(1-soft[j])
                } else {
                  d <- -soft[i]*soft[j]
                }
                
                new_grad[i] <- new_grad[i] + score_ab[j]*d
                
              }
            }
            
            score[idx:(idx+r+s-1)] <- new_grad
          }
          
          return(score)
          
        }
      }
      
      if (specs$density == "t") {
        gradient <- function(params_vector){
          
          params_raw <- unpack(params_vector)
          params <- reparametrization(params_raw)
          
          drift <- if(length(params$drift)==0) 0 else params$drift
          ar <- params$ar
          ma <- params$ma
          level_exog <- params$level_exog
          
          alpha <- params$alpha
          beta <- params$beta
          var_exog <- params$var_exog
          
          omega <- params$omega
          df <- params$df
          
          p <- length(ar)
          q <- length(ma)
          kx <- length(level_exog)
          
          r <- length(alpha)
          s <- length(beta)
          kz <- length(var_exog)
          
          T <- length(data)
          k <- length(params_vector)
          
          errors <- numeric(T)
          vars <- numeric(T)
          
          score <- numeric(k)
          
          #### derivative states
          d_e <- numeric(k)
          d_h <- numeric(k)
          
          if(sum(alpha)+sum(beta)>=1){
            vars[1:warmup] <- var(data)
          } else {
            vars[1:warmup] <- omega/(1-sum(alpha)-sum(beta))
          }
          
          for(t in seq_along(data)[-(1:warmup)]){
            
            #### mean
            
            mu <- drift
            
            if(p>0){
              for(i in 1:p){
                mu <- mu + ar[i]*data[t-i]
              }
            }
            
            if(q>0){
              for(i in 1:q){
                mu <- mu + ma[i]*errors[t-i]
              }
            }
            
            if(kx>0){
              for(i in 1:kx){
                mu <- mu + level_exog[i]*X_level[t,i]
              }
            }
            
            errors[t] <- data[t] - mu
            
            #### variance
            
            h <- omega
            
            if(r>0){
              for(i in 1:r){
                h <- h + alpha[i]*errors[t-i]^2
              }
            }
            
            if(s>0){
              for(i in 1:s){
                h <- h + beta[i]*vars[t-i]
              }
            }
            
            if(kz>0){
              for(i in 1:kz){
                h <- h + var_exog[i]*X_var[t,i]
              }
            }
            
            vars[t] <- h
            
            #### derivative recursion
            
            new_d_e <- numeric(k)
            new_d_h <- numeric(k)
            
            idx <- 1
            
            #### drift
            if(length(params_raw$drift)>0){
              
              new_d_e[idx] <- -1
              
              if(q>0){
                for(j in 1:q){
                  new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                }
              }
              
              idx <- idx+1
            }
            
            #### AR
            if(p>0){
              for(i in 1:p){
                
                new_d_e[idx] <- -data[t-i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### MA
            if(q>0){
              for(i in 1:q){
                
                new_d_e[idx] <- -errors[t-i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### level exog
            if(kx>0){
              for(i in 1:kx){
                
                new_d_e[idx] <- -X_level[t,i]
                
                if(q>0){
                  for(j in 1:q){
                    new_d_e[idx] <- new_d_e[idx] - ma[j]*d_e[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### omega
            new_d_h[idx] <- 1
            
            if(s>0){
              for(j in 1:s){
                new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
              }
            }
            
            idx <- idx+1
            
            #### alpha
            if(r>0){
              for(i in 1:r){
                
                new_d_h[idx] <- errors[t-i]^2
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### beta
            if(s>0){
              for(i in 1:s){
                
                new_d_h[idx] <- vars[t-i]
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### variance exog
            if(kz>0){
              for(i in 1:kz){
                
                new_d_h[idx] <- X_var[t,i]
                
                if(s>0){
                  for(j in 1:s){
                    new_d_h[idx] <- new_d_h[idx] + beta[j]*d_h[idx]
                  }
                }
                
                idx <- idx+1
              }
            }
            
            #### Student-t score weights
            
            z2 <- errors[t]^2 / vars[t]
            
            w1 <- (df + 1)/(df - 2 + z2)
            
            w2 <- 0.5*((df + 1)*z2/(df - 2 + z2) - 1)
            
            #### score update
            
            for(j in 1:k){
              
              score[j] <- score[j] +
                w1*(errors[t]/vars[t])*(-new_d_e[j]) +
                (w2/vars[t])*new_d_h[j]
              
            }
            
            #### df derivative
            
            term1 <- 0.5*(digamma((df+1)/2) - digamma(df/2))
            term2 <- -1/(2*(df-2))
            term3 <- -0.5*log(1 + z2/(df-2))
            term4 <- (df+1)*z2/(2*(df-2)*(df-2+z2))
            
            score[k] <- score[k] + term1 + term2 + term3 + term4
            
            d_e <- new_d_e
            d_h <- new_d_h
            
          }
          
          #### chain rule
          
          idx <- 1
          
          if(length(params_raw$drift)>0){
            idx <- idx+1
          }
          
          if(p>0){
            for(i in 1:p){
              score[idx] <- score[idx]*(1 - tanh(params_raw$ar[i])^2)
              idx <- idx+1
            }
          }
          
          if(q>0){
            for(i in 1:q){
              score[idx] <- score[idx]*(1 - tanh(params_raw$ma[i])^2)
              idx <- idx+1
            }
          }
          
          idx <- idx + kx
          
          score[idx] <- score[idx]*exp(params_raw$omega)
          idx <- idx+1
          
          if(r+s>0){
            
            tmp <- exp(c(params_raw$alpha, params_raw$beta))
            S <- 1 + sum(tmp)
            
            soft <- tmp / S
            
            score_ab <- score[idx:(idx+r+s-1)]
            
            new_grad <- numeric(r+s)
            
            for(i in 1:(r+s)){
              for(j in 1:(r+s)){
                
                if(i==j){
                  d <- soft[i]*(1-soft[j])
                } else {
                  d <- -soft[i]*soft[j]
                }
                
                new_grad[i] <- new_grad[i] + score_ab[j]*d
                
              }
            }
            
            score[idx:(idx+r+s-1)] <- new_grad
          }
          
          #### df chain rule
          
          score[k] <- score[k]*exp(params_raw$df)
          
          return(score)
          
        }
      }
      
      
    }
    
    line_search <- function(params_old, gradient_old, ll_old, d, specs) {
      
      # Internal settings
      alpha0 <- 1
      alpha_max <- 64
      expansion <- 2
      
      max_bracket <- 20
      max_zoom <- 40
      zoom_tol <- 1e-12
      
      c1 <- specs$c1
      c2 <- specs$c2
      
      # Validate Wolfe constants
      if(!is.finite(c1) || !is.finite(c2) ||
         c1 <= 0 || c1 >= c2 || c2 >= 1) {
        stop("Require 0 < c1 < c2 < 1")
      }
      
      # We internally minimize -log-likelihood
      derphi0 <- -as.numeric(crossprod(gradient_old, d))
      
      # Direction must be an ascent direction for log-likelihood
      if(!is.finite(derphi0) || derphi0 >= 0) {
        return(list(success = FALSE))
      }
      
      # Evaluate candidate
      evaluate <- function(alpha) {
        
        params <- params_old + alpha * d
        
        if(any(!is.finite(params))) {
          return(list(valid = FALSE))
        }
        
        tryCatch({
          
          ll <- log_likelihood(reparametrization(unpack(params)))
          
          if(length(ll) != 1 || !is.finite(ll)) {
            return(list(valid = FALSE))
          }
          
          grad <- gradient(params)
          
          if(any(!is.finite(grad))) {
            return(list(valid = FALSE))
          }
          
          derphi <- -as.numeric(crossprod(grad, d))
          
          if(!is.finite(derphi)) {
            return(list(valid = FALSE))
          }
          
          list(
            valid = TRUE,
            params = params,
            ll = ll,
            gradient = grad,
            phi = -ll,
            derphi = derphi
          )
          
        }, error = function(e) {
          list(valid = FALSE)
        })
      }
      
      # Zoom phase
      zoom <- function(alpha_lo, alpha_hi, eval_lo) {
        
        phi_lo <- eval_lo$phi
        
        for(j in 1:max_zoom) {
          
          # Stop if the interval is sufficiently small
          if(abs(alpha_hi - alpha_lo) <=
             zoom_tol * max(1, abs(alpha_lo), abs(alpha_hi))) {
            break
          }
          
          alpha_j <- (alpha_lo + alpha_hi) / 2
          
          eval_j <- evaluate(alpha_j)
          
          # Invalid point: shrink the upper boundary
          if(!eval_j$valid) {
            alpha_hi <- alpha_j
            next
          }
          
          # Armijo condition or insufficient decrease
          if(eval_j$phi > -ll_old + c1 * alpha_j * derphi0 ||
             eval_j$phi >= phi_lo) {
            
            alpha_hi <- alpha_j
            
          } else {
            
            # Strong Wolfe curvature condition
            if(abs(eval_j$derphi) <= -c2 * derphi0) {
              
              return(list(
                success = TRUE,
                alpha = alpha_j,
                params = eval_j$params,
                ll = eval_j$ll,
                gradient = eval_j$gradient
              ))
            }
            
            if(eval_j$derphi * (alpha_hi - alpha_lo) >= 0) {
              alpha_hi <- alpha_lo
            }
            
            alpha_lo <- alpha_j
            phi_lo <- eval_j$phi
            eval_lo <- eval_j
          }
        }
        
        list(success = FALSE)
      }
      
      # Initial point: alpha = 0
      eval_prev <- list(
        valid = TRUE,
        phi = -ll_old,
        derphi = derphi0
      )
      
      alpha_prev <- 0
      alpha <- alpha0
      
      # Bracketing phase
      for(i in 1:max_bracket) {
        
        eval_i <- evaluate(alpha)
        
        # Invalid candidate: enter Zoom
        if(!eval_i$valid) {
          return(zoom(alpha_prev, alpha, eval_prev))
        }
        
        # Armijo condition or lack of progress
        if(eval_i$phi > -ll_old + c1 * alpha * derphi0 ||
           (i > 1 && eval_i$phi >= eval_prev$phi)) {
          
          return(zoom(alpha_prev, alpha, eval_prev))
        }
        
        # Strong Wolfe curvature condition
        if(abs(eval_i$derphi) <= -c2 * derphi0) {
          
          return(list(
            success = TRUE,
            alpha = alpha,
            params = eval_i$params,
            ll = eval_i$ll,
            gradient = eval_i$gradient
          ))
        }
        
        # Derivative changed sign: enter Zoom
        if(eval_i$derphi >= 0) {
          return(zoom(alpha_prev, alpha, eval_prev))
        }
        
        alpha_prev <- alpha
        eval_prev <- eval_i
        
        if(alpha >= alpha_max) {
          break
        }
        
        alpha <- min(expansion * alpha, alpha_max)
      }
      
      list(success = FALSE)
    }
    
    likelihood_history <- numeric(specs$iterations)
    
    params_old <- params_vector
    gradient_old <- gradient(params_old) 
    E <- diag(length(params_old))
    B_old <- E
#   learning_rate <- specs$learning_rate
    ll_old <- log_likelihood(reparametrization(unpack(params_old)))
    
    for (iter in 1:specs$iterations) {
      
      d <- B_old %*% gradient_old
      
      if(!all(is.finite(d)) ||
         as.numeric(crossprod(gradient_old, d)) <= 0) {
        
        B_old <- E
        d <- gradient_old
      }
      
#      cat("Iteration:", iter, "\n")
#      cat("Gradient norm:", max(abs(gradient_old)), "\n")
#      cat("Direction norm:", max(abs(d)), "\n")
#      cat("Gradient-direction product:",
#          as.numeric(crossprod(gradient_old, d)), "\n")
#      cat("BFGS matrix condition:",
#          kappa(B_old), "\n")
      
      ls <- line_search(
        params_old = params_old,
        gradient_old = gradient_old,
        ll_old = ll_old,
        d = d,
        specs = specs
      )
      
      # Stop if no acceptable step was found
      if(!ls$success) {
        cat("Line search failed at iteration:", iter, "\n")
        cat("Initial gradient:\n")
        print(gradient_old)
        cat("Directional derivative:\n")
        print(as.numeric(crossprod(gradient_old, d)))
        break
      }
      
      # Accept line search result
      params_new <- ls$params
      gradient_new <- ls$gradient
      ll_new <- ls$ll
      
#      params_new <- params_old + learning_rate * d
#      gradient_new <- gradient(params_new)
      y <- gradient_old - gradient_new
      s <- params_new - params_old
      ys <- as.numeric(crossprod(y, s))
      if(is.finite(ys) && ys > 0) {
        rho <- 1 / ys
        B_new <- (E - rho * s %*% t(y)) %*% B_old %*% (E - rho * y %*% t(s)) + rho * s %*% t(s)
        B_new <- (B_new + t(B_new)) / 2
      } else {
        B_new <- B_old
      }
#      ll_new <- log_likelihood(reparametrization(unpack(params_new)))
      ll_change <- abs(ll_new - ll_old) / (1 + abs(ll_old))
      grad_norm <- max(abs(gradient_new))
      
      if(any(!is.finite(params_new))) {
        cat("Parameters became non-finite\n")
        break
      }
      
      if(any(!is.finite(gradient_new)) || !is.finite(ll_new)) {
        cat("Gradient or log-likelihood became non-finite\n")
        break
      }
      
      if(all(abs(params_old - params_new) < specs$convergence, na.rm = TRUE)) {
        cat("Parameter convergence reached at iteration ", iter, "\n")
        params_old <- params_new
        break
      }
      
      if (ll_change < specs$convergence_ll) {
        cat("Log-likelihood convergence reached at iteration ", iter, "\n")
        params_old <- params_new
        break
      }
      
      if (grad_norm < specs$convergence_grad) {
        cat("Gradient convergence reached at iteration ", iter, "\n")
        params_old <- params_new
        break
      }
      
      params_old <- params_new
      ll_old <- log_likelihood(reparametrization(unpack(params_old)))
      gradient_old <- gradient_new
      B_old <- B_new
      likelihood_history[iter] <- ll_old
      #cat(log_likelihood(split(params_new, rep(names(idx), idx))), "\n")
      cat(params_new, "\n")
    }
    
    estimated_params <- unpack(params_old)
    estimated_params <- reparametrization(estimated_params)
    
    hessian <- function(params_vector) {
      
      H <- matrix(nrow = length(params_vector), ncol = length(params_vector))
      
      for (i in seq_along(params_vector)) {
        
        for (j in seq_along(params_vector)) {
          
          if (i == j) {
            tmp <- params_vector
            tmp <- unpack(tmp)
            tmp_plus <- params_vector
            tmp_minus <- params_vector
            tmp_plus[i] <- tmp_plus[i] + 1e-4
            tmp_plus <- unpack(tmp_plus)
            tmp_minus[i] <- tmp_minus[i] - 1e-4
            tmp_minus <- unpack(tmp_minus)
            H[i, j] <- (log_likelihood(reparametrization(tmp_plus))  - 2 * log_likelihood(reparametrization(tmp))  + log_likelihood(reparametrization(tmp_minus))) / ((1e-4)^2)
          }
          
          if (i != j) {
            tmp_plus_plus <- params_vector
            tmp_plus_plus[i] <- tmp_plus_plus[i] + 1e-4
            tmp_plus_plus[j] <- tmp_plus_plus[j] + 1e-4
            tmp_plus_plus <- unpack(tmp_plus_plus)
            tmp_plus_minus <- params_vector
            tmp_plus_minus[i] <- tmp_plus_minus[i] + 1e-4
            tmp_plus_minus[j] <- tmp_plus_minus[j] - 1e-4
            tmp_plus_minus <- unpack(tmp_plus_minus)
            tmp_minus_plus <- params_vector
            tmp_minus_plus[i] <- tmp_minus_plus[i] - 1e-4
            tmp_minus_plus[j] <- tmp_minus_plus[j] + 1e-4
            tmp_minus_plus <- unpack(tmp_minus_plus)
            tmp_minus_minus <- params_vector
            tmp_minus_minus[i] <- tmp_minus_minus[i] - 1e-4
            tmp_minus_minus[j] <- tmp_minus_minus[j] - 1e-4
            tmp_minus_minus <- unpack(tmp_minus_minus)
            H[i, j] <- (log_likelihood(reparametrization(tmp_plus_plus)) - log_likelihood(reparametrization(tmp_plus_minus)) - log_likelihood(reparametrization(tmp_minus_plus)) 
                        + log_likelihood(reparametrization(tmp_minus_minus))) / (4 * (1e-4)^2)
          }
        }
      }
      
      return(H)
    }
    
    jacobian <- function(params_vector, eps = 1e-5) {
      
      theta <- unlist(reparametrization(unpack(params_vector)))
      
      k <- length(params_vector)
      J <- matrix(0, k, k)
      
      for (j in seq_len(k)) {
        
        plus <- params_vector
        minus <- params_vector
        
        plus[j] <- plus[j] + eps
        minus[j] <- minus[j] - eps
        
        theta_plus <-
          unlist(reparametrization(unpack(plus)))
        
        theta_minus <-
          unlist(reparametrization(unpack(minus)))
        
        J[, j] <-
          (theta_plus - theta_minus) / (2 * eps)
      }
      
      return(J)
    }
    
    params_var <- tryCatch(
      jacobian(params_old) %*% solve(-hessian(params_old)) %*% t(jacobian(params_old)),
      error = function(e) {
        warning("Hessian is singular: covariance matrix unavailable")
        NULL
      }
    )
    
    LH <- log_likelihood(estimated_params)
  }
  
  return(list(estimated_params = estimated_params, params_var = params_var, likelihood_history = likelihood_history, specs = specs, log_likelihood = LH))
}
