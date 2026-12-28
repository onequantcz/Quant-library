# Multivariate DCC / aDCC estimator
# Joint likelihood for conditional correlation dynamics.
# Source functions are preserved from the supplied implementation.

DCC_estimator <- function(specs) {
  data <- as.matrix(specs$data)
  volatility <- as.matrix(specs$volatility)
  T <- nrow(data)
  N <- ncol(data)
  
  warmup <- max(
    length(specs$start_alpha),
    length(specs$start_beta),
    length(specs$start_gamma),
    1
  )
  
  if (warmup >= T) {
    stop("The maximum lag order must be smaller than the sample size.")
  }
  
  z <- data / volatility
  
  n_asym <- z
  n_asym[z >= 0] <- 0
  Nbar <- crossprod(n_asym) / T
  
  ridge <- if (is.null(specs$ridge)) 1e-8 else specs$ridge
  
  Qbar <- cov(z)
  Qbar <- (Qbar + t(Qbar)) / 2
  diag(Qbar) <- diag(Qbar) + ridge
  
  tryCatch(
    chol(Qbar),
    error = function(e) {
      stop("Qbar is not positive definite. Increase ridge.")
    }
  )
  
  #### aDCC positivity bound for vector gamma
  if (length(specs$start_gamma) > 0) {
    Q_eigen <- eigen(Qbar, symmetric = TRUE)
    
    if (any(!is.finite(Q_eigen$values)) || any(Q_eigen$values <= 0)) {
      stop("Qbar must be positive definite for the aDCC parametrization.")
    }
    
    Q_inv_sqrt <- Q_eigen$vectors %*%
      diag(1 / sqrt(Q_eigen$values), nrow = N) %*%
      t(Q_eigen$vectors)
    
    delta_matrix <- Q_inv_sqrt %*% Nbar %*% Q_inv_sqrt
    delta_matrix <- (delta_matrix + t(delta_matrix)) / 2
    
    delta <- max(eigen(
      delta_matrix,
      symmetric = TRUE,
      only.values = TRUE
    )$values)
    
    if (!is.finite(delta) || delta <= 0) {
      stop("The asymmetric component is not identified: delta must be positive.")
    }
  } else {
    delta <- NA_real_
  }
  
  if (specs$density == "norm") {
    params <- list(
      alpha = specs$start_alpha,
      beta = specs$start_beta,
      gamma = specs$start_gamma
    )
  }
  
  if (specs$density == "t") {
    params <- list(
      alpha = specs$start_alpha,
      beta = specs$start_beta,
      gamma = specs$start_gamma,
      df = specs$start_df
    )
  }
  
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
  
  reparametrization <- function(params) {
    params_re <- params
    
    k <- length(params$alpha)
    m <- length(params$beta)
    r <- length(params$gamma)
    asymmetric <- r > 0
    
    if (k + m + r > 0) {
      tmp <- exp(c(params$alpha, params$beta, params$gamma))
      tmp <- tmp / (1 + sum(tmp))
    } else {
      tmp <- numeric(0)
    }
    
    params_re$alpha <- if (k > 0) {
      tmp[seq_len(k)]
    } else {
      numeric(0)
    }
    
    params_re$beta <- if (m > 0) {
      tmp[k + seq_len(m)]
    } else {
      numeric(0)
    }
    
    if (asymmetric) {
      params_re$gamma <- tmp[k + m + seq_len(r)] / delta
    } else {
      params_re$gamma <- numeric(0)
    }
    
    if (specs$density == "t") {
      params_re$df <- 2 + exp(params$df)
    }
    
    return(params_re)
  }
  
  log_likelihood <- function(params) {
    alpha <- params$alpha
    beta <- params$beta
    
    gamma <- params$gamma
    
    nu <- if (specs$density == "t") params$df else NULL
    
    Q_const <- (1 - sum(alpha) - sum(beta)) * Qbar -
      sum(gamma) * Nbar
    
    if (is.null(tryCatch(chol(Q_const), error = function(e) NULL))) {
      return(-Inf)
    }
    
    #### Q recursion
    Q <- vector("list", T)
    
    for (i in seq_len(warmup)) {
      Q[[i]] <- Qbar
    }
    
    l <- numeric(T)
    
    for (i in seq_len(T)[-(1:warmup)]) {
      
      #### aDCC
      Qt <- (1 - sum(alpha) - sum(beta)) * Qbar -
        sum(gamma) * Nbar
      
      #### alpha
      for (j in seq_along(alpha)) {
        Qt <- Qt + alpha[j] * tcrossprod(z[i - j, ])
      }
      
      #### beta
      for (j in seq_along(beta)) {
        Qt <- Qt + beta[j] * Q[[i - j]]
      }
      
      #### gamma
      for (j in seq_along(gamma)) {
        Qt <- Qt + gamma[j] * tcrossprod(n_asym[i - j, ])
      }
      
      Qt <- (Qt + t(Qt)) / 2
      Q[[i]] <- Qt
      
      #### R_t
      d <- sqrt(diag(Qt))
      
      if (any(!is.finite(d)) || any(d <= 0)) {
        return(-Inf)
      }
      
      Rt <- Qt / outer(d, d)
      Rt <- (Rt + t(Rt)) / 2
      
      #### Cholesky
      U <- tryCatch(
        chol(Rt),
        error = function(e) NULL
      )
      
      if (is.null(U)) {
        return(-Inf)
      }
      
      #### Mahalanobis distance
      tmp <- forwardsolve(t(U), z[i, ])
      delta <- sum(tmp^2)
      
      #### log determinant
      log_det <- 2 * sum(log(diag(U)))
      log_vol <- sum(log(volatility[i, ]))
      
      #### density
      if (specs$density == "norm") {
        l[i] <- -1/2 * (
          N * log(2 * pi) +
            2 * log_vol +
            log_det +
            delta
        )
      }
      
      if (specs$density == "t") {
        l[i] <- lgamma((nu + N) / 2) -
          lgamma(nu / 2) -
          N / 2 * log((nu - 2) * pi) -
          log_vol -
          1/2 * log_det -
          ((nu + N) / 2) *
          log(1 + delta / (nu - 2))
      }
    }
    
    log_likelihood <- sum(l[-(1:warmup)])
    return(log_likelihood)
  }
  
  if (specs$gradient == "numeric") {
    gradient <- function(params_vector) {
      gradient <- params_vector
      
      for (i in seq_along(gradient)) {
        tmp_plus <- params_vector
        tmp_plus[i] <- params_vector[i] + specs$eps_gradient
        tmp_plus <- unpack(tmp_plus)
        
        tmp_minus <- params_vector
        tmp_minus[i] <- params_vector[i] - specs$eps_gradient
        tmp_minus <- unpack(tmp_minus)
        
        gradient[i] <- (
          log_likelihood(reparametrization(tmp_plus)) -
            log_likelihood(reparametrization(tmp_minus))
        ) / (2 * specs$eps_gradient)
      }
      
      return(gradient)
    }
  }
  
  if (specs$gradient == "analytic") {
    gradient <- function(params_vector) {
      params_raw <- unpack(params_vector)
      params <- reparametrization(params_raw)
      
      alpha <- params$alpha
      beta <- params$beta
      
      #### aDCC: empty gamma means standard DCC
      gamma <- params$gamma
      r <- length(gamma)
      asymmetric <- r > 0
      
      nu <- if (specs$density == "t") params$df else NULL
      
      #### reject invalid intercept before analytic recursion
      Q_const <- (1 - sum(alpha) - sum(beta)) * Qbar -
        sum(gamma) * Nbar
      
      if (is.null(tryCatch(chol(Q_const), error = function(e) NULL))) {
        stop("aDCC intercept is not positive definite for these parameters.")
      }
      
      p <- length(alpha)
      q <- length(beta)
      k <- length(params_vector)
      
      #### Q recursion
      Q <- vector("list", T)
      
      for (i in seq_len(warmup)) {
        Q[[i]] <- Qbar
      }
      
      quad <- numeric(T)
      
      for (i in seq_len(T)[-(1:warmup)]) {
        
        #### asymmetric intercept correction
        Qt <- (1 - sum(alpha) - sum(beta)) * Qbar -
          sum(gamma) * Nbar
        
        for (j in seq_len(p)) {
          Qt <- Qt + alpha[j] * tcrossprod(z[i - j, ])
        }
        
        for (j in seq_len(q)) {
          Qt <- Qt + beta[j] * Q[[i - j]]
        }
        
        #### asymmetric response to lagged negative shocks
        for (j in seq_len(r)) {
          Qt <- Qt + gamma[j] * tcrossprod(n_asym[i - j, ])
        }
        
        Qt <- (Qt + t(Qt)) / 2
        Q[[i]] <- Qt
        
        #### R_t
        d <- sqrt(diag(Qt))
        Rt <- Qt / outer(d, d)
        Rt <- (Rt + t(Rt)) / 2
        
        U <- chol(Rt)
        tmp <- forwardsolve(t(U), z[i, ])
        quad[i] <- sum(tmp^2)
      }
      
      #### natural parameter scores
      score_ab <- numeric(p + q)
      score_gamma <- numeric(r)
      score_df <- 0
      
      #### derivative states
      adj_future <- vector("list", q)
      
      if (q > 0) {
        for (j in seq_len(q)) {
          adj_future[[j]] <- matrix(0, N, N)
        }
      }
      
      #### reverse recursion
      for (i in rev(seq_len(T)[-(1:warmup)])) {
        Qt <- Q[[i]]
        q_diag <- diag(Qt)
        
        Rt <- Qt / outer(sqrt(q_diag), sqrt(q_diag))
        Rt <- (Rt + t(Rt)) / 2
        
        U <- chol(Rt)
        Rinv <- chol2inv(U)
        v <- as.numeric(Rinv %*% z[i, ])
        delta <- quad[i]
        
        #### derivative with respect to R
        if (specs$density == "norm") {
          G_R <- 1/2 * (
            tcrossprod(v) - Rinv
          )
        }
        
        if (specs$density == "t") {
          G_R <- -1/2 * Rinv +
            ((nu + N) / (2 * (nu - 2 + delta))) *
            tcrossprod(v)
        }
        
        #### derivative with respect to Q
        A <- diag(
          1 / sqrt(q_diag),
          nrow = N,
          ncol = N
        )
        
        G_Q <- A %*% G_R %*% A -
          diag(
            rowSums(G_R * Rt) / q_diag,
            nrow = N
          )
        
        G_Q <- (G_Q + t(G_Q)) / 2
        
        #### adjoint recursion
        adj <- G_Q
        
        if (q > 0) {
          for (j in seq_len(q)) {
            adj <- adj + beta[j] * adj_future[[j]]
          }
        }
        
        #### alpha score
        if (p > 0) {
          for (j in seq_len(p)) {
            Z_lag <- tcrossprod(z[i - j, ])
            
            score_ab[j] <- score_ab[j] +
              sum(adj * (Z_lag - Qbar))
          }
        }
        
        #### beta score
        if (q > 0) {
          for (j in seq_len(q)) {
            Q_lag <- Q[[i - j]]
            
            score_ab[p + j] <- score_ab[p + j] +
              sum(adj * (Q_lag - Qbar))
          }
        }
        
        #### score with respect to gamma
        if (asymmetric) {
          for (j in seq_len(r)) {
            N_lag <- tcrossprod(n_asym[i - j, ])
            
            score_gamma[j] <- score_gamma[j] +
              sum(adj * (N_lag - Nbar))
          }
        }
        
        #### degrees of freedom score
        if (specs$density == "t") {
          term1 <- 1/2 * (
            digamma((nu + N) / 2) -
              digamma(nu / 2)
          )
          
          term2 <- -N / (2 * (nu - 2))
          
          term3 <- -1/2 * log(
            1 + delta / (nu - 2)
          )
          
          term4 <- (nu + N) * delta /
            (2 * (nu - 2) * (nu - 2 + delta))
          
          score_df <- score_df +
            term1 + term2 + term3 + term4
        }
        
        #### move adjoint backwards
        if (q > 0) {
          if (q > 1) {
            for (j in seq.int(q, 2)) {
              adj_future[[j]] <- adj_future[[j - 1]]
            }
          }
          
          adj_future[[1]] <- adj
        }
      }
      
      #### chain rule: softmax(alpha, beta, delta * gamma)
      asymmetric <- length(params_raw$gamma) > 0
      raw_persistence <- c(params_raw$alpha, params_raw$beta)
      
      if (asymmetric) {
        raw_persistence <- c(raw_persistence, params_raw$gamma)
      }
      
      m_total <- length(raw_persistence)
      new_grad <- numeric(m_total)
      
      if (m_total > 0) {
        tmp <- exp(raw_persistence)
        soft <- tmp / (1 + sum(tmp))
        
        score_transformed <- score_ab
        
        if (asymmetric) {
          score_transformed <- c(score_ab, score_gamma / delta)
        }
        
        for (i in seq_len(m_total)) {
          for (j in seq_len(m_total)) {
            if (i == j) {
              d <- soft[i] * (1 - soft[j])
            } else {
              d <- -soft[i] * soft[j]
            }
            
            new_grad[i] <- new_grad[i] + score_transformed[j] * d
          }
        }
      }
      
      score <- numeric(k)
      
      if (m_total > 0) {
        score[seq_len(m_total)] <- new_grad
      }
      
      #### df chain rule; position follows the optional gamma block
      if (specs$density == "t") {
        df_pos <- p + q + r + 1L
        score[df_pos] <- score_df * exp(params_raw$df)
      }
      
      return(score)
    }
  }
  
  if (specs$method == "GD") {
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
      
      #### avoid masking base::sign()
      same_sign <- base::sign(gradient_old) == base::sign(gradient_new)
      same_sign[!is.finite(same_sign)] <- FALSE
      
      learning_rate[same_sign] <- pmin(
        learning_rate[same_sign] * eta_plus, 1
      )
      
      learning_rate[!same_sign] <- pmin(
        learning_rate[!same_sign] * eta_minus, 1
      )
      
      gradient_old <- gradient_new
      v_old <- v
      
      ll_old <- log_likelihood(
        reparametrization(unpack(params_old))
      )
      
      ll_new <- log_likelihood(
        reparametrization(unpack(params_new))
      )
      
      ll_change <- abs(ll_new - ll_old) /
        (1 + abs(ll_old))
      
      if (any(!is.finite(params_new))) {
        cat("Parameters became non-finite\n")
        break
      }
      
      if (all(abs(params_old - params_new) < specs$convergence, na.rm = TRUE)) {
        cat(
          "Parameter convergence reached at iteration ",
          iter, "\n"
        )
        
        params_old <- params_new
        break
      }
      
      if (ll_change < specs$convergence_ll) {
        cat(
          "Log-likelihood convergence reached at iteration ",
          iter, "\n"
        )
        
        params_old <- params_new
        break
      }
      
      params_old <- params_new
      
      likelihood_history[iter] <- log_likelihood(
        reparametrization(unpack(params_old))
      )
      
      cat(params_new, "\n")
    }
    
    estimated_params <- unpack(params_old)
    estimated_params <- reparametrization(estimated_params)
    
    hessian <- function(params_vector) {
      H <- matrix(
        nrow = length(params_vector),
        ncol = length(params_vector)
      )
      
      for (i in seq_along(params_vector)) {
        for (j in seq_along(params_vector)) {
          if (i == j) {
            tmp <- params_vector
            tmp <- unpack(tmp)
            
            tmp_plus <- params_vector
            tmp_minus <- params_vector
            
            tmp_plus[i] <- tmp_plus[i] + specs$eps_hessian
            tmp_plus <- unpack(tmp_plus)
            
            tmp_minus[i] <- tmp_minus[i] - specs$eps_hessian
            tmp_minus <- unpack(tmp_minus)
            
            H[i, j] <- (
              log_likelihood(reparametrization(tmp_plus)) -
                2 * log_likelihood(reparametrization(tmp)) +
                log_likelihood(reparametrization(tmp_minus))
            ) / (specs$eps_hessian^2)
          }
          
          if (i != j) {
            tmp_plus_plus <- params_vector
            tmp_plus_plus[i] <- tmp_plus_plus[i] + specs$eps_hessian
            tmp_plus_plus[j] <- tmp_plus_plus[j] + specs$eps_hessian
            tmp_plus_plus <- unpack(tmp_plus_plus)
            
            tmp_plus_minus <- params_vector
            tmp_plus_minus[i] <- tmp_plus_minus[i] + specs$eps_hessian
            tmp_plus_minus[j] <- tmp_plus_minus[j] - specs$eps_hessian
            tmp_plus_minus <- unpack(tmp_plus_minus)
            
            tmp_minus_plus <- params_vector
            tmp_minus_plus[i] <- tmp_minus_plus[i] - specs$eps_hessian
            tmp_minus_plus[j] <- tmp_minus_plus[j] + specs$eps_hessian
            tmp_minus_plus <- unpack(tmp_minus_plus)
            
            tmp_minus_minus <- params_vector
            tmp_minus_minus[i] <- tmp_minus_minus[i] - specs$eps_hessian
            tmp_minus_minus[j] <- tmp_minus_minus[j] - specs$eps_hessian
            tmp_minus_minus <- unpack(tmp_minus_minus)
            
            H[i, j] <- (
              log_likelihood(reparametrization(tmp_plus_plus)) -
                log_likelihood(reparametrization(tmp_plus_minus)) -
                log_likelihood(reparametrization(tmp_minus_plus)) +
                log_likelihood(reparametrization(tmp_minus_minus))
            ) / (4 * specs$eps_hessian^2)
          }
        }
      }
      
      return(H)
    }
    
    jacobian <- function(params_vector, eps = specs$eps_gradient) {
      theta <- unlist(
        reparametrization(unpack(params_vector))
      )
      
      k <- length(params_vector)
      J <- matrix(0, k, k)
      
      for (j in seq_len(k)) {
        plus <- params_vector
        minus <- params_vector
        
        plus[j] <- plus[j] + eps
        minus[j] <- minus[j] - eps
        
        theta_plus <- unlist(
          reparametrization(unpack(plus))
        )
        
        theta_minus <- unlist(
          reparametrization(unpack(minus))
        )
        
        J[, j] <- (
          theta_plus - theta_minus
        ) / (2 * eps)
      }
      
      return(J)
    }
    
    params_var <- tryCatch(
      jacobian(params_old) %*%
        solve(-hessian(params_old)) %*%
        t(jacobian(params_old)),
      error = function(e) {
        warning("Hessian is singular: covariance matrix unavailable")
        NULL
      }
    )
    
    LH <- log_likelihood(estimated_params)
  }
  
  if (specs$method == "BFGS") {
    line_search <- function(params_old, gradient_old, ll_old, d, specs) {
      alpha0 <- 1
      alpha_max <- 64
      expansion <- 2
      max_bracket <- 20
      max_zoom <- 40
      zoom_tol <- 1e-12
      
      c1 <- specs$c1
      c2 <- specs$c2
      
      if (!is.finite(c1) || !is.finite(c2) ||
          c1 <= 0 || c1 >= c2 || c2 >= 1) {
        stop("Require 0 < c1 < c2 < 1")
      }
      
      #### minimize negative log-likelihood
      derphi0 <- -as.numeric(crossprod(gradient_old, d))
      
      if (!is.finite(derphi0) || derphi0 >= 0) {
        return(list(success = FALSE))
      }
      
      #### evaluate candidate
      evaluate <- function(alpha) {
        params <- params_old + alpha * d
        
        if (any(!is.finite(params))) {
          return(list(valid = FALSE))
        }
        
        tryCatch({
          ll <- log_likelihood(
            reparametrization(unpack(params))
          )
          
          if (length(ll) != 1 || !is.finite(ll)) {
            return(list(valid = FALSE))
          }
          
          grad <- gradient(params)
          
          if (any(!is.finite(grad))) {
            return(list(valid = FALSE))
          }
          
          derphi <- -as.numeric(crossprod(grad, d))
          
          if (!is.finite(derphi)) {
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
      
      #### zoom
      zoom <- function(alpha_lo, alpha_hi, eval_lo) {
        phi_lo <- eval_lo$phi
        
        for (j in 1:max_zoom) {
          if (abs(alpha_hi - alpha_lo) <=
              zoom_tol * max(1, abs(alpha_lo), abs(alpha_hi))) {
            break
          }
          
          alpha_j <- (alpha_lo + alpha_hi) / 2
          eval_j <- evaluate(alpha_j)
          
          if (!eval_j$valid) {
            alpha_hi <- alpha_j
            next
          }
          
          if (eval_j$phi > -ll_old + c1 * alpha_j * derphi0 ||
              eval_j$phi >= phi_lo) {
            alpha_hi <- alpha_j
          } else {
            if (abs(eval_j$derphi) <= -c2 * derphi0) {
              return(list(
                success = TRUE,
                params = eval_j$params,
                ll = eval_j$ll,
                gradient = eval_j$gradient
              ))
            }
            
            if (eval_j$derphi * (alpha_hi - alpha_lo) >= 0) {
              alpha_hi <- alpha_lo
            }
            
            alpha_lo <- alpha_j
            phi_lo <- eval_j$phi
            eval_lo <- eval_j
          }
        }
        
        return(list(success = FALSE))
      }
      
      #### initial point
      eval_prev <- list(
        valid = TRUE,
        phi = -ll_old,
        derphi = derphi0
      )
      
      alpha_prev <- 0
      alpha <- alpha0
      
      #### bracketing
      for (i in 1:max_bracket) {
        eval_i <- evaluate(alpha)
        
        if (!eval_i$valid) {
          return(zoom(alpha_prev, alpha, eval_prev))
        }
        
        if (eval_i$phi > -ll_old + c1 * alpha * derphi0 ||
            (i > 1 && eval_i$phi >= eval_prev$phi)) {
          return(zoom(alpha_prev, alpha, eval_prev))
        }
        
        if (abs(eval_i$derphi) <= -c2 * derphi0) {
          return(list(
            success = TRUE,
            params = eval_i$params,
            ll = eval_i$ll,
            gradient = eval_i$gradient
          ))
        }
        
        if (eval_i$derphi >= 0) {
          return(zoom(alpha_prev, alpha, eval_prev))
        }
        
        alpha_prev <- alpha
        eval_prev <- eval_i
        
        if (alpha >= alpha_max) {
          break
        }
        
        alpha <- min(expansion * alpha, alpha_max)
      }
      
      return(list(success = FALSE))
    }
    
    likelihood_history <- numeric(specs$iterations)
    params_old <- params_vector
    gradient_old <- gradient(params_old)
    
    E <- diag(length(params_old))
    B_old <- E
    
    ll_old <- log_likelihood(
      reparametrization(unpack(params_old))
    )
    
    for (iter in 1:specs$iterations) {
      d <- B_old %*% gradient_old
      
      if (!all(is.finite(d)) ||
          as.numeric(crossprod(gradient_old, d)) <= 0) {
        B_old <- E
        d <- gradient_old
      }
      
      ls <- line_search(
        params_old = params_old,
        gradient_old = gradient_old,
        ll_old = ll_old,
        d = d,
        specs = specs
      )
      
      if (!ls$success) {
        cat("Line search failed at iteration:", iter, "\n")
        cat("Initial gradient:\n")
        print(gradient_old)
        cat("Directional derivative:\n")
        print(as.numeric(crossprod(gradient_old, d)))
        break
      }
      
      #### accept line search result
      params_new <- ls$params
      gradient_new <- ls$gradient
      ll_new <- ls$ll
      
      #### BFGS update
      y <- gradient_old - gradient_new
      s <- params_new - params_old
      ys <- as.numeric(crossprod(y, s))
      
      if (is.finite(ys) && ys > 0) {
        rho <- 1 / ys
        
        B_new <- (
          E - rho * s %*% t(y)
        ) %*% B_old %*% (
          E - rho * y %*% t(s)
        ) + rho * s %*% t(s)
        
        B_new <- (B_new + t(B_new)) / 2
      } else {
        B_new <- B_old
      }
      
      ll_change <- abs(ll_new - ll_old) /
        (1 + abs(ll_old))
      
      grad_norm <- max(abs(gradient_new))
      
      if (any(!is.finite(params_new))) {
        cat("Parameters became non-finite\n")
        break
      }
      
      if (any(!is.finite(gradient_new)) || !is.finite(ll_new)) {
        cat("Gradient or log-likelihood became non-finite\n")
        break
      }
      
      if (all(abs(params_old - params_new) < specs$convergence, na.rm = TRUE)) {
        cat(
          "Parameter convergence reached at iteration ",
          iter, "\n"
        )
        
        params_old <- params_new
        break
      }
      
      if (ll_change < specs$convergence_ll) {
        cat(
          "Log-likelihood convergence reached at iteration ",
          iter, "\n"
        )
        
        params_old <- params_new
        break
      }
      
      if (grad_norm < specs$convergence_grad) {
        cat(
          "Gradient convergence reached at iteration ",
          iter, "\n"
        )
        
        params_old <- params_new
        break
      }
      
      params_old <- params_new
      
      ll_old <- log_likelihood(
        reparametrization(unpack(params_old))
      )
      
      gradient_old <- gradient_new
      B_old <- B_new
      
      likelihood_history[iter] <- ll_old
      cat(params_new, "\n")
    }
    
    estimated_params <- unpack(params_old)
    estimated_params <- reparametrization(estimated_params)
    
    hessian <- function(params_vector) {
      H <- matrix(
        nrow = length(params_vector),
        ncol = length(params_vector)
      )
      
      for (i in seq_along(params_vector)) {
        for (j in seq_along(params_vector)) {
          if (i == j) {
            tmp <- params_vector
            tmp <- unpack(tmp)
            
            tmp_plus <- params_vector
            tmp_minus <- params_vector
            
            tmp_plus[i] <- tmp_plus[i] + specs$eps_hessian
            tmp_plus <- unpack(tmp_plus)
            
            tmp_minus[i] <- tmp_minus[i] - specs$eps_hessian
            tmp_minus <- unpack(tmp_minus)
            
            H[i, j] <- (
              log_likelihood(reparametrization(tmp_plus)) -
                2 * log_likelihood(reparametrization(tmp)) +
                log_likelihood(reparametrization(tmp_minus))
            ) / (specs$eps_hessian^2)
          }
          
          if (i != j) {
            tmp_plus_plus <- params_vector
            tmp_plus_plus[i] <- tmp_plus_plus[i] + specs$eps_hessian
            tmp_plus_plus[j] <- tmp_plus_plus[j] + specs$eps_hessian
            tmp_plus_plus <- unpack(tmp_plus_plus)
            
            tmp_plus_minus <- params_vector
            tmp_plus_minus[i] <- tmp_plus_minus[i] + specs$eps_hessian
            tmp_plus_minus[j] <- tmp_plus_minus[j] - specs$eps_hessian
            tmp_plus_minus <- unpack(tmp_plus_minus)
            
            tmp_minus_plus <- params_vector
            tmp_minus_plus[i] <- tmp_minus_plus[i] - specs$eps_hessian
            tmp_minus_plus[j] <- tmp_minus_plus[j] + specs$eps_hessian
            tmp_minus_plus <- unpack(tmp_minus_plus)
            
            tmp_minus_minus <- params_vector
            tmp_minus_minus[i] <- tmp_minus_minus[i] - specs$eps_hessian
            tmp_minus_minus[j] <- tmp_minus_minus[j] - specs$eps_hessian
            tmp_minus_minus <- unpack(tmp_minus_minus)
            
            H[i, j] <- (
              log_likelihood(reparametrization(tmp_plus_plus)) -
                log_likelihood(reparametrization(tmp_plus_minus)) -
                log_likelihood(reparametrization(tmp_minus_plus)) +
                log_likelihood(reparametrization(tmp_minus_minus))
            ) / (4 * specs$eps_hessian^2)
          }
        }
      }
      
      return(H)
    }
    
    jacobian <- function(params_vector, eps = specs$eps_gradient) {
      theta <- unlist(
        reparametrization(unpack(params_vector))
      )
      
      k <- length(params_vector)
      J <- matrix(0, k, k)
      
      for (j in seq_len(k)) {
        plus <- params_vector
        minus <- params_vector
        
        plus[j] <- plus[j] + eps
        minus[j] <- minus[j] - eps
        
        theta_plus <- unlist(
          reparametrization(unpack(plus))
        )
        
        theta_minus <- unlist(
          reparametrization(unpack(minus))
        )
        
        J[, j] <- (
          theta_plus - theta_minus
        ) / (2 * eps)
      }
      
      return(J)
    }
    
    params_var <- tryCatch(
      jacobian(params_old) %*%
        solve(-hessian(params_old)) %*%
        t(jacobian(params_old)),
      error = function(e) {
        warning("Hessian is singular: covariance matrix unavailable")
        NULL
      }
    )
    
    LH <- log_likelihood(estimated_params)
  }
  
  alpha <- estimated_params$alpha
  beta <- estimated_params$beta
  
  gamma <- estimated_params$gamma
  
  Q <- vector("list", T)
  R_t <- vector("list", T)
  H_t <- vector("list", T)
  
  for (i in seq_len(warmup)) {
    Q[[i]] <- Qbar
    d <- sqrt(diag(Qbar))
    R_t[[i]] <- Qbar / outer(d, d)
    
    D <- diag(volatility[i, ])
    H_t[[i]] <- D %*% R_t[[i]] %*% D
  }
  
  for (i in seq_len(T)[-(1:warmup)]) {
    Qt <- (1 - sum(alpha) - sum(beta)) * Qbar -
      sum(gamma) * Nbar
    
    for (j in seq_along(alpha)) {
      Qt <- Qt + alpha[j] * tcrossprod(z[i - j, ])
    }
    
    for (j in seq_along(beta)) {
      Qt <- Qt + beta[j] * Q[[i - j]]
    }
    
    for (j in seq_along(gamma)) {
      Qt <- Qt + gamma[j] * tcrossprod(n_asym[i - j, ])
    }
    
    Qt <- (Qt + t(Qt)) / 2
    Q[[i]] <- Qt
    
    d <- sqrt(diag(Qt))
    R_t[[i]] <- Qt / outer(d, d)
    
    D <- diag(volatility[i, ])
    H_t[[i]] <- D %*% R_t[[i]] %*% D
  }
  
  return(list(
    estimated_params = estimated_params,
    params_var = params_var,
    likelihood_history = likelihood_history,
    specs = specs,
    log_likelihood = LH,
    R_t = R_t,
    H_t = H_t,
    Nbar = Nbar
  ))
}
