# Estimate the univariate models used in the Shell-GRI coursework.
# Shell: ARMA(0,0)-GJR-GARCH(2,2) versus constant-variance null.
# GRI:   ARMA(1,1)-GJR-GARCH(2,2) versus ARMA(1,1)-constant-variance null.

source("scripts/load_engine.R")

make_case_specs <- function(y, ar_order, ma_order, dynamic_variance,
                            method = "BFGS", gradient = "numeric",
                            iterations = 2000) {
  # Randomized natural-scale starts for multi-start likelihood optimization.
  if (dynamic_variance) {
    alpha <- c(0.04, 0.03) * runif(2, 0.65, 1.35)
    beta <- c(0.62, 0.18) * runif(2, 0.80, 1.20)
    gjr <- c(0.03, 0.02) * runif(2, 0.65, 1.35)
    persistence <- sum(alpha) + sum(beta) + 0.5 * sum(gjr)
    if (persistence >= 0.97) {
      alpha <- alpha * 0.97 / persistence
      beta <- beta * 0.97 / persistence
      gjr <- gjr * 0.97 / persistence
    }
  } else {
    alpha <- beta <- gjr <- numeric(0)
  }

  natural <- list(
    data = as.numeric(y),
    drift = mean(y),
    start_ar = if (ar_order > 0) runif(ar_order, -0.20, 0.20) else numeric(0),
    start_ma = if (ma_order > 0) runif(ma_order, -0.20, 0.20) else numeric(0),
    level_exog = matrix(numeric(0), nrow = 0, ncol = 0),
    start_level_exog = numeric(0),
    omega = max(var(y) * runif(1, 0.02, 0.10), 1e-10),
    start_alpha = alpha,
    start_beta = beta,
    var_exog = matrix(numeric(0), nrow = 0, ncol = 0),
    start_var_exog = numeric(0),
    start_df = runif(1, 6, 12),
    start_GJR = gjr,
    fracdiff = FALSE,
    d = 0.4,
    density = "t",
    method = method,
    gradient = gradient,
    learning_rate = 1e-4,
    convergence = 1e-5,
    convergence_ll = 1e-7,
    convergence_grad = 1e-5,
    iterations = iterations,
    inert = 0.85,
    eta_plus = 1.02,
    eta_minus = 0.5,
    eps = 1e-4,
    mean_last = 60,
    c1 = 1e-4,
    c2 = 0.9,
    eps_gradient = 1e-5,
    eps_hessian = 1e-4
  )
  inverse_reparametrization(natural, model = "GARCH")
}

make_multistart <- function(y, ar_order, ma_order, dynamic_variance,
                            n_starts = 6, seed = 2026, iterations = 2000) {
  set.seed(seed)
  lapply(seq_len(n_starts), function(i) {
    make_case_specs(
      y, ar_order, ma_order, dynamic_variance,
      iterations = iterations
    )
  })
}

input <- utils::read.csv(
  "case_study/shell_gri/data/processed/shell_gri_aligned.csv"
)
shell <- na.omit(input$shell_log_return)
gri <- na.omit(input$gri_log_difference)

# The source series were aligned before differencing, so lengths must match.
stopifnot(length(shell) == length(gri))

# Shell: compare constant variance against GJR-GARCH(2,2).
shell_null_search <- multistart(
  make_multistart(shell, 0, 0, FALSE, seed = 1001), k = 1
)
shell_full_search <- multistart(
  make_multistart(shell, 0, 0, TRUE, seed = 1002), k = 1
)

# GRI: retain ARMA(1,1) dynamics in both nested specifications.
gri_null_search <- multistart(
  make_multistart(gri, 1, 1, FALSE, seed = 2001), k = 1
)
gri_full_search <- multistart(
  make_multistart(gri, 1, 1, TRUE, seed = 2002), k = 1
)

models <- list(
  shell_null = shell_null_search[[1]]$model,
  shell_full = shell_full_search[[1]]$model,
  gri_null = gri_null_search[[1]]$model,
  gri_full = gri_full_search[[1]]$model
)

print(LR_test(models$shell_full, models$shell_null))
print(LR_test(models$gri_full, models$gri_null))
print(summary_GARCH(models$shell_full))
print(summary_GARCH(models$gri_full))

utils::write.csv(
  as.data.frame(summary_GARCH(models$shell_full)$coefficients),
  "case_study/shell_gri/results/shell_coefficients.csv",
  row.names = FALSE
)
utils::write.csv(
  as.data.frame(summary_GARCH(models$gri_full)$coefficients),
  "case_study/shell_gri/results/gri_coefficients.csv",
  row.names = FALSE
)
saveRDS(models, "case_study/shell_gri/results/marginal_models.rds")

message("Marginal GARCH models estimated and saved.")
