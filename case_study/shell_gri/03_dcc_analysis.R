# Two-step dependence analysis: standardized marginal innovations -> DCC/aDCC.

source("scripts/load_engine.R")
models <- readRDS("case_study/shell_gri/results/marginal_models.rds")

fit_shell <- fit(models$shell_full)$fitted
fit_gri <- fit(models$gri_full)$fitted

errors <- cbind(Shell = fit_shell$errors, GRI = fit_gri$errors)
volatility <- cbind(Shell = sqrt(fit_shell$vars), GRI = sqrt(fit_gri$vars))
keep <- complete.cases(errors, volatility) & rowSums(!is.finite(errors)) == 0 &
  rowSums(!is.finite(volatility)) == 0
errors <- errors[keep, , drop = FALSE]
volatility <- volatility[keep, , drop = FALSE]

make_dcc_specs <- function(errors, volatility, asymmetric = FALSE) {
  natural <- list(
    data = errors,
    volatility = volatility,
    start_alpha = c(0.04),
    start_beta = c(0.90),
    start_gamma = if (asymmetric) c(0.02) else numeric(0),
    start_df = 8,
    density = "t",
    method = "BFGS",
    gradient = "analytic",
    learning_rate = 1e-4,
    convergence = 1e-7,
    convergence_ll = 1e-9,
    convergence_grad = 1e-6,
    iterations = 5000,
    inert = 0.85,
    eta_plus = 1.02,
    eta_minus = 0.5,
    c1 = 1e-4,
    c2 = 0.9,
    eps_gradient = 1e-5,
    eps_hessian = 1e-4,
    ridge = 1e-8
  )
  inverse_reparametrization(natural, model = "DCC")
}

model_dcc <- DCC_estimator(make_dcc_specs(errors, volatility, asymmetric = FALSE))
model_adcc <- DCC_estimator(make_dcc_specs(errors, volatility, asymmetric = TRUE))

print(summary_DCC(model_dcc))
print(summary_DCC(model_adcc))
print(LR_test_DCC(model_adcc, model_dcc))

fitted_dcc <- fit_DCC(model_dcc)$fitted
forecast_dcc <- predict_DCC_MC(
  model_dcc,
  models = list(models$shell_full, models$gri_full),
  h = 30,
  M = 1000
)

correlation <- as.numeric(fitted_dcc$R_t[1, 2, ])
utils::write.csv(data.frame(t = seq_along(correlation),
                            conditional_correlation = correlation),
                 "case_study/shell_gri/results/dcc_correlation.csv",
                 row.names = FALSE)
saveRDS(list(dcc = model_dcc, adcc = model_adcc,
             forecast = forecast_dcc),
        "case_study/shell_gri/results/dcc_models.rds")
