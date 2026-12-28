# Monte Carlo forecasts and sign-dependent volatility impulse responses.

source("scripts/load_engine.R")
models <- readRDS("case_study/shell_gri/results/marginal_models.rds")

shell_model <- models$shell_full
gri_model <- models$gri_full

shell_forecast <- predict_GARCH_MC(shell_model, h = 30, alpha = 0.05, M = 5000)
gri_forecast <- predict_GARCH_MC(gri_model, h = 30, alpha = 0.05, M = 5000)

shell_irf_positive <- IRF_GARCH(shell_model, h = 200, shock = 2, M = 5000)
shell_irf_negative <- IRF_GARCH(shell_model, h = 200, shock = -2, M = 5000)
gri_irf_positive <- IRF_GARCH(gri_model, h = 200, shock = 2, M = 5000)
gri_irf_negative <- IRF_GARCH(gri_model, h = 200, shock = -2, M = 5000)

irf_summary <- data.frame(
  series = c("Shell", "Shell", "GRI", "GRI"),
  shock = c("+2 sigma", "-2 sigma", "+2 sigma", "-2 sigma"),
  first_variance_response = c(shell_irf_positive$vars[1],
                              shell_irf_negative$vars[1],
                              gri_irf_positive$vars[1],
                              gri_irf_negative$vars[1]),
  half_life = c(shell_irf_positive$half_life,
                shell_irf_negative$half_life,
                gri_irf_positive$half_life,
                gri_irf_negative$half_life)
)
utils::write.csv(irf_summary,
                 "case_study/shell_gri/results/irf_summary.csv",
                 row.names = FALSE)
saveRDS(list(shell = shell_forecast, gri = gri_forecast,
             irf = list(shell_positive = shell_irf_positive,
                        shell_negative = shell_irf_negative,
                        gri_positive = gri_irf_positive,
                        gri_negative = gri_irf_negative)),
        "case_study/shell_gri/results/forecast_irf.rds")

message("Forecasts and impulse responses saved.")
