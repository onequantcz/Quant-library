# Reproducibility checklist

For each fitted model, save:

1. The raw data source, retrieval date and transformation rules.
2. The exact `specs` list passed to the estimator, including optimizer and gradient settings.
3. The random seed used in multistart and Monte Carlo simulation.
4. The estimated object returned by `GARCH_estimator()` or `DCC_estimator()`.
5. The output of `summary_GARCH()` / `summary_DCC()` and nested-model LR tests.
6. Diagnostic plots for standardized residuals and their squares.
7. Forecast horizon, number of Monte Carlo paths and interval level.

The sample scripts write model objects and tabular outputs to the case-study `results/` folder. Those generated objects are excluded from Git by default.
