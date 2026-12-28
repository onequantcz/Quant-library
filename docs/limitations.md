# Scope and limitations

- This is research code, not a fully validated CRAN release. The archive is organized as an R package skeleton, but the supplied optimizer implementations have not been independently benchmarked in this environment.
- No raw Shell or GPR data, original `.rds` multistart results, or exact environment lockfile were supplied. The case-study scripts therefore require local input files before they can reproduce the coursework estimates.
- The coursework's VAR analysis used functions not present in the supplied GARCH-engine source. It is not represented as an engine feature here.
- Analytic gradient availability depends on the selected distribution branch. Use numerical gradients for the Hansen skewed-t GARCH likelihood.
- High-dimensional numerical Hessians and Monte Carlo routines can be computationally expensive.
- A successful optimizer exit is not, by itself, evidence of model adequacy. Inspect likelihood traces, parameter estimates, Hessian conditioning and standardized-residual diagnostics.
- Conditional-volatility forecasts and IRFs depend on the assumed innovation distribution, starting values and model specification.
