# Quantitative library

### A custom maximum-likelihood engine for heteroskedastic univariate and multivariate time series models in R

A research-oriented volatility-modelling engine built around custom likelihood functions, constrained parameter transformations and independently configurable numerical optimizers. Its theoretical motivation connects continuous-time stochastic-volatility models, including Heston-type dynamics, with flexible discrete-time conditional-moment specifications.

The core idea is to keep the **model**, **optimizer**, **gradient**, **innovation distribution**, and **forecast simulation** as separate choices. The engine is not a thin wrapper around `rugarch` or another estimation package: the likelihoods, parameter mappings, gradient paths, Hessian-based inference, simulation forecasts and impulse-response routines are implemented in the supplied R source.

**Current scope:** univariate ARMA-GARCH / GJR-GARCH estimation, multivariate DCC / aDCC estimation, Monte Carlo forecasting, and asymmetric volatility impulse responses.

---

## 01 / Engine at a glance

| Layer | Capabilities |
|---|---|
| **Conditional mean** | Drift, ARMA terms and optional level regressors. |
| **Conditional variance** | ARCH/GARCH lags, GJR asymmetric response and optional variance regressors. |
| **Innovation distributions** | Gaussian, Student-t and Hansen skewed-t for the univariate GARCH likelihood; Gaussian and multivariate Student-t for DCC. |
| **Optimization** | Gradient descent, SPSA and BFGS with numerical or supported analytic gradients. |
| **Constraints** | Internal transformations for AR/MA coefficients, positive variance intercept, persistence parameters, degrees of freedom and skewness. |
| **Inference** | Numerical Hessian / observed-information covariance, coefficient tables, AIC/AICc/BIC/HQIC and likelihood-ratio tests. |
| **Simulation** | Monte Carlo forecasts, prediction intervals, sign-dependent volatility IRFs and shock half-life. |
| **Multivariate dependence** | DCC and asymmetric DCC (aDCC), joint t likelihood, filtered correlations and simulated covariance forecasts. |

## 02 / Architecture

```mermaid
flowchart TD
    A[Observed time series] --> B[Mean equation: drift / ARMA / exogenous]
    B --> C[Innovation and conditional variance recursion]
    C --> D[Innovation density: Gaussian / t / skewed-t]
    D --> E[Custom log-likelihood]
    E --> F[Optimizer layer]
    F --> G[GD / SPSA / BFGS]
    G --> H[Parameter transformations]
    H --> I[Estimated GARCH model]
    I --> J[Filtering and diagnostics]
    I --> K[Monte Carlo forecast]
    I --> L[Asymmetric impulse response]
    I --> M[Standardized innovations]
    M --> N[DCC / aDCC estimator]
    N --> O[Dynamic correlation and covariance]
    O --> P[Multivariate simulation forecast]
```

The univariate and multivariate estimators have separate optimizer implementations. A marginal GARCH fit can therefore be developed and diagnosed independently before its standardized innovations are passed to the DCC stage.

---

## 03 / Univariate ARMA-GARCH engine

The continuous-time stochastic-volatility motivation, including the Heston framework discussed in the coursework, is translated into a flexible discrete-time specification. The process is separated into a conditional mean and a conditional variance:

$$
y_t = \mu_t + \varepsilon_t, \qquad
\varepsilon_t = \sqrt{h_t}\,z_t.
$$

The conditional mean can include drift, autoregressive terms, moving-average terms and exogenous regressors:

$$
\mu_t = c + \sum_{i=1}^{p}\phi_i y_{t-i}
+ \sum_{j=1}^{q}\theta_j\varepsilon_{t-j}
+ X_t'\beta.
$$

The variance recursion supports ARCH, GARCH, GJR asymmetry and variance regressors:

$$
h_t = \omega
+ \sum_{i=1}^{r}\alpha_i\varepsilon_{t-i}^{2}
+ \sum_{i=1}^{s}\gamma_i\,\mathbf{1}(\varepsilon_{t-i}<0)\varepsilon_{t-i}^{2}
+ \sum_{j=1}^{m}\beta_j h_{t-j}
+ Z_t'\delta.
$$

A positive GJR coefficient allows negative innovations to contribute more to future conditional variance than positive innovations of the same absolute size.

### Supported model components

- ARMA mean dynamics.
- Multiple ARCH and GARCH lags.
- GJR-style sign-dependent volatility response.
- Exogenous regressors in the mean and variance equations.
- Optional fractional differencing and its inverse reconstruction in forecasting.
- Gaussian, Student-t and Hansen skewed-t likelihood branches.

### Synthetic demonstration: volatility clustering

The figure below is generated from a known GJR-GARCH process with Student-t innovations. It is a synthetic illustration of volatility clustering and leverage asymmetry, not an empirical estimate from the Shell case study.

![Synthetic GJR-GARCH path](figures/simulation_gjr_path.png)

*Figure 1. Synthetic data-generating process with a known GJR-GARCH volatility path. This is a DGP illustration, not an estimated fit from the engine.*

---

## 04 / Independent optimization layer

The optimizer is configured independently from the selected likelihood specification.

| Method | Implementation | Notes |
|---|---|---|
| **GD** | Momentum-based gradient descent with adaptive coordinate-wise learning rates. | Numerical or supported analytic gradient. |
| **SPSA** | Simultaneous perturbation stochastic approximation. | Uses a two-sided perturbation estimate and averages recent parameter iterates. |
| **BFGS** | Quasi-Newton update with bracketing / zoom line search. | Line search enforces strong Wolfe conditions. |

The engine supports numerical differentiation and analytic gradients where implemented. For the univariate GARCH likelihood, analytic paths are provided for Gaussian and Student-t branches; use numerical gradients for Hansen skewed-t estimation. The DCC estimator supports Gaussian and Student-t likelihoods with numerical and analytic gradient paths.

### Constrained parameterization

The optimizer works in an unconstrained coordinate system. Natural-scale starting values can be mapped with `inverse_reparametrization()`.

- AR / MA coefficients are mapped through a hyperbolic tangent.
- The variance intercept is mapped through an exponential transformation.
- ARCH, GARCH and asymmetric persistence terms use a softmax-like transformation to keep coefficients in an admissible region.
- Student-t degrees of freedom are constrained to exceed two.
- Hansen skewness is mapped into its admissible interval.

`multistart()` and `multistart_DCC()` allow candidate specifications to be estimated independently and ranked by log-likelihood.

---

## 05 / Forecasting and impulse-response analysis

### Monte Carlo forecasts

`predict_GARCH_MC()` propagates uncertainty through the fitted mean and variance recursions. It returns point forecasts and simulation-based prediction intervals for the conditional mean and variance. Future mean and variance regressors can be supplied separately.

![Monte Carlo forecast illustration](figures/simulation_mc_forecast.png)

*Figure 2. Illustrative Monte Carlo forecast layout generated from a synthetic Student-t volatility process. The plotted series is a simulation illustration, not an engine estimation output.*

### Asymmetric volatility IRFs

`IRF_GARCH()` compares two paths: a baseline trajectory and a counterfactual trajectory in which the latest standardized innovation is replaced by a specified shock. The response is averaged across Monte Carlo paths. The function also reports the half-life of the variance response.

![Synthetic asymmetric GJR response](figures/simulation_gjr_irf.png)

*Figure 3. Synthetic positive and negative shocks of equal absolute size. The negative shock has a larger initial variance effect under a positive GJR term. This is a theoretical DGP illustration, not an estimated engine IRF.*

---

## 06 / Multivariate DCC and aDCC

The multivariate component separates marginal volatility from conditional correlation. The conditional covariance matrix is represented as:

$$
H_t = D_t R_t D_t,
$$

where $D_t$ contains the marginal conditional standard deviations and $R_t$ is the dynamic conditional-correlation matrix.

The DCC estimator supports:

- Standard DCC when the asymmetric `gamma` parameter block is empty.
- Asymmetric DCC (aDCC) when the `gamma` block is included.
- Gaussian and multivariate Student-t likelihoods.
- Numerical and analytic gradient paths.
- Cholesky-based likelihood evaluation and Monte Carlo prediction of future correlation and covariance matrices.

![Illustrative DCC correlation process](figures/simulation_dcc_correlation.png)

*Figure 4. Example dynamic-correlation path from a synthetic bivariate process. This illustrates the DCC data-generating structure, not an estimated model fit.*

---

## 07 / Empirical case study: Shell PLC and geopolitical risk

The accompanying coursework applies the engine to daily Shell PLC prices and the Daily Geopolitical Risk Index (GRI/GPR). Both series are transformed into log returns / log differences before the conditional-mean and conditional-volatility models are estimated.

The reported sample contains **1,040 aligned observations**.

### Marginal model specifications

| Series | Null specification | Extended specification |
|---|---|---|
| Shell | ARMA(0,0)-GARCH(0,0), Student-t | ARMA(0,0)-GJR-GARCH(2,2), Student-t |
| GRI | ARMA(1,1)-GARCH(0,0), Student-t | ARMA(1,1)-GJR-GARCH(2,2), Student-t |

### Model comparison reported in the coursework

| Series | Log-likelihood: null → full | Parameters: null → full | LR statistic | Reported conclusion |
|---|---:|---:|---:|---|
| Shell | 2960.228 → 2995.067 | 3 → 9 | 69.678 | Strong improvement from dynamic GJR variance terms. |
| GRI | -167.317 → -157.079 | 5 → 11 | 20.476 | LR test favours the extended model; BIC/HQIC prefer the simpler null. |

The Shell comparison also improves AIC, AICc, BIC and HQIC. For GRI, AIC/AICc favour the full model, while BIC/HQIC penalize its additional parameters more heavily. This disagreement is retained in the interpretation rather than hidden.

### Shell volatility clustering

![Shell volatility clustering from coursework](figures/case_shell_volatility.png)

*Figure 5. Rolling volatility and log returns for Shell, reproduced from the supplied coursework.*

### Asymmetric shock response: Shell

The coursework reports the following Monte Carlo impulse-response results for equal-sized standardized shocks:

| Shock | Initial variance response | Half-life |
|---|---:|---:|
| +2 standard deviations | $6.77\times10^{-5}$ | 2 periods |
| -2 standard deviations | $8.45\times10^{-5}$ | 10 periods |

The initial negative-shock response is approximately **24.9% larger**. Its reported half-life is five times that of the positive shock.

![Shell GJR-GARCH impulse response from coursework](figures/case_shell_irf.png)

*Figure 6. Shell conditional-variance impulse responses reproduced from the supplied coursework figure.*

### GRI volatility fit and forecast

![GRI volatility and forecast from coursework](figures/case_gri_volatility_forecast.png)

*Figure 7. GRI conditional-volatility fit and forecast reproduced from the supplied coursework figure.*

### Asymmetric shock response: GRI

The coursework also reports shorter-lived but asymmetric variance responses for the GRI series:

| Shock | Half-life |
|---|---:|
| +2 standard deviations | 2 periods |
| -2 standard deviations | 7 periods |

The negative-shock response decays more slowly, although both responses converge to zero relatively quickly compared with the Shell series. The source paper does not tabulate the initial GRI variance-response magnitudes, so they are not reconstructed here.

![GRI GJR-GARCH impulse response from coursework](figures/case_gri_irf.png)

*Figure 8. GRI conditional-variance impulse responses reproduced from the supplied coursework figure.*

### Multivariate follow-up

Standardized marginal innovations were passed to VAR and DCC analyses. The coursework did not find convincing evidence of a stable additional VAR predictive structure. The DCC(1,1) normal estimates were statistically insignificant (alpha = 0.0284, p = 0.4337; beta = 0.000005, p = 0.9946). The expanded DCC(2,2) Student-t fit showed near-zero ARCH updates, high persistence (beta estimates 0.9886 and 0.0105) and missing standard errors for the dynamic-correlation coefficients. The empirical conclusion is therefore deliberately restrained: the clearer structure in this sample lies in the **marginal conditional volatilities**, not in a reliably identified time-varying correlation process.

![DCC correlation result from coursework](figures/case_dcc_correlation.png)

*Figure 9. DCC conditional-correlation result reproduced from the supplied coursework figure.*

**Reproducibility note:** the raw Shell / Daily GPR files and original `.rds` multistart objects were not included in the supplied materials. The empirical numerical values above are transcribed from the coursework; the `case_study/shell_gri/` scripts form a clean path-independent template with randomized multi-start initialization for re-estimation once those inputs are added. The auxiliary VAR functions used in the coursework were not present in the supplied engine source and are not represented as engine functionality here.

---

## 08 / Quick start

### Load the source modules

```r
source("scripts/load_engine.R")
```

### Estimate a univariate model

```r
specs <- list(
  data = returns,
  drift = mean(returns),
  start_ar = numeric(0),
  start_ma = numeric(0),
  level_exog = matrix(numeric(0), 0, 0),
  start_level_exog = numeric(0),
  omega = 0.01,
  start_alpha = c(0.04, 0.03),
  start_beta = c(0.62, 0.18),
  var_exog = matrix(numeric(0), 0, 0),
  start_var_exog = numeric(0),
  start_df = 8,
  start_GJR = c(0.03, 0.02),
  fracdiff = FALSE,
  d = 0.4,
  density = "t",
  method = "BFGS",
  gradient = "numeric",
  learning_rate = 1e-4,
  convergence = 1e-5,
  convergence_ll = 1e-7,
  convergence_grad = 1e-5,
  iterations = 3000,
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

# Convert natural-scale starting values to the optimizer scale.
specs <- inverse_reparametrization(specs, model = "GARCH")
model <- GARCH_estimator(specs)
fitted <- fit(model)
report <- summary_GARCH(model)

forecast <- predict_GARCH_MC(model, h = 30, M = 5000, alpha = 0.05)
irf_up <- IRF_GARCH(model, h = 150, shock = 2, M = 5000)
irf_down <- IRF_GARCH(model, h = 150, shock = -2, M = 5000)
```

### Estimate a DCC model

```r
# errors: T x N matrix of marginal GARCH innovations
# volatility: T x N matrix of marginal conditional standard deviations

dcc_specs <- list(
  data = errors,
  volatility = volatility,
  start_alpha = c(0.04),
  start_beta = c(0.90),
  start_gamma = numeric(0),
  start_df = 8,
  density = "t",
  method = "BFGS",
  gradient = "analytic",
  learning_rate = 1e-4,
  convergence = 1e-7,
  convergence_ll = 1e-9,
  convergence_grad = 1e-6,
  iterations = 3000,
  inert = 0.85,
  eta_plus = 1.02,
  eta_minus = 0.5,
  c1 = 1e-4,
  c2 = 0.9,
  eps_gradient = 1e-5,
  eps_hessian = 1e-4,
  ridge = 1e-8
)

dcc_specs <- inverse_reparametrization(dcc_specs, model = "DCC")
dcc_model <- DCC_estimator(dcc_specs)
dcc_fit <- fit_DCC(dcc_model)
```

See `examples/` for synthetic workflows and `case_study/shell_gri/` for the empirical analysis template.

---

## 09 / Repository layout

```text
GARCH-optimizer/
├── R/
│   ├── 00_helpers.R
│   ├── 01_garch_estimator.R
│   ├── 02_garch_methods.R
│   ├── 03_dcc_estimator.R
│   ├── 04_dcc_methods.R
│   └── 05_reparameterization.R
├── examples/
├── case_study/
│   └── shell_gri/
├── tests/
│   └── testthat/
├── docs/
├── figures/
├── man/
├── scripts/
│   └── load_engine.R
├── .github/workflows/
│   └── R-CMD-check.yaml
├── DESCRIPTION
├── NAMESPACE
├── LICENSE
└── README.md
```

## 10 / Tests and dependencies

Install the packages used by the tests, diagnostics and examples:

```r
install.packages(c("testthat", "tseries", "ggplot2", "patchwork", "readxl"))
# Optional, required only for Hansen skewed-t Monte Carlo draws:
install.packages("sstvars")
```

Run the package checks from the project root:

```bash
R CMD check .
```

The test suite covers utility functions, parameter transformations, univariate GARCH estimation/filtering, Monte Carlo forecasts, IRF dimensions and a small DCC estimation smoke test. These checks were authored against the supplied API, but were not executed here because R is unavailable in the build environment. Run `R CMD check .` locally before treating the project as a validated release.

## 11 / Current status

This is an actively developed research engine. The supplied implementation is organized here into separate modules without rewriting the likelihood or optimization algorithms. The package metadata and tests provide a development scaffold; this repository should not yet be treated as a CRAN release or a fully benchmarked production library.

The supplied source also contained empty `state_space()` and `predict()` placeholders. They were intentionally omitted from the active API; the implemented forecasting entry points are `predict_GARCH_MC()` and `predict_DCC_MC()`.
