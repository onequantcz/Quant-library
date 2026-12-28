# Quantitative library

### A custom maximum-likelihood engine for univariate and multivariate time series models in R

A research-oriented volatility-modelling engine built around custom likelihood recursions, constrained parameter transformations, independently configurable derivative methods, and several optimization routines.

The project grew out of an attempt to connect stochastic-volatility ideas, including the Heston framework, with flexible discrete-time conditional-moment models. The emphasis is on implementation: the likelihoods, parameter mappings, gradient calculations, optimizer loops, Hessian-based inference, simulation forecasts, and impulse-response routines are coded directly in R.

The engine keeps the following choices separate:

- **Model specification** — conditional mean, conditional variance, regressors, lag orders, and innovation density.
- **Parameterization** — unconstrained optimizer coordinates mapped to admissible model parameters.
- **Likelihood** — recursive filtering and distribution-specific log-density evaluation.
- **Derivatives** — numerical finite differences or analytic score recursions where implemented.
- **Optimization** — GD, SPSA, or BFGS for the univariate estimator; GD or BFGS for DCC.
- **Post-estimation** — filtering, inference, Monte Carlo forecasting, and asymmetric volatility IRFs.

**Current scope:** univariate ARMA-GARCH / GJR-GARCH estimation, multivariate DCC / aDCC estimation, Monte Carlo forecasting, and sign-dependent volatility impulse responses.

---

## 01 / Engine at a glance

| Component | Capabilities |
|---|---|
| Conditional mean | Drift, AR terms, MA terms, and optional level regressors. |
| Conditional variance | Multiple ARCH and GARCH lags, GJR sign asymmetry, and optional variance regressors. |
| Innovation distributions | Gaussian, Student-t, and Hansen skewed-t for univariate GARCH; Gaussian and multivariate Student-t for DCC. |
| Parameter constraints | Internal mappings for AR/MA coefficients, positive variance intercept, persistence terms, degrees of freedom, and skewness. |
| Derivatives | Central finite differences; analytic GARCH scores for symmetric Gaussian and Student-t branches without GJR terms; analytic DCC score via reverse/adjoint recursion. |
| Univariate optimization | Momentum-based adaptive GD, SPSA, and BFGS with strong-Wolfe line search. |
| DCC optimization | GD and BFGS with numerical or analytic gradients. |
| Inference | Numerical Hessian, transformation-Jacobian covariance mapping, standard errors, p-values, information criteria, and likelihood-ratio tests. |
| Simulation | Monte Carlo forecasts, prediction intervals, asymmetric volatility IRFs, and shock half-life. |
| Multivariate dependence | DCC / aDCC correlation recursion and conditional covariance reconstruction. |

---

## 02 / Architecture: likelihood, derivatives, optimization

The univariate estimation routine is an iterative likelihood-maximization engine. The model recursion and the optimizer are separate layers: every optimizer proposes a new vector of unconstrained coordinates, while the same parameter mapping and likelihood recursion evaluate that proposal.

```mermaid
flowchart TB
    SPEC["Model specification<br/>data · lags · regressors · density · optimizer"]
    THETA["Initial unconstrained parameter vector"]
    MAP["Unpack parameters<br/>Map optimizer coordinates to admissible model parameters"]

    subgraph LIK["01 / LOG-LIKELIHOOD RECURSION"]
        MEAN["Conditional mean recursion<br/>drift · ARMA · level regressors"]
        EPS["Innovations"]
        VAR["Conditional variance recursion<br/>ARCH · GARCH · GJR · variance regressors"]
        DENS["Innovation density<br/>Gaussian · Student-t · Hansen skewed-t"]
        LL["Summed conditional log-likelihood"]
        MEAN --> EPS --> VAR --> DENS --> LL
    end

    subgraph DER["02 / DERIVATIVES"]
        GSEL{"Gradient method"}
        FD["Central finite-difference gradient"]
        AN["Analytic score recursion<br/>symmetric Gaussian / Student-t GARCH only"]
        GSEL --> FD
        GSEL --> AN
    end

    subgraph OPT["03 / OPTIMIZATION BACKENDS"]
        CHOICE{"Selected method"}
        GD["GD<br/>Nesterov-style look-ahead<br/>momentum + adaptive coordinate steps"]
        SPSA["SPSA<br/>two likelihood probes per iteration<br/>random ±1 direction + decaying schedules"]
        BFGS["BFGS<br/>inverse-Hessian approximation<br/>strong-Wolfe bracketing and zoom"]
        UPDATE["Candidate parameter vector"]
        STOP{"Convergence checks"}
        CHOICE --> GD
        CHOICE --> SPSA
        CHOICE --> BFGS
        GD --> UPDATE
        SPSA --> UPDATE
        BFGS --> UPDATE
        UPDATE --> STOP
    end

    SPEC --> MAP
    SPEC --> CHOICE
    THETA --> MAP
    MAP --> MEAN
    LL --> GSEL
    FD --> GD
    AN --> GD
    FD --> BFGS
    AN --> BFGS
    LL --> SPSA
    STOP -- "Not converged: continue from new parameters" --> MAP
    STOP -- "Converged" --> EST["Final estimates on the natural parameter scale"]

    subgraph POST["04 / POST-ESTIMATION"]
        HESS["Finite-difference Hessian<br/>and parameter-map Jacobian"]
        INFER["Covariance matrix · standard errors<br/>p-values · information criteria"]
        FILTER["Filtered mean · innovations<br/>conditional variance · standardized residuals"]
        MC["Monte Carlo forecasting<br/>point forecasts and prediction intervals"]
        IRF["Positive / negative shock IRFs<br/>variance response and half-life"]
        EST --> HESS --> INFER
        EST --> FILTER
        FILTER --> MC
        FILTER --> IRF
    end

    subgraph MULTI["05 / SEPARATE DCC-aDCC ESTIMATOR"]
        Z["Standardized marginal innovations<br/>and marginal volatility"]
        Q["Q-bar / N-bar initialization<br/>and recursive Q filtering"]
        R["Normalize Q into dynamic correlation R"]
        DCCLL["Multivariate Gaussian / Student-t likelihood"]
        DCCGR["Analytic adjoint score<br/>or numerical finite differences"]
        DCCOPT["GD or BFGS"]
        COV["Dynamic correlation and<br/>conditional covariance forecasts"]
        Z --> Q --> R --> DCCLL --> DCCGR --> DCCOPT --> COV
    end

    FILTER --> Z
```

### How the estimation loop works

1. **Starting values are packed** into an unconstrained parameter vector. The optimizer works in this coordinate system rather than directly searching over constrained model parameters.
2. **Parameter mapping** unpacks the vector and transforms its elements to the natural scale.
3. **Likelihood recursion** filters the conditional mean, computes innovations, updates conditional variance, evaluates the selected innovation density, and sums the observation-level log-likelihood contributions after the warm-up period.
4. **Derivative calculation** supplies a score to GD or BFGS. SPSA estimates a gradient direction using two perturbed likelihood evaluations.
5. **The selected optimizer updates the parameter vector.** The candidate is mapped back to natural-scale parameters and evaluated by the same likelihood recursion.
6. **Convergence is checked.** If the stopping condition is not met, the routine repeats the parameter-map / likelihood / optimizer cycle.
7. **Post-estimation inference** uses a numerical Hessian and the Jacobian of the parameter transformation to map uncertainty back to the natural parameter scale.

The DCC estimator is a separate multivariate routine. It receives marginal innovations and conditional volatilities, standardizes the innovations, initializes the unconditional correlation objects, and evaluates its own Q-recursion likelihood. Its analytic score is computed through a reverse/adjoint recursion. The DCC optimizer supports GD and BFGS; SPSA is not part of the current DCC routine.

---

## 03 / Univariate ARMA-GARCH model

The continuous-time stochastic-volatility motivation is translated into a discrete-time conditional-mean and conditional-variance specification.

The observation is decomposed into a conditional mean and an innovation:

```text
y[t]       = mu[t] + epsilon[t]
epsilon[t] = sqrt(h[t]) * z[t]
```

The conditional mean can contain drift, autoregressive terms, moving-average terms, and regressors:

```text
mu[t] = c
      + sum(i = 1..p) phi[i] * y[t-i]
      + sum(j = 1..q) theta[j] * epsilon[t-j]
      + X[t]' * beta
```

The variance recursion supports ARCH, GARCH, GJR asymmetry, and variance regressors:

```text
h[t] = omega
     + sum(i = 1..r) alpha[i] * epsilon[t-i]^2
     + sum(i = 1..s) gamma[i] * I(epsilon[t-i] < 0) * epsilon[t-i]^2
     + sum(j = 1..m) beta[j] * h[t-j]
     + Z[t]' * delta
```

Here `I(condition)` is one when the condition is true and zero otherwise. A positive GJR coefficient therefore allows a negative innovation to contribute more to future conditional variance than a positive innovation of the same absolute size.

### Supported model components

- ARMA conditional-mean dynamics.
- Multiple ARCH and GARCH lags.
- GJR-style sign-dependent volatility response.
- Exogenous regressors in the mean and variance equations.
- Optional fractional differencing and inverse reconstruction in forecasting.
- Gaussian, Student-t, and Hansen skewed-t likelihood branches.

---

## 04 / Optimization routines

Optimization is selected through the model specification. The likelihood and its parameterization do not need to be rewritten when switching between the univariate optimization methods.

### 4.1 Gradient descent (GD)

The GD implementation uses a Nesterov-style look-ahead point, momentum, and adaptive coordinate-wise learning rates.

At iteration `k`:

```text
theta_lookahead = theta_old + inert * velocity_old
gradient        = score(theta_lookahead)

velocity_new = inert * velocity_old + learning_rate * gradient
theta_new    = theta_old + velocity_new
```

Each coordinate's learning rate is adjusted by comparing the current and previous gradient signs:

- same sign: multiply that coordinate's rate by `eta_plus`;
- changed sign: multiply it by `eta_minus`;
- rates are capped at 1.

The gradient can be calculated numerically or analytically where the selected likelihood branch has an implemented analytic score. GD stops when the parameter change or relative log-likelihood change falls below its tolerance, or when the iteration limit is reached.

### 4.2 Simultaneous perturbation (SPSA)

SPSA estimates the full gradient direction using only two likelihood evaluations per iteration, irrespective of the number of parameters.

A random perturbation vector has independent entries equal to +1 or -1. The directional estimate is:

```text
g_hat = [ L(theta + c[k] * delta) - L(theta - c[k] * delta) ]
        / (2 * c[k]) * delta * parameter_count
```

The perturbation and learning-rate schedules decay over iterations:

```text
c[k] = eps / k^0.166
a[k] = learning_rate / (k + 0.1 * iterations)^0.602

theta_new = theta_old + a[k] * g_hat
```

The final parameter vector is formed by averaging the last `mean_last` iterates. A numerical Hessian and the transformation Jacobian are then used for the post-estimation covariance calculation.

### 4.3 BFGS

The BFGS implementation uses a quasi-Newton approximation to the inverse Hessian and an explicit line-search routine.

- The search direction is constructed from the current score and the inverse-Hessian approximation.
- If the direction is non-finite or is not an ascent direction for the log-likelihood, the approximation is reset to the identity matrix.
- The line search uses a bracketing phase followed by a zoom phase.
- Accepted steps satisfy the strong Wolfe conditions.
- The inverse-Hessian approximation is updated after an accepted step.

BFGS can use central finite-difference gradients or an analytic score where implemented. Its stopping criteria include parameter change, relative log-likelihood change, and the maximum absolute gradient component. A failed line search stops the iteration rather than accepting an invalid step.

**GJR gradient limitation:** the current analytic univariate GARCH score does not include derivatives with respect to the GJR coefficients. Use `gradient = "numeric"` whenever `start_GJR` is non-empty, even for Gaussian or Student-t likelihoods. The analytic GARCH score is currently appropriate for symmetric specifications with an empty GJR block.

### Gradient availability

| Estimator | Numerical gradient | Analytic gradient |
|---|---|---|
| Symmetric Gaussian GARCH (empty GJR block) | Yes | Yes |
| Symmetric Student-t GARCH (empty GJR block) | Yes | Yes |
| GJR-GARCH, Gaussian or Student-t | Yes | Not implemented in current score recursion |
| Hansen skewed-t GARCH | Yes | Not implemented in the supplied routine |
| DCC / aDCC, Gaussian | Yes | Yes, via reverse/adjoint recursion |
| DCC / aDCC, multivariate Student-t | Yes | Yes, via reverse/adjoint recursion |

SPSA is an independent optimizer backend in the univariate estimator. It uses its own two-sided perturbation gradient estimate and does not rely on the `gradient` selector.

---

## 05 / Parameter transformations and inference

The optimizers operate on unconstrained coordinates. `inverse_reparametrization()` maps user-supplied natural-scale starting values into optimizer coordinates; the internal `reparametrization()` maps each candidate back to admissible model parameters.

The univariate parameter mapping includes:

- AR and MA coefficients mapped with `tanh()`.
- Positive variance intercept mapped with `exp()`.
- ARCH, GARCH, and GJR persistence terms mapped through a softmax-like normalization.
- Student-t degrees of freedom constrained to exceed two.
- Hansen skewness mapped to its admissible interval.

The persistence mapping reserves part of the unit interval for the asymmetric GJR contribution. In the implemented specification, the relevant persistence expression is:

```text
sum(alpha) + sum(beta) + 0.5 * sum(GJR) < 1
```

For the DCC/aDCC model, alpha and beta persistence terms are mapped jointly. When the asymmetric gamma block is present, the mapping also accounts for the positive-definiteness bound derived from the unconditional correlation and negative-shock moment matrices.

After optimization, the engine approximates the Hessian numerically. The covariance matrix is mapped from optimizer coordinates to natural-scale parameters using the Jacobian of the parameter transformation:

```text
Cov(natural parameters) =
    J * inverse(-Hessian of log-likelihood) * transpose(J)
```

The resulting covariance estimate is used for standard errors and coefficient-level inference where the Hessian is nonsingular. The engine also reports information criteria and supports likelihood-ratio comparisons of nested specifications.

---

## 06 / Forecasting and impulse-response analysis

### Monte Carlo forecasting

`predict_GARCH_MC()` propagates uncertainty through the fitted mean and variance recursions. It simulates future innovations from the selected density and returns point forecasts and simulation-based prediction intervals for the conditional mean and variance.

Future mean and variance regressors can be supplied separately. When they are not supplied, the current implementation can extrapolate their paths using simple linear trends.

### Asymmetric volatility impulse responses

`IRF_GARCH()` compares a baseline future path with a counterfactual path in which the latest standardized innovation is replaced by a specified shock.

The response is averaged across Monte Carlo paths. Positive and negative shocks of equal absolute size can therefore be compared under the same fitted model. The routine also reports the half-life of the variance response.

These IRFs describe the response of the **conditional variance recursion** to a specified innovation shock; they are not conventional linear impulse responses of the conditional mean.

---

## 07 / Multivariate DCC and aDCC

The multivariate component separates marginal volatility from conditional correlation. The conditional covariance matrix is reconstructed as:

```text
H[t] = D[t] * R[t] * D[t]
```

where `D[t]` is the diagonal matrix of marginal conditional standard deviations and `R[t]` is the dynamic conditional-correlation matrix.

The DCC routine:

1. Receives the matrix of marginal innovations and the corresponding conditional standard deviations.
2. Standardizes the innovations.
3. Calculates the unconditional correlation target and the negative-shock moment matrix.
4. Recursively updates the auxiliary Q matrix.
5. Normalizes Q to obtain the correlation matrix R.
6. Evaluates the multivariate Gaussian or Student-t likelihood using Cholesky-based calculations.

An empty `gamma` parameter block gives standard DCC. A non-empty block activates the asymmetric DCC specification.

The DCC analytic gradient uses a reverse/adjoint recursion through the Q process, including the asymmetric gamma block. Numerical finite differences are also available. The current DCC optimizer backends are GD and BFGS.

---

## 08 / Empirical case study: Shell PLC and geopolitical risk

The accompanying coursework applies the engine to daily Shell PLC prices and the Daily Geopolitical Risk Index (GRI/GPR). Shell prices are transformed into log returns; the GRI series is transformed into log differences before conditional-mean and conditional-volatility models are estimated.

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

The Shell comparison also improves AIC, AICc, BIC, and HQIC. For GRI, AIC/AICc favour the full model, while BIC/HQIC penalize its additional parameters more heavily. This disagreement is retained in the interpretation.

### Asymmetric shock response

The coursework reports the following Monte Carlo impulse-response results for equal-sized standardized shocks:

| Series | Shock | Initial variance response | Half-life |
|---|---|---:|---:|
| Shell | +2 standard deviations | 6.77 × 10^-5 | 2 periods |
| Shell | -2 standard deviations | 8.45 × 10^-5 | 10 periods |
| GRI | +2 standard deviations | Not tabulated | 2 periods |
| GRI | -2 standard deviations | Not tabulated | 7 periods |

For Shell, the initial negative-shock response is approximately 24.9% larger, and its reported half-life is five times that of the positive shock. For GRI, the negative-shock response decays more slowly, although both responses converge relatively quickly.

### Multivariate follow-up

Standardized marginal innovations were passed to VAR and DCC analyses. The coursework did not find convincing evidence of a stable additional VAR predictive structure.

The DCC(1,1) Gaussian estimates were statistically insignificant:

| Parameter | Estimate | p-value |
|---|---:|---:|
| alpha | 0.0284 | 0.4337 |
| beta | 0.000005 | 0.9946 |

The expanded DCC(2,2) Student-t fit showed near-zero ARCH updates, high persistence (beta estimates 0.9886 and 0.0105), and missing standard errors for the dynamic-correlation coefficients. The estimated degrees of freedom were 7.0844.

The empirical conclusion is deliberately restrained: the clearer structure in this sample lies in the **marginal conditional volatilities**, not in a reliably identified time-varying correlation process.

**Reproducibility note:** the raw Shell / Daily GPR files and original `.rds` multistart objects were not included in the supplied materials. The empirical numerical values above are transcribed from the coursework; the `case_study/shell_gri/` scripts provide a path-independent template for re-estimation once those inputs are added. The auxiliary VAR functions used in the coursework were not present in the supplied engine source and are not represented as engine functionality here.

---

## 09 / Quick start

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
  start_df = log(8 - 2),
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

## 10 / Repository layout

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

## 11 / Tests and dependencies

Install the packages used by the tests, diagnostics, and examples:

```r
install.packages(c("testthat", "tseries", "ggplot2", "patchwork", "readxl"))
# Optional: required for Hansen skewed-t Monte Carlo draws.
install.packages("sstvars")
```

Run the package checks from the project root:

```bash
R CMD check .
```

The test suite covers utility functions, parameter transformations, univariate GARCH estimation and filtering, Monte Carlo forecasts, IRF dimensions, and a small DCC estimation smoke test. These tests were authored against the supplied API but were not executed in the build environment because R was unavailable. Run `R CMD check .` locally before treating the project as a validated release.

## 12 / Current status

This is an actively developed research engine. The supplied likelihood and optimization algorithms are organized into separate source modules; the implementation is not presented as a CRAN release or a fully benchmarked production library.

The supplied source also contained empty `state_space()` and `predict()` placeholders. They are intentionally omitted from the active API. The implemented forecast entry points are `predict_GARCH_MC()` and `predict_DCC_MC()`.
