# Estimation architecture

The engine is organized around three computational blocks: the **likelihood recursion**, the **derivative calculation**, and the **optimizer**. The model recursion is evaluated repeatedly while the optimizer updates an unconstrained parameter vector.

## Univariate ARMA-GARCH path

```mermaid
flowchart TB
    SPEC["Model specification and data"]
    THETA["Unconstrained starting vector"]
    MAP["Unpack and reparameterize"]
    MEAN["Conditional mean recursion"]
    EPS["Innovations"]
    VAR["Conditional variance recursion"]
    DENS["Distribution-specific log density"]
    LL["Total log-likelihood"]
    GRAD["Derivative calculation"]
    GSEL{"Numerical / analytic"}
    CHOICE{"GD / SPSA / BFGS"}
    GD["Nesterov-style GD<br/>momentum and adaptive coordinate rates"]
    SPSA["SPSA<br/>two perturbed likelihood evaluations"]
    BFGS["BFGS<br/>inverse-Hessian update and strong-Wolfe search"]
    CHECK{"Converged?"}
    EST["Natural-scale estimates"]
    HESS["Numerical Hessian and parameter-map Jacobian"]
    FIT["Filtered model states"]
    PRED["Monte Carlo forecast"]
    IRF["Asymmetric volatility IRF"]

    SPEC --> MAP
    THETA --> MAP
    SPEC --> CHOICE
    MAP --> MEAN --> EPS --> VAR --> DENS --> LL
    LL --> GRAD --> GSEL
    GSEL --> GD
    GSEL --> BFGS
    LL --> SPSA
    CHOICE --> GD
    CHOICE --> SPSA
    CHOICE --> BFGS
    GD --> CHECK
    SPSA --> CHECK
    BFGS --> CHECK
    CHECK -- "No: update parameters" --> MAP
    CHECK -- "Yes" --> EST
    EST --> HESS
    EST --> FIT
    FIT --> PRED
    FIT --> IRF
```

### 1. Likelihood recursion

`GARCH_estimator()` takes the data, model specification, starting values, density choice, and optimizer settings.

The univariate likelihood evaluation proceeds through:

1. Unpacking the optimizer vector.
2. Mapping its elements to admissible model parameters.
3. Filtering the conditional mean and generating innovations.
4. Updating the conditional variance using ARCH/GARCH/GJR terms and optional variance regressors.
5. Evaluating the selected innovation density.
6. Summing log-likelihood contributions after the warm-up observations.

The likelihood branches are Gaussian, Student-t, and Hansen skewed-t.

### 2. Derivative calculation

The univariate estimator supports two gradient paths:

- **Numerical:** central finite differences of the full log-likelihood. This path includes GJR terms and is required for asymmetric GJR specifications and Hansen skewed-t models.
- **Analytic:** recursive score calculations for symmetric Gaussian and Student-t GARCH specifications with an empty GJR block.

The current analytic GARCH score recursion does not include derivatives with respect to GJR coefficients. Select numerical gradients whenever the GJR block is non-empty. SPSA estimates its direction from two likelihood evaluations and does not call the full gradient routines.

### 3. Optimizer backends

| Backend | Update mechanism | Line search |
|---|---|---|
| GD | Nesterov-style look-ahead, momentum, and adaptive coordinate-wise learning rates. | No |
| SPSA | Two-sided Rademacher perturbation; decaying perturbation and learning-rate schedules; recent-iterate averaging. | No |
| BFGS | Inverse-Hessian approximation updated after accepted steps. | Strong-Wolfe bracketing and zoom |

The three methods maximize the same likelihood in the same transformed parameter space. They differ only in how they propose the next optimizer-coordinate vector.

### 4. Convergence and post-estimation

GD and SPSA monitor parameter change and relative log-likelihood change. BFGS additionally checks the maximum absolute gradient component. The BFGS line search can terminate the routine if it cannot find an acceptable step.

After convergence, the estimator:

- Maps the final vector back to natural-scale parameters.
- Computes a finite-difference Hessian.
- Computes the Jacobian of the parameter transformation.
- Maps the inverse observed information to natural-scale parameter covariance.
- Returns the likelihood, parameter covariance information, and likelihood history.

Filtering, summaries, Monte Carlo forecasting, and volatility IRFs are implemented in separate post-estimation functions.

## Multivariate DCC / aDCC path

`DCC_estimator()` is a separate estimator. It receives marginal innovations and conditional standard deviations from the univariate models.

Its main steps are:

1. Standardize marginal innovations.
2. Calculate the unconditional correlation target and the negative-shock moment matrix.
3. Apply the DCC/aDCC persistence parameterization and positive-definiteness checks.
4. Recursively update the auxiliary Q matrix.
5. Normalize Q to obtain the dynamic correlation matrix R.
6. Evaluate the multivariate Gaussian or Student-t likelihood using Cholesky calculations.
7. Optimize using GD or BFGS.

For DCC, the analytic score is calculated through a reverse/adjoint recursion through the Q process, including the asymmetric gamma block. Numerical finite differences are also supported. The current DCC routine does not include SPSA.

The output correlation matrix is combined with the marginal conditional volatility matrix to obtain the conditional covariance matrix:

```text
H[t] = D[t] * R[t] * D[t]
```

`fit_DCC()` provides the filtered correlation path, while `predict_DCC_MC()` simulates future correlation and covariance matrices.

## Post-estimation interfaces

| Function | Role |
|---|---|
| `fit()` | Filters the univariate conditional mean, innovations, and variance. |
| `summary_GARCH()` | Coefficient inference, information criteria, and residual diagnostics. |
| `predict_GARCH_MC()` | Monte Carlo forecasts and prediction intervals. |
| `IRF_GARCH()` | Sign-dependent conditional-variance impulse responses and half-life. |
| `fit_DCC()` | Filtered dynamic conditional correlations. |
| `predict_DCC_MC()` | Monte Carlo prediction of future correlation and covariance matrices. |
