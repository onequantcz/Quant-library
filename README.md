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

This case study demonstrates the application of the custom GARCH engine to two daily time series: **Shell PLC** and the **Daily Geopolitical Risk Index (GPR/GRI)**.

<img width="446" height="407" alt="image" src="https://github.com/user-attachments/assets/a08b8dc1-d26a-4f0b-adc1-f09ef1ad0b90" />

The analysis was designed to separate three layers of dependence:

1. **Marginal conditional dynamics:** the mean and volatility processes of each series.
2. **Residual predictive dependence:** whether the standardized innovations retain cross-series linear structure after marginal filtering.
3. **Conditional covariance dynamics:** whether the dependence between the two standardized innovation processes changes over time.

The empirical workflow combines preliminary time-series diagnostics, multistart maximum-likelihood estimation, nested likelihood-ratio tests, residual diagnostics, Monte Carlo forecasting, asymmetric volatility impulse responses, VAR analysis and DCC/aDCC estimation.

The main empirical finding is deliberately restrained: **the clearest structure in this sample is in the marginal conditional volatilities, not in a reliably identified dynamic correlation process.**

### 8.1 / Data and transformations

The two variables are:

- **Shell PLC:** daily closing share price, quoted in GBp.
- **Daily GPR/GRI:** the daily geopolitical-risk index developed by Caldara and Iacoviello.

The coursework reports **1,040 aligned transformed observations**. The repository also contains an aligned level-data snapshot at **case_study/shell_gri/data/dataset.csv**: 1,041 dated observations from **31 January 2022 to 16 March 2026**. Taking one logarithmic difference of each level series leaves 1,040 observations.

The original price and index levels are not modelled directly. The analysis uses logarithmic returns for Shell and logarithmic differences for GRI.

For the Shell closing price $P_t$:

```math
r_t^S=\log(P_t)-\log(P_{t-1})
=\log(\frac{P_t}{P_{t-1}})
```

For the geopolitical risk index $G_t$:

```math
r_t^G=\log(G_t)-\log(G_{t-1})
=\log(\frac{G_t}{G_{t-1}})
```

This transformation puts both series on a relative-change scale and is more suitable for conditional-moment modelling than the non-stationary level series.

The economic motivation is that geopolitical events can affect energy supply, transport, sanctions, commodity prices and risk premia. The empirical exercise does **not** assume that the index is a direct causal driver of Shell returns. It tests whether the two filtered stochastic processes exhibit additional predictive or covariance dependence.

### 8.2 / Preliminary time-series diagnostics

Before estimating conditional-volatility models, both transformed series were examined using descriptive statistics, autocorrelation functions (ACF), partial autocorrelation functions (PACF), periodograms and standard diagnostic tests.

<img width="380" height="342" alt="image" src="https://github.com/user-attachments/assets/aefabc6a-7af2-48b1-9a33-e7acf4106c73" />


*Figure 1. ACF/PACF diagnostics for the transformed Shell and GRI series.*

The Shell return series does not display a pronounced linear autocorrelation structure up to 30 lags. This is broadly consistent with limited short-run linear predictability in liquid equity returns.

The GRI log-difference series exhibits more noticeable short-run dependence, particularly at the first lags. This provides a reason to retain ARMA dynamics in the conditional mean of GRI, while a constant conditional mean is sufficient as the selected Shell specification.

<img width="427" height="412" alt="image" src="https://github.com/user-attachments/assets/892591d6-d26d-453e-9adb-ec79e1c13017" />


*Figure 2. Periodograms and transformed observations for Shell and GRI.*

The Shell periodogram has an irregular profile without a clearly dominant frequency. The GRI spectrum has relatively more power at higher frequencies, consistent with short-term fluctuations rather than a stable seasonal cycle. Neither plot provides convincing evidence of a pronounced seasonal component.

#### Conditional heteroskedasticity

The presence of ARCH effects was examined using the ARCH-LM test with 12 lags.

| Diagnostic | Shell | GRI |
|---|---:|---:|
| ARCH-LM statistic | 94.644 | 85.497 |
| Degrees of freedom | 12 | 12 |
| p-value | 6.192 × 10⁻¹⁵ | 3.653 × 10⁻¹³ |

The null hypothesis of no ARCH effects is strongly rejected for both series. Conditional variance is therefore time-dependent, supporting the use of ARCH/GARCH-type models.

#### Distributional characteristics

Normality was examined using the Jarque–Bera test.

| Diagnostic | Shell | GRI |
|---|---:|---:|
| Jarque–Bera statistic | 896.45 | 29.98 |
| Degrees of freedom | 2 | 2 |
| p-value | < 2.2 × 10⁻¹⁶ | 3.09 × 10⁻⁷ |

Both empirical distributions deviate significantly from normality. This motivates heavy-tailed likelihood specifications, particularly Student-t innovations, rather than relying exclusively on Gaussian errors.

Taken together, the preliminary diagnostics suggest a useful separation: the conditional mean of Shell is comparatively weakly predictable, GRI has short-run mean dynamics, and both series exhibit substantial conditional heteroskedasticity.

### 8.3 / Marginal ARMA-GJR-GARCH specification

The theoretical motivation of the coursework is connected to stochastic-volatility models, particularly the Heston framework. The empirical implementation, however, estimates a discrete-time conditional-moment model rather than a continuous-time Heston model.

The observation equation is:

```math
y_t=\mu_t+\varepsilon_t
```

with:

```math
\varepsilon_t=\sqrt{h_t}\,z_t,
\qquad
E(z_t\mid\mathcal F_{t-1})=0,
\qquad
E(z_t^2\mid\mathcal F_{t-1})=1
```

where $h_t$ is the conditional variance and $z_t$ is the standardized innovation.

#### Conditional mean

The conditional mean can contain drift, autoregressive terms, moving-average terms and explanatory variables:

```math
\mu_t
=
c+
\sum_{i=1}^{p}\phi_i y_{t-i}
+
\sum_{j=1}^{q}\theta_j\varepsilon_{t-j}
+
X_t'\beta
```

For Shell, the selected specification is ARMA(0,0):

```math
\mu_t^S=c_S
```

For GRI, the selected specification is ARMA(1,1):

```math
\mu_t^G
=
c_G+\phi_1r_{t-1}^G
+\theta_1\varepsilon_{t-1}^G
```

#### Conditional variance and asymmetric response

The variance equation extends the standard GARCH structure with a GJR term:

```math
\begin{aligned}
h_t={}&\omega
+\sum_{i=1}^{r}\alpha_i\varepsilon_{t-i}^{2}\\
&+\sum_{i=1}^{r}\gamma_i
\mathbf 1(\varepsilon_{t-i}<0)\varepsilon_{t-i}^{2}\\
&+\sum_{j=1}^{s}\beta_jh_{t-j}
\end{aligned}
```

The indicator function activates the asymmetric contribution when the corresponding innovation is negative. A positive $\gamma_i$ therefore allows a negative innovation to contribute more to future conditional variance than a positive innovation of the same absolute size.

The fitted empirical variance models use two ARCH lags, two GARCH lags and two GJR lags.

#### Student-t likelihood

The innovations are modelled using a variance-standardized Student-t distribution with $\nu>2$ degrees of freedom.

Its conditional density is:

```math
\begin{aligned}
f(\varepsilon_t\mid\mathcal F_{t-1})
={}&
\frac{\Gamma((\nu+1)/2)}
{\Gamma(\nu/2)\sqrt{(\nu-2)\pi h_t}}\\
&\times
(
1+\frac{\varepsilon_t^2}{(\nu-2)h_t}
)^{-(\nu+1)/2}
\end{aligned}
```

The conditional log-likelihood is accumulated over observations after the initialization or warm-up period:

```math
\ell(\vartheta)=
\sum_{t=t_0+1}^{T}
\log f(\varepsilon_t\mid\mathcal F_{t-1};\vartheta)
```

The degrees of freedom are estimated jointly with the mean and variance parameters. This allows the model to account for the heavy tails observed in both empirical series.

### 8.4 / Specification search and multistart estimation

The model-selection procedure was not based on one arbitrarily chosen starting parameter vector.

The coursework considered economically admissible combinations of ARMA mean orders and GJR-GARCH variance orders. Multiple initial parameter configurations were used for each candidate model, after which the resulting likelihood values and residual diagnostics were compared.

The engine's multistart routine receives a list of model specifications and estimates each candidate independently. Failed estimations and non-finite likelihood values are discarded; successful candidates are sorted by log-likelihood, and the best $k$ fits are returned. The corresponding DCC routine applies the same principle to multivariate specifications.

An important implementation distinction: the multistart function ranks a supplied list of specifications; it does not itself generate the full ARMA/GJR order grid. The candidate specification list is constructed by the empirical workflow.

For the reported marginal comparison, the selected null and extended specifications are:

| Series | Null specification | Extended specification |
|---|---|---|
| Shell | ARMA(0,0)-GARCH(0,0), Student-t | ARMA(0,0)-GJR-GARCH(2,2), Student-t |
| GRI | ARMA(1,1)-GARCH(0,0), Student-t | ARMA(1,1)-GJR-GARCH(2,2), Student-t |

The likelihood-ratio statistic for nested specifications is:

```math
LR=2(\ell_{\mathrm{full}}-\ell_{\mathrm{null}})
```

The comparison adds six variance parameters, so the coursework uses the conventional asymptotic reference:

```math
LR\sim\chi^2(6)
```

#### Model comparison

| Characteristic | Shell null | Shell full | GRI null | GRI full |
|---|---:|---:|---:|---:|
| Observations | 1,040 | 1,040 | 1,040 | 1,040 |
| Parameters | 3 | 9 | 5 | 11 |
| Log-likelihood | 2,960.228 | 2,995.067 | -167.317 | -157.079 |
| Log-likelihood / observation | 2.8519 | 2.8854 | -0.1612 | -0.1513 |
| AIC | -5,914.456 | -5,972.134 | 344.634 | 336.158 |
| AICc | -5,914.433 | -5,971.959 | 344.692 | 336.415 |
| BIC | -5,899.621 | -5,927.628 | 369.360 | 390.553 |
| HQIC | -5,908.828 | -5,955.249 | 354.015 | 356.794 |

| Series | LR statistic | Degrees of freedom | p-value |
|---|---:|---:|---:|
| Shell | 69.678 | 6 | 4.76 × 10⁻¹³ |
| GRI | 20.476 | 6 | 0.0022775 |

For Shell, the extended specification provides a clear improvement: the log-likelihood rises substantially and all reported information criteria favour the dynamic GJR-GARCH model.

For GRI, the likelihood-ratio test also supports the extended variance specification. AIC and AICc favour the full model, while BIC and HQIC prefer the simpler null because they penalize the additional parameters more strongly. The coursework retains the extended specification for subsequent analysis because the likelihood-ratio result and residual diagnostics support the inclusion of dynamic variance terms.

The LR comparison tests the variance extension as a group. It does not imply that every individual GJR coefficient is statistically significant.

### 8.5 / Estimated parameters and residual diagnostics

#### Shell PLC

The selected specification is ARMA(0,0)-GJR-GARCH(2,2) with Student-t innovations.

| Parameter | Estimate | p-value |
|---|---:|---:|
| Drift | 0.001132 | 0.00266 |
| $\omega$ | 0.00001926 | 0.30217 |
| $\alpha_1$ | 0.099949 | 0.04942 |
| $\alpha_2$ | 0.043746 | 0.09595 |
| $\beta_1$ | 0.000000888 | 0.99462 |
| $\beta_2$ | 0.773331 | 0.000000063 |
| $\nu$ | 4.451748 | 0.000000002 |
| $\gamma_1$ | 0.018412 | 0.78463 |
| $\gamma_2$ | 0.000001873 | 0.99069 |

The estimated degrees of freedom indicate pronounced heavy tails. The second GARCH lag accounts for most of the estimated volatility persistence. The two GJR coefficients are individually imprecise, so the simulated sign-dependent response should be interpreted as a property of the fitted recursion rather than as strong coefficient-level evidence for asymmetry.

#### GRI

The selected specification is ARMA(1,1)-GJR-GARCH(2,2), also with Student-t innovations.

| Parameter | Estimate | p-value |
|---|---:|---:|
| Drift | -0.00075923 | 0.677802 |
| $\phi_1$ | 0.17628850 | 0.00081787 |
| $\theta_1$ | -0.78884760 | < 0.000001 |
| $\omega$ | 0.02539424 | 0.026937 |
| $\alpha_1$ | 0.07930761 | 0.03318396 |
| $\alpha_2$ | 0.03505191 | 0.402431 |
| $\beta_1$ | 0.00000040 | 0.998655 |
| $\beta_2$ | 0.52608440 | 0.00189048 |
| $\nu$ | 11.261950 | 0.00116696 |
| $\gamma_1$ | 0.00000003 | 0.998655 |
| $\gamma_2$ | 0.11200330 | 0.082797 |

Both ARMA coefficients are statistically significant, supporting short-run conditional-mean dynamics in the GRI series. The second GJR coefficient is positive but does not reach the 5% significance threshold. The estimated degrees of freedom are higher than for Shell, indicating comparatively less pronounced tail heaviness.

#### Standardized residual diagnostics

The standardized innovations are obtained as:

```math
z_t=\frac{\hat\varepsilon_t}{\sqrt{\hat h_t}}
```

Their stationarity, remaining serial dependence, conditional heteroskedasticity and distributional characteristics are examined.

| Test | Shell statistic | Shell p-value | GRI statistic | GRI p-value |
|---|---:|---:|---:|---:|
| Jarque–Bera | 404.074 | < 0.001 | 38.625 | < 0.001 |
| ADF | -10.594 | < 0.01 | -11.010 | < 0.01 |
| Ljung–Box | 5.370 | 0.865 | 8.946 | 0.537 |
| Ljung–Box on squared residuals | 19.259 | 0.0371 | 4.270 | 0.934 |

The ADF tests reject a unit root in both standardized residual series. The Ljung–Box tests on the residuals do not indicate significant remaining autocorrelation in the conditional mean.

The squared-residual diagnostics differ:

- **Shell:** the p-value of 0.0371 indicates some remaining dependence in squared standardized innovations. The selected model captures the main volatility dynamics but does not remove all detectable second-moment dependence.
- **GRI:** the p-value of 0.934 indicates no detectable remaining autocorrelation in squared standardized innovations at the tested lag order. The coursework reports that the constant-variance null had a corresponding p-value of 0.0162, so the extended model materially improves the volatility diagnostics.

The Jarque–Bera test rejects Gaussianity for both standardized residual series. Since the fitted innovation distribution is Student-t, rejection of normality is not, by itself, a rejection of the Student-t specification.

<img width="693" height="622" alt="image" src="https://github.com/user-attachments/assets/75be3791-25cd-4a5e-8959-f3789035711d" />

*Figure 3. Shell rolling volatility and transformed returns.*

<img width="383" height="329" alt="image" src="https://github.com/user-attachments/assets/660fbb09-3b53-4a68-b2e8-599d8bc46cac" />

*Figure 4. GRI rolling volatility and log-differences.*

#### Volatility persistence

For a symmetric innovation distribution with unit variance and no variance regressors, the approximate GJR-GARCH persistence measure is:

```math
\rho=
\sum_i\alpha_i+
\sum_j\beta_j+
\frac{1}{2}\sum_i\gamma_i
```

The corresponding long-run conditional variance is:

```math
\bar h=\frac{\omega}{1-\rho}
```

Using the estimated coefficients:

| Quantity | Shell | GRI |
|---|---:|---:|
| Approximate persistence $\rho$ | 0.9262 | 0.6964 |
| Long-run variance $\bar h$ | 0.000261 | 0.08366 |
| Long-run standard deviation | 1.62% | 0.2892 |

Shell exhibits substantially greater volatility persistence. The model-implied variance returns more slowly to its long-run level than in the GRI process. These persistence values are model-based summaries under the stated symmetric-innovation approximation.

### 8.6 / Monte Carlo impulse responses and asymmetric shock transmission

The engine implements a simulation-based impulse-response function for conditional variance. Unlike a conventional linear impulse response, the GJR-GARCH response depends on the sign and magnitude of the innovation.

The implementation compares two parallel Monte Carlo trajectories:

- A baseline path in which the latest historical innovation is replaced by a randomly generated standardized innovation.
- A counterfactual path in which the latest historical innovation is replaced by a prespecified standardized shock.

The same future innovations are used in each pair of trajectories. The conditional-variance response at horizon $h$ is estimated as:

```math
IRF_h(a)=
\frac{1}{M}
\sum_{m=1}^{M}
[
h_{T+h}^{(m,\mathrm{shock}\ a)}
-
h_{T+h}^{(m,\mathrm{baseline})}
]
```

The reported half-life is the first horizon at which the absolute response falls below half of its initial magnitude:

```math
HL(a)=
\min\left\{
h\geq1:
|IRF_h(a)|\leq\frac{1}{2}|IRF_1(a)|
\right\}
```

The empirical exercise uses **5,000 Monte Carlo paths** and a **200-period horizon**.

#### Shell: positive versus negative innovations

| Shock | Initial variance response | Half-life |
|---|---:|---:|
| +2 standard deviations | 6.77 × 10⁻⁵ | 2 periods |
| -2 standard deviations | 8.45 × 10⁻⁵ | 10 periods |

The initial response to the negative shock is approximately **24.9% larger** than the response to the positive shock of equal absolute magnitude. The negative-shock response also persists five times longer according to the reported half-life.

<img width="713" height="580" alt="image" src="https://github.com/user-attachments/assets/2a0119f8-1c8e-4531-a474-2d212dee5ada" />

*Figure 5. Monte Carlo impulse responses of Shell conditional variance to positive and negative standardized shocks.*

#### GRI: geopolitical-risk shock response

| Shock | Initial variance response | Half-life |
|---|---:|---:|
| +2 standard deviations | Not tabulated | 2 periods |
| -2 standard deviations | Not tabulated | 7 periods |

Negative shocks to GRI also exhibit a longer volatility-response half-life. Both responses converge relatively quickly, but the negative-shock path decays more slowly.

<img width="672" height="609" alt="image" src="https://github.com/user-attachments/assets/6b9ba2be-f932-4e3e-8b48-2b667136bf49" />

*Figure 6. Monte Carlo impulse responses of GRI conditional variance to positive and negative standardized shocks.*

The comparison suggests that Shell volatility is more persistent than GRI volatility. It does **not** establish that geopolitical shocks causally generate Shell volatility: the two marginal IRFs are estimated separately and describe each fitted model's response to its own standardized innovation.

### 8.7 / Monte Carlo forecasting

The Monte Carlo forecasting routine propagates uncertainty through the fitted conditional-mean and conditional-variance recursions.

For each simulated path, future standardized innovations are generated from the fitted Student-t distribution. The conditional mean, innovations and variance are then updated recursively.

The point forecast of conditional variance is calculated as:

```math
\hat h_{T+k}=
\frac{1}{M}\sum_{m=1}^{M}h_{T+k}^{(m)}
```

Prediction intervals are obtained from the empirical quantiles of the simulated paths:

```math
PI_{1-\alpha}(T+k)=
[
Q_{\alpha/2}(h_{T+k}),
Q_{1-\alpha/2}(h_{T+k})
]
```

The empirical forecasts use **5,000 simulated trajectories** and a **30-observation horizon**.

#### Shell forecast

The predicted conditional variance increases from approximately 0.000229 to 0.000244 over the forecast horizon. The corresponding conditional standard deviation rises from approximately 1.51% to 1.56% per observation.

The forecast gradually approaches the estimated long-run conditional variance of approximately 0.000261, consistent with the high persistence of the fitted Shell model.

Because the model is estimated on logarithmic returns, reconstruction of the price level uses cumulative exponentiation:

```math
\hat P_{T+h}
=
P_T\exp(
\sum_{j=1}^{h}\hat r_{T+j}
)
```

The coursework reports a Shell drift estimate of 0.001132 per trading observation. This gives a model-implied central price trajectory, but the drift extrapolation should not be interpreted as a validated long-term expected return. The main contribution of the forecast is the propagation of conditional volatility and the resulting uncertainty around the future trajectory.

<img width="668" height="560" alt="image" src="https://github.com/user-attachments/assets/7d10b4aa-fe7e-4ae5-aa01-287ecc8c8add" />

*Figure 7. Shell return/volatility forecast and reconstructed price trajectory with Monte Carlo uncertainty.*

#### GRI forecast

The GRI forecast is reconstructed from predicted logarithmic differences. The conditional mean indicates a downward tendency in the forecasted index level, but with substantial uncertainty. The conditional volatility remains around its estimated long-run regime, while the prediction interval expresses uncertainty in future geopolitical-risk movements.

<img width="385" height="343" alt="image" src="https://github.com/user-attachments/assets/e89b9bf9-01d8-4ad3-9137-e0a145cdaa7e" />

*Figure 8. GRI conditional-volatility fit and forecast with simulation-based uncertainty.*

### 8.8 / Multivariate analysis of standardized innovations

After fitting the marginal models, the next step is to investigate whether additional dependence remains between the two filtered processes.

Let the vector of marginal innovations be:

```math
\varepsilon_t=
\begin{pmatrix}
\varepsilon_t^S\\
\varepsilon_t^G
\end{pmatrix}
```

and the diagonal matrix of conditional standard deviations be:

```math
D_t=
\begin{pmatrix}
\sqrt{h_t^S}&0\\
0&\sqrt{h_t^G}
\end{pmatrix}
```

The standardized innovation vector is:

```math
z_t=D_t^{-1}\varepsilon_t
```

This transformation removes the estimated marginal conditional-volatility scale and provides the input for the multivariate residual-dependence analysis.

#### Contemporaneous and lagged relationships

The standardized innovations were examined using time-series plots and scatterplots of contemporaneous and lagged combinations. The plots do not reveal a strong linear relationship. The contemporaneous relationship is weak, and the lagged combinations do not provide convincing evidence of a stable cross-series dependence structure.

<img width="426" height="391" alt="image" src="https://github.com/user-attachments/assets/dffa2b1a-6dfd-439c-bfda-a1bcb3481989" />

*Figure 9. Contemporaneous and lagged scatterplots of standardized Shell and GRI innovations.*

#### VAR(1)–VAR(4)

To investigate possible remaining linear predictive dependence, bivariate VAR models of orders one through four were estimated:

```math
z_t=c+\sum_{i=1}^{p}A_i z_{t-i}+u_t
```

The first-order model produces one notable result: the first lag of GRI in the Shell equation is negative and statistically significant at the 5% level.

The coefficient remains close to the significance boundary across several lag orders:

| Model | GRI lag in Shell equation | p-value | Significant at 5% |
|---|---:|---:|---|
| VAR(1) | -1.2100 | 0.0469 | Yes |
| VAR(2) | -1.2227 | 0.0449 | Yes |
| VAR(3) | -1.2499 | 0.0404 | Yes |
| VAR(4) | -1.1782 | 0.0535 | No |

This coefficient is worth noting, but it does not provide robust evidence of a stable predictive relationship. Its significance is marginal and sensitive to the selected VAR order. The remaining lagged coefficients are generally statistically insignificant, and no corresponding predictive effect from past Shell innovations to GRI is identified.

The information criteria do not identify a unique preferred lag order:

| Criterion | VAR(1) | VAR(2) | VAR(3) | VAR(4) |
|---|---:|---:|---:|---:|
| AIC | 17,378.67 | 17,369.68 | 17,356.41 | 17,334.43 |
| AICc | 17,378.84 | 17,370.04 | 17,357.01 | 17,335.34 |
| BIC | 17,423.18 | 17,433.97 | 17,440.46 | 17,438.24 |
| HQIC | 17,395.55 | 17,394.07 | 17,388.30 | 17,373.82 |

AIC, AICc and HQIC favour VAR(4), while BIC favours VAR(1). However, likelihood-ratio tests provide no evidence that increasing the lag order improves the model significantly:

| Comparison | LR statistic | Degrees of freedom | p-value |
|---|---:|---:|---:|
| VAR(2) vs. VAR(1) | 2.2750 | 4 | 0.6853 |
| VAR(3) vs. VAR(2) | 3.1439 | 4 | 0.5340 |
| VAR(4) vs. VAR(3) | 0.3227 | 4 | 0.9883 |

The VAR analysis therefore does not provide convincing evidence that the standardized marginal innovations contain an additional stable predictive structure. The VAR routines used in the coursework are ancillary analysis code; they are not part of the core GARCH engine source modules.

### 8.9 / Dynamic conditional correlation: DCC and aDCC

The multivariate analysis then turns from conditional means to the dynamic covariance structure.

The conditional covariance matrix is decomposed into marginal volatility and conditional correlation:

```math
H_t=D_tR_tD_t
```

where $D_t$ contains the marginal conditional standard deviations and $R_t$ is the conditional correlation matrix.

#### DCC recursion

For standard DCC, the auxiliary covariance matrix follows:

```math
Q_t=
(1-\sum_i a_i-\sum_j b_j)\bar Q
+\sum_i a_i z_{t-i}z_{t-i}'
+\sum_j b_jQ_{t-j}
```

The correlation matrix is obtained by normalizing the diagonal elements of $Q_t$:

```math
R_t=
\mathrm{diag}(Q_t)^{-1/2}
Q_t
\mathrm{diag}(Q_t)^{-1/2}
```

The asymmetric DCC extension introduces a separate response to negative standardized innovations. Define:

```math
z_t^-=z_t\odot\mathbf 1(z_t<0),
\qquad
\bar N=\frac{1}{T}\sum_{t=1}^{T}z_t^-z_t^{-'}
```

The aDCC recursion becomes:

```math
\begin{aligned}
Q_t={}&
(1-\sum_i a_i-\sum_j b_j)\bar Q
-\sum_k\gamma_k\bar N\\
&+\sum_i a_i z_{t-i}z_{t-i}'
+\sum_j b_jQ_{t-j}
+\sum_k\gamma_k z_{t-k}^-z_{t-k}^{-'}
\end{aligned}
```

The engine estimates the DCC/aDCC likelihood separately from the marginal GARCH likelihood. It standardizes the marginal innovations, constructs the unconditional correlation and negative-shock moment matrices, filters the Q recursion, normalizes Q into R and evaluates the multivariate Gaussian or Student-t likelihood. The analytic DCC score is implemented through a reverse/adjoint recursion.

#### Rolling correlation: descriptive evidence

A rolling sample correlation with a 50-observation window was examined as a descriptive visualization. Adjacent estimates share 49 observations, so their serial dependence is partly mechanical. The ACF of the rolling-correlation series must therefore not be treated as independent evidence of a persistent conditional-correlation process.

<img width="679" height="645" alt="image" src="https://github.com/user-attachments/assets/6bb0fbd1-6dc9-41ba-8def-cfc4ff450443" />

*Figure 10. Rolling correlation using a 50-observation window. Overlap between adjacent windows induces mechanical serial dependence.*

#### DCC(1,1): Gaussian innovations

The reference DCC(1,1) estimates are:

| Parameter | Estimate | Standard error | p-value |
|---|---:|---:|---:|
| $\alpha$ | 0.0284 | 0.0363 | 0.4337 |
| $\beta$ | 0.000005 | 0.0008 | 0.9946 |

Neither parameter is statistically significant. The estimates do not provide evidence of a meaningful dynamic correlation update mechanism in this specification.

#### DCC(2,2): Student-t innovations

The expanded model produces:

| Parameter | Estimate | Standard error |
|---|---:|---:|
| $\alpha_1$ | 2.01 × 10⁻¹¹ | Not available |
| $\alpha_2$ | 3.63 × 10⁻⁹ | Not available |
| $\beta_1$ | 0.9886 | Not available |
| $\beta_2$ | 0.0105 | Not available |
| Degrees of freedom $\nu$ | 7.0844 | 0.8643 |

The p-value for the Student-t degrees of freedom is 2.47 × 10⁻¹⁶. Standard errors for the dynamic-correlation coefficients were unavailable because of identification and numerical-conditioning problems.

The ARCH update coefficients are effectively zero, while the GARCH coefficients sum to approximately 0.9991. This combination indicates an extremely persistent auxiliary correlation process with almost no response to new standardized innovations.

<img width="659" height="617" alt="image" src="https://github.com/user-attachments/assets/9bea318f-7609-4e31-be49-b214df1450b1" />

*Figure 11. Estimated DCC conditional correlation path.*

The rolling correlation exhibits visible local variation, but the parametric DCC estimates do not provide convincing evidence that these movements can be described by a reliably identified dynamic-correlation recursion. More complex specifications, including asymmetric variants, were also examined; increasing model complexity aggravated the identification problem.

#### Reconstructed conditional covariance

For the reported DCC(2,2) Student-t specification, the estimated conditional covariance matrix at observation $t=150$ is:

```math
\hat H_{150}=
\begin{pmatrix}
0.0002129&0.0001129\\
0.0001129&0.0115509
\end{pmatrix}
```

The implied conditional correlation at this observation is approximately 0.072. The matrix shows a substantial difference in marginal variance scales between the two series, while their contemporaneous linear dependence remains relatively weak.

### 8.10 / Joint Student-t distribution and Mahalanobis risk analysis

The estimated marginal volatilities and conditional correlation can be combined to reconstruct a joint conditional distribution of the two innovations.

The reported DCC(2,2) Student-t model estimates:

```math
\nu=7.0844
```

If $H_t$ denotes the covariance matrix of the bivariate Student-t innovation vector, the corresponding scale matrix is:

```math
S_t=\frac{\nu-2}{\nu}H_t
```

For a two-dimensional innovation vector $e_t$, the conditional density is:

```math
\begin{aligned}
f(e_t\mid\mathcal F_{t-1})
={}&
\frac{\Gamma((\nu+2)/2)}
{\Gamma(\nu/2)(\nu-2)\pi\sqrt{|H_t|}}\\
&\times
(
1+\frac{e_t'H_t^{-1}e_t}{\nu-2}
)^{-(\nu+2)/2}
\end{aligned}
```

This representation combines the estimated marginal conditional variances, their covariance and the heavy-tailed joint innovation distribution.

<img width="451" height="407" alt="image" src="https://github.com/user-attachments/assets/73eb8b6f-1a4b-4311-ba85-d5d35007bc61" />

*Figure 12. Conditional bivariate Student-t density reconstructed from the estimated covariance matrix at observation 150.*

#### Mahalanobis distance

The squared Mahalanobis distance measures the joint deviation of an observation from the conditional mean while accounting for the full covariance structure:

```math
D_t^2=e_t'H_t^{-1}e_t
```

For a covariance-standardized bivariate Student-t distribution:

```math
D_t^2\sim\frac{\nu-2}{\nu}\,2F_{2,\nu}
```

The corresponding 95% threshold is:

```math
q_{0.95}=
\frac{\nu-2}{\nu}\,
2F_{2,\nu;0.95}
```

This provides a multivariate reference for identifying observations with unusually large joint deviations, rather than examining extreme values in each marginal series independently.

<img width="711" height="631" alt="image" src="https://github.com/user-attachments/assets/0eb54e6a-46d0-4d3d-bf33-3ba5c264752d" />

*Figure 13. Joint 95% Mahalanobis region under the estimated covariance structure.*

<img width="392" height="348" alt="image" src="https://github.com/user-attachments/assets/fe4d82c5-b03b-4f2d-866f-f8c27f80ce4c" />

*Figure 14. Empirical squared Mahalanobis distances and comparison of the empirical distribution with the theoretical bivariate Student-t reference.*

The empirical distribution is concentrated around lower values and exhibits a longer upper tail. This analysis provides an additional way to examine joint extremes and the adequacy of the heavy-tailed multivariate representation.

### 8.11 / Empirical conclusions

The case study produces several distinct findings.

**1. Conditional volatility is the strongest marginal structure.** Both Shell returns and GRI log-differences exhibit highly significant ARCH effects. The extended GJR-GARCH specifications improve the likelihood relative to their constant-variance alternatives.

**2. The two processes have different volatility persistence.** The approximate persistence measure is about 0.926 for Shell and 0.696 for GRI. This is consistent with the slower decay of Shell volatility shocks.

**3. Negative shocks produce more persistent volatility responses in the fitted models.** For Shell, the initial negative-shock variance response is approximately 24.9% larger than the positive-shock response, and its half-life is five times longer. The GRI negative-shock half-life is also longer, although both responses decay relatively quickly. Individual GJR coefficients are not strongly significant, so the IRF asymmetry should be interpreted as a simulated feature of the fitted recursion rather than definitive coefficient-level evidence.

**4. Marginal filtering removes most detectable linear structure.** The VAR analysis of standardized innovations does not establish a robust additional predictive relationship. The negative GRI lag in the Shell equation is close to the 5% boundary and loses significance in VAR(4); adding further lags does not significantly improve the model.

**5. Dynamic correlation is not reliably identified.** The DCC(1,1) parameters are statistically insignificant. The expanded DCC(2,2) Student-t model produces near-zero ARCH updates, very high persistence and unavailable standard errors for the dynamic-correlation coefficients.

**6. The joint distribution remains useful for risk description.** The reconstructed covariance matrix and bivariate Student-t distribution provide a framework for analysing joint innovation risk and multivariate outliers, even though the evidence for time-varying correlation is weak.

Overall, the empirical structure is concentrated in the **marginal conditional variances**, rather than in a robust multivariate predictive or dynamic-correlation mechanism. The case study demonstrates both the capabilities of the engine and the numerical identification challenges that arise when more complex multivariate structures are introduced.

---

## 09 / Data availability and reproducibility

The repository contains an aligned daily level-data snapshot at:

- **case_study/shell_gri/data/dataset.csv**
- Columns: **date**, **shell**, **GRI**
- 1,041 level observations, from 31 January 2022 to 16 March 2026.
- 1,040 observations after taking first logarithmic differences.

The repository also contains the empirical workflow scripts and CSV files with the numerical model-comparison and impulse-response results reported in the coursework.

There are, however, several reproducibility qualifications:

- The original raw Shell and Daily GPR source files are not included.
- The current **00_prepare_data.R** script expects external files named **SHEL.UK.csv** and **GRI.xlsx**; the aligned **dataset.csv** snapshot is present separately. To run the pipeline from the committed snapshot, the preparation step must be adapted to read that file, or the original raw inputs must be placed at the paths expected by the script.
- The original saved **.rds** multistart objects are not included. The committed fitting script provides a re-estimation template with randomized starting values; it does not reproduce the original saved optimization objects byte-for-byte.
- The VAR analysis reported in the coursework used ancillary VAR routines that are not part of the supplied core GARCH engine source. VAR results are therefore documented as part of the empirical study, not advertised as a built-in engine function.
- The numerical tables in this section are transcribed from the completed coursework. The figures are crops of plots reproduced in that report, not newly generated model runs.

The case-study scripts are intended as a path-relative starting point for re-estimation once the corresponding data inputs and model configuration are available.

---

## 10 / Repository structure

The current repository is organized as source modules, technical notes and an empirical case study:

- **R/00_helpers.R** — helper functions and common utilities.
- **R/01_garch_estimator.R** — univariate ARMA-GARCH/GJR-GARCH likelihood and optimization.
- **R/02_garch_methods.R** — filtering, summaries, Monte Carlo forecasting and impulse-response functions.
- **R/03_dcc_estimator.R** — multivariate DCC/aDCC estimation and likelihood.
- **R/04_dcc_methods.R** — DCC filtering and Monte Carlo forecasting.
- **R/05_reparameterization.R** — natural-scale and optimizer-scale parameter transformations.
- **docs/architecture.md** — estimation architecture.
- **docs/optimization.md** — optimizer details.
- **docs/parameterization.md** — parameter constraints and transformations.
- **docs/reproducibility.md** — current reproducibility notes.
- **case_study/shell_gri/** — Shell–GRI preparation, marginal estimation, forecasts, IRF and DCC workflow.
- **case_study/shell_gri/data/** — aligned daily data snapshot and data notes.
- **case_study/shell_gri/results/** — reported coursework comparison tables.

The repository currently contains R source modules rather than a released CRAN package. It does not yet include a formal package DESCRIPTION/NAMESPACE setup or a committed automated test suite.

---

## 11 / Scope and limitations

The project is an actively developed research engine. The empirical case study is a demonstration on two selected daily processes, not a universal model of energy prices or geopolitical risk.

The results should be interpreted with the following limitations in mind:

- **Sample dependence:** the estimates describe the selected 2022–2026 sample and may not generalize to other periods or assets.
- **Model selection:** multistart estimation reduces dependence on a single initialization but does not prove that the global likelihood maximum has been found.
- **Asymmetry inference:** the GJR terms are included in the selected specifications, but their individual standard errors and p-values are not uniformly strong. Simulated asymmetric IRFs are conditional on the fitted parameter estimates.
- **Residual diagnostics:** the Shell squared-residual Ljung–Box result indicates some remaining second-moment dependence.
- **DCC identification:** the expanded DCC model has near-zero shock updates and lacks standard errors for its dynamic-correlation parameters. Its fitted correlation dynamics should not be treated as reliably established.
- **Causality:** neither the marginal GARCH estimates nor the residual VAR analysis establishes a causal effect of geopolitical risk on Shell returns.
- **Reproducibility:** raw input files and saved multistart objects are not included; the empirical workflow requires those materials or adaptation to the aligned dataset snapshot.

The empirical analysis is therefore best read as a demonstration of the estimation, filtering, simulation and multivariate-risk capabilities of the engine, including the cases where additional model complexity is not supported by the data.
