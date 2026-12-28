# Optimization layer

The optimizer is deliberately separated from the model specification and likelihood recursion. The same ARMA-GARCH likelihood can be maximized by GD, SPSA, or BFGS without changing the model equations.

All univariate optimizers work in an unconstrained coordinate vector. On each likelihood evaluation, the vector is unpacked and passed through `reparametrization()` to obtain admissible natural-scale parameters.

## 1. Gradient descent (GD)

The GD implementation uses a Nesterov-style look-ahead point and a momentum update:

```text
theta_lookahead = theta_old + inert * velocity_old
gradient        = score(theta_lookahead)

velocity_new = inert * velocity_old + learning_rate * gradient
theta_new    = theta_old + velocity_new
```

The learning rate is adaptive by coordinate. When the sign of a coordinate's gradient agrees with its previous sign, its learning rate is multiplied by `eta_plus`; otherwise it is multiplied by `eta_minus`. Each coordinate's rate is capped at 1.

The gradient is numerical or analytic, depending on `specs$gradient` and the selected likelihood branch.

Stopping conditions:
- Maximum absolute parameter change below `convergence`.
- Relative log-likelihood change below `convergence_ll`.
- Maximum iteration count reached.

## 2. Simultaneous perturbation (SPSA)

SPSA estimates the gradient direction from two likelihood evaluations, regardless of parameter dimension.

Let `delta` be a random vector whose coordinates are independently sampled from {-1, +1}. The implementation uses:

```text
g_hat = [ L(theta + c[k] * delta) - L(theta - c[k] * delta) ]
        / (2 * c[k]) * delta * parameter_count
```

The schedules are:

```text
c[k] = eps / k^0.166
a[k] = learning_rate / (k + 0.1 * iterations)^0.602

theta_new = theta_old + a[k] * g_hat
```

The final optimizer vector is the coordinate-wise mean of the last `mean_last` iterates. A numerical Hessian and the parameter-map Jacobian are then used for post-estimation covariance calculations.

## 3. BFGS

BFGS uses a quasi-Newton inverse-Hessian approximation. The initial matrix is the identity matrix.

At each iteration:
1. Construct an ascent direction from the inverse-Hessian approximation and the score.
2. Reset the approximation to the identity if the proposed direction is non-finite or is not an ascent direction.
3. Find an acceptable step length with a bracketing phase and a zoom phase.
4. Enforce the strong Wolfe conditions for the negative log-likelihood.
5. Accept the candidate and update the inverse-Hessian approximation.
6. Check parameter change, relative likelihood change, and gradient norm.

The line search uses `c1` and `c2` and is implemented directly in the estimator; it is not delegated to an external optimizer package.

## 4. Gradient availability

| Likelihood | Numerical gradient | Analytic gradient |
|---|---|---|
| Symmetric Gaussian GARCH (empty GJR block) | Yes | Yes |
| Symmetric Student-t GARCH (empty GJR block) | Yes | Yes |
| GJR-GARCH, Gaussian or Student-t | Yes | Not implemented in the current score recursion |
| Hansen skewed-t GARCH | Yes | Not implemented in the supplied routine |
| DCC Gaussian | Yes | Yes |
| DCC multivariate Student-t | Yes | Yes |

For the DCC analytic gradient, the code differentiates the correlation recursion using a reverse/adjoint pass through the Q matrices, including the asymmetric gamma block. DCC supports GD and BFGS; SPSA is only implemented in the univariate GARCH estimator.

**Important GJR limitation:** the current analytic univariate GARCH score does not contain derivatives for the GJR coefficients. Use `gradient = "numeric"` whenever `start_GJR` is non-empty, even when the innovation density is Gaussian or Student-t.

## 5. Parameter constraints and covariance mapping

The estimator uses transformations to prevent the optimizer from proposing inadmissible natural parameters. For example, the univariate variance persistence terms are mapped so that:

```text
sum(alpha) + sum(beta) + 0.5 * sum(GJR) < 1
```

After optimization, the engine computes a finite-difference Hessian in optimizer coordinates and a finite-difference Jacobian of the parameter mapping. The covariance matrix is transformed to the natural parameter scale:

```text
Cov(natural parameters) =
    J * inverse(-Hessian of log-likelihood) * transpose(J)
```

A singular Hessian can make the covariance matrix unavailable; the likelihood estimate itself and post-estimation filtering remain separate from this inference step.

## Practical estimation notes

- Use multiple starting values where the likelihood may have local optima.
- Compare optimizer traces and final likelihoods rather than relying on a single initialization.
- Check that the filtered conditional variances remain finite and strictly positive.
- Treat numerical Hessian results cautiously when parameters are weakly identified or lie near transformation boundaries.
- Compare nested specifications with likelihood-ratio tests and information criteria, alongside residual diagnostics.
