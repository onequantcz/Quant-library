# Parameter transformations

The likelihood optimizers operate in an unconstrained parameter space. The GARCH implementation uses transformations including:

- AR and MA coefficients: hyperbolic tangent maps raw values into (-1, 1).
- Variance intercept: exponential transformation enforces a positive omega.
- Persistence coefficients: a softmax-like normalization maps ARCH, GARCH and GJR masses to a feasible region.
- Student-t degrees of freedom: `df = 2 + exp(raw_df)` ensures finite variance.
- Hansen skewness: hyperbolic tangent maps the raw parameter into (-1, 1).

The asymmetric variance term is driven by negative innovations. DCC uses a corresponding constrained parameterization for ARCH, GARCH and optional asymmetry coefficients; the asymmetric intercept correction is computed from the sample standardized innovations.

The precise transformations are implemented in `GARCH_estimator()`, `DCC_estimator()` and `inverse_reparametrization()`. For reproducibility, save the full `specs` object alongside every estimated model.
