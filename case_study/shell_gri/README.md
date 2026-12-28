# Shell–GRI: empirical case study

This case study applies the custom engine to daily Shell PLC prices and the Daily Geopolitical Risk Index (GPR/GRI).

## Data

Raw input files are intentionally not bundled. See `data/raw/README.md` for expected file names and columns. The original coursework used Shell daily prices and the Daily GPR index, with 1,040 aligned observations in the reported estimation sample.

## Workflow

1. `00_prepare_data.R` aligns the two sources by date and calculates log returns for Shell and log differences for GRI.
2. `01_fit_marginal_models.R` estimates the nested marginal specifications using randomized natural-scale starting points and the engine's `multistart()` selector:
   - Shell: ARMA(0,0)-GARCH(0,0) versus ARMA(0,0)-GJR-GARCH(2,2).
   - GRI: ARMA(1,1)-GARCH(0,0) versus ARMA(1,1)-GJR-GARCH(2,2).
3. `02_forecasts_and_irf.R` creates Monte Carlo forecasts and compares positive and negative volatility shocks.
4. `03_dcc_analysis.R` estimates standard DCC and asymmetric DCC from the standardized marginal innovations.

The scripts provide a clean, path-independent reproduction template. The course paper's originally saved `.rds` multistart objects and raw source data were not included in the upload, so the exact numerical estimates in the paper are reported as historical coursework results in the root README; the scripts will re-estimate models once the raw inputs are supplied.

## Scope

The coursework also contains VAR analysis of standardized residuals. The VAR implementation was not part of the supplied GARCH-engine source file, so it is described as an ancillary analysis rather than presented as a feature of this repository.
