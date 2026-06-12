# Corrected Analysis Report

This report addresses the main technical corrections raised in the referee-style critique.

## Corrections Implemented

- Added one-state Gaussian and seasonal/trend/COVID Gaussian baselines.
- Explicitly reports AIC and BIC disagreement instead of hiding it.
- Added seasonality diagnostics by decoded state and month of year.
- Added COVID-period state-occupancy diagnostics.
- Added block-bootstrap uncertainty intervals for two-state HMM quantities.
- Added state-separation metrics and posterior decoding confidence.
- Added in-sample one-step filtered PIT diagnostics as a goodness-of-fit screen.
- Corrected count-scale interpretation: `exp(mu)` is a lognormal median, and `exp(mu + sigma^2/2)` is the lognormal mean.

## Main Findings After Correction

- Ashanti: AIC selects `seasonal_trend_covid_gaussian`; BIC selects `seasonal_trend_covid_gaussian`.
- Eastern: AIC selects `seasonal_trend_covid_gaussian`; BIC selects `seasonal_trend_covid_gaussian`.
- Volta: AIC selects `seasonal_trend_covid_gaussian`; BIC selects `seasonal_trend_covid_gaussian`.

## Generated Outputs

- `results/tables/corrected_model_comparison.csv`
- `results/tables/hmm_bootstrap_uncertainty.csv`
- `results/tables/hmm_state_separation.csv`
- `results/tables/hmm_seasonality_by_month.csv`
- `results/tables/hmm_covid_period_diagnostics.csv`
- `results/tables/hmm_pseudo_residual_diagnostics.csv`
- `data/processed/routine_hmm_corrected_decoded_states.csv`
- `results/figures/hmm_high_state_by_month.svg`
