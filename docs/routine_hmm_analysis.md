# Routine HMM Analysis Summary

This exploratory HMM summary is superseded for interpretation by `docs/corrected_analysis_report.md`, which adds seasonal/trend/COVID baselines, uncertainty intervals, and diagnostics.

Data source: Issah Seidu, `Indicators Data`, Mendeley Data, Version 1, DOI `10.17632/r3c3cr7x6g.1`, published 11 May 2026.

## Model Scope

- Input: monthly malaria case counts for Ashanti, Eastern, and Volta from January 2016 through December 2023.
- Model: separate univariate Gaussian HMMs fit to log monthly malaria counts for each region.
- Model selection: 2-state and 3-state models compared by BIC within each region.
- Interpretation: regimes are monthly count regimes, not incidence regimes, because population denominators are not in the dataset.

## Selected Models

| Region | Selected states |
| --- | ---: |
| Ashanti | 2 |
| Eastern | 2 |
| Volta | 2 |

## Model Selection

| Region | States | Log likelihood | AIC | BIC |
| --- | ---: | ---: | ---: | ---: |
| Ashanti | 2 | 54.052983 | -94.105967 | -76.15553 |
| Ashanti | 3 | 65.015711 | -102.031423 | -66.130548 |
| Eastern | 2 | 28.764427 | -43.528853 | -25.578416 |
| Eastern | 3 | 38.77182 | -49.543639 | -13.642765 |
| Volta | 2 | -10.534759 | 35.069518 | 53.019956 |
| Volta | 3 | 1.619924 | 24.760151 | 60.661026 |

## Decoded State Occupancy

| Region | State | Months | Share |
| --- | --- | ---: | ---: |
| Ashanti | higher | 29 | 0.302083 |
| Ashanti | lower | 67 | 0.697917 |
| Eastern | higher | 54 | 0.5625 |
| Eastern | lower | 42 | 0.4375 |
| Volta | higher | 51 | 0.53125 |
| Volta | lower | 45 | 0.46875 |

## Outputs

- `results/tables/hmm_model_selection.csv`
- `results/tables/hmm_state_parameters.csv`
- `results/tables/hmm_transition_matrices.csv`
- `results/tables/hmm_decoded_state_occupancy.csv`
- `data/processed/routine_hmm_decoded_states.csv`
- `results/figures/routine_hmm_decoded_states.svg`
