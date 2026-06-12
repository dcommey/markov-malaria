# Scoping Notes

## Preferred Title

**Seasonality, COVID-Period Disruption, and Hidden Markov Regimes in Monthly Malaria Counts from Three Ghanaian Regions, 2016-2023**

## Target Journal

**Spatial and Spatio-temporal Epidemiology** (Elsevier). The paper should be positioned as a corrected spatio-temporal infectious disease surveillance modelling study: HMM regimes are evaluated against seasonal, trend, and COVID-period baselines, not treated as automatically valid national malaria incidence regimes.

## Backup Title If DHS Is the Main Dataset

**Markovian Modelling of Regional Malaria Burden Transitions in Ghana, 2014-2022**

## Stronger Title If Broader Monthly DHIMS Data Are Available

**Hidden Markov Modelling of Regional Malaria Burden Dynamics in Ghana**

## Current Data Status

The manually supplied routine indicator CSV gives monthly malaria, HIV, TB, COVID-period, and post-COVID-time records for Ashanti, Eastern, and Volta from January 2016 through December 2023. This is enough for a monthly regime analysis in three regions, but not enough for a national all-region or district-level HMM.

## Main Research Questions

1. What burden states characterize malaria prevalence/incidence across Ghanaian regions or districts?
2. How persistent are high-burden states?
3. Which regions show recurring or persistent high malaria burden?
4. Are intervention, household, environmental, or health-system variables associated with transitions into or out of high-burden states?
5. What is the implied long-run distribution of burden states?

## Minimum Viable Analysis

1. Download DHS API indicator data for Ghana malaria prevalence and ITN indicators.
2. Build region-year panel from 2014, 2016, 2019, and 2022 survey waves.
3. Classify regional malaria burden into states using quantiles or clinically/policy-meaningful cutoffs.
4. Estimate transition matrices between survey waves.
5. Report persistence, state occupancy, and long-run/stationary distributions.

## Strong Analysis

1. Use the monthly routine indicator panel for Ashanti, Eastern, and Volta.
2. Fit two- or three-state hidden Markov models to malaria counts, with region effects and seasonality.
3. Estimate regime duration, transition probabilities, seasonal effects, and post-COVID-period shifts.
4. Compare HMM against simpler Markov-chain and seasonal time-series baselines.
5. Add population denominators if available so count regimes can be checked against incidence-rate regimes.

## Notes On Claims

With DHS/MIS, we are observing repeated cross-sections. We can model transitions in **regional burden states**, not transitions in the same child or household over time.
