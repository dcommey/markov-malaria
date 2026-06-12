# Markov Malaria Ghana

Code for a reproducible analysis of monthly malaria count regimes in Ashanti, Eastern, and Volta Regions of Ghana, 2016-2023.

The public repository excludes raw data, downloaded papers, generated outputs, and manuscript source files.

## Reproduce

Place the routine indicator CSV at `data/raw/mendeley/indicators_dataset.csv`, then run:

```bash
python3 scripts/inspect_downloaded_data.py
python3 scripts/run_routine_hmm_analysis.py
python3 scripts/run_corrected_analysis.py
python3 scripts/run_seasonal_regime_test.py
python3 scripts/make_figures.py
```
