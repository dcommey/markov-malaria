# Data Sources

## Highest-Value Sources

### DHS/MIS Ghana microdata

Use for survey-wave analysis of child malaria prevalence, intervention coverage, and household/community covariates.

Relevant waves:

- 2014 Ghana DHS
- 2016 Ghana Malaria Indicator Survey
- 2019 Ghana Malaria Indicator Survey
- 2022 Ghana DHS

Strengths:

- Malaria RDT and microscopy among children age 6-59 months.
- ITN ownership/use, household wealth, rural/urban residence, child age/sex, anemia, and region.
- Geospatial covariate files exist for environmental covariates.

Constraint:

- Microdata requires DHS/Ghana Statistical Service registration and project approval. Access is free for legitimate research, but not anonymous.

### DHS API indicator data

Use for quick regional/national prevalence trends before microdata access.

Key indicators:

- `ML_PMAL_C_RDT`: malaria prevalence by RDT.
- `ML_PMAL_C_MSY`: malaria prevalence by microscopy.
- `ML_NETC_C_ITN`: children under 5 who slept under an ITN.
- `ML_NETP_H_IT2`: households with at least one ITN for every two persons.
- `ML_HEMO_C_HL8`: children with hemoglobin lower than 8.0 g/dl.

### Ghana DHIMS/DHIS2 routine data

Use for true monthly Markov/HMM disease-regime analysis.

Constraint:

- National district-level DHIMS/DHIS2 data usually require Ghana Health Service or National Malaria Elimination Programme access.
- The manually supplied Mendeley-style CSV is present at `data/raw/mendeley/indicators_dataset.csv`. It contains monthly malaria, HIV, and TB cases across Ashanti, Eastern, and Volta Regions from January 2016 to December 2023.
- The CSV does not include population denominators, all Ghanaian regions, or district-level geography.

### WHO World Malaria Report and GHO

Use for national context, validation, burden estimates, confirmed cases, mortality, and intervention coverage.

Downloaded files should include:

- Ghana country profile.
- World Malaria Report annex Excel files.

### Malaria Atlas Project

Use for modelled prevalence/incidence/mortality surfaces and as a supporting data source for spatial burden classification.

Constraint:

- Some workflows are easiest through the `malariaAtlas` R package. This project records MAP as a target source, but raw raster extraction may require a separate geospatial step.

## Data-Driven Scope Rules

- **DHS only:** regional burden-state transitions across survey waves; avoid claiming individual longitudinal transitions.
- **DHS plus geospatial covariates:** regional or cluster-level burden-state analysis with environmental predictors.
- **Current monthly routine CSV:** hidden Markov/regime-switching analysis for Ashanti, Eastern, and Volta count regimes.
- **Broader monthly DHIMS data:** hidden Markov/regime-switching analysis of national regional or district-month malaria burden.
- **Monthly routine data plus climate:** HMM with rainfall/temperature covariates or transition regression.
