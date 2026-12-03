# ICSR Disproportionality Analysis (ROR & ROR05)

Reproducible R pipeline for ICSR cleaning, deduplication, and disproportionality signal detection using Reporting Odds Ratio (ROR) and its 95% lower bound (ROR05).

## Steps
1. Drug normalization
2. Date parsing
3. Deduplication
4. Signal detection

## Requirements
* Input data frame 'df' with 'case_id', 'version', 'suspect_drug', 'reaction_pt', date fields, 'country', 'patient_age', and 'patient_sex'
* R packages: 'tidyverse', 'lubridate'
