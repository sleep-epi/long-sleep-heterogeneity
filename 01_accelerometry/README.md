# 01_accelerometry

Code for the accelerometer-derived (GGIR/HDCZA) analyses: the
"Accelerometry" data-processing subsection, and the "Accelerometry" and
"Sleep regularity and disease" parts of "Statistical analysis". Covers the
UK Biobank (Axivity AX3) and NHANES 2011–2014 (ActiGraph GT3X+) sub-studies,
plus the NHANES sensitivity analyses for self-reported long sleep.

GGIR itself (sleep-period detection, the sleep regularity index) is not
re-implemented here; this folder starts from the person-level GGIR summary
output.

## Files

- `accelerometer_measure_comparison.R`: standardized mean differences
  between long sleepers and the 7–9 h group across 18 accelerometer
  measures, replication across cohorts, and burden-index regression.
- `recovery_bootstrap.R`: bootstrap CI for the share of the reported
  duration difference captured by accelerometry.
- `regularity_dose_response.R`: regularity and night-to-night variability
  modelled against reported sleep duration in 1-h bins.
- `nhanes_dose_response.R`: covariate-sensitivity check for the above in
  NHANES.
- `nhanes_sensitivity.R`: sensitivity analyses for the subjective
  long-sleep associations under alternative cycle/threshold/covariate
  choices.
- `sri_subclinical_and_mortality.R`: sleep regularity index (SRI) with the
  10 indicators, the burden index and mortality, both cohorts.
- `sri_mortality_attenuation.R`: sleep regularity index (SRI) vs 242
  incident-disease outcomes and mortality attenuation, UK Biobank only.

The accelerometer measure dictionary is provided in
`data/objective_sleep_metric_dictionary.csv`.
