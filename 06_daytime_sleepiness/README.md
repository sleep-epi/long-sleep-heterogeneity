# 06_daytime_sleepiness

Code for the "Daytime sleepiness" part of "Statistical analysis": the binary
daytime-sleepiness exposure (UK Biobank field 1220, NHANES SLQ120), its
association with self-reported long sleep and the subclinical-burden index,
and its attenuation of the long-sleep mortality hazard in the UK Biobank.

## Files

- `sleepiness_associations.R`: association of sleepiness with long sleep
  and with the burden index, both cohorts.
- `sleepiness_mortality_attenuation.R`: UK Biobank only: attenuation of the
  long-sleep mortality hazard by sleepiness, using the same nested-model
  approach as the sleep regularity index analysis.
- `lib_sleepiness_cox.R`: shared Cox helper functions for the script above.
