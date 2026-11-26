# 05_proteomic_strata

Code for "Plasma proteomics" and the "Proteomics" and "Stratification" parts
of "Statistical analysis": the proteome-wide association of 2,922 plasma
proteins with self-reported long sleep, GO biological-process enrichment,
and the DDRTree + k-means stratification of 1,117 long sleepers into eight
proteomic strata. UK Biobank only.

## Files

- `protein_regression_and_enrichment.R`: per-protein regression against
  self-reported long sleep (FDR across 2,922 proteins), sex/age interaction
  tests, and GO enrichment via clusterProfiler.
- `ddrtree_kmeans_stratification.R`: DDRTree embedding of the 1,012
  long-sleep-associated proteins and k-means clustering into eight strata,
  with cluster-validity diagnostics.
- `stratum_protein_profiling.R`: per-stratum differential-protein analysis,
  GO enrichment, and between-strata correlation of protein profiles.
- `stratum_disease_models.R`: stratum-vs-disease Cox models (one-versus-
  rest and vs the 7–9 h reference) and local disease-prevalence by
  nearest-neighbour.

The scripts are listed in analysis order; each uses the previous one's
results.

## Stratum names

The eight strata are ordered by their lowest value on the embedding's first
dimension: GIU-MR, MIU-MMR, SPU-CR, ID-NpR, RLP, MID-NdR, GPD-BRR, IGD-RR.
`ddrtree_kmeans_stratification.R` computes this ordering from the clustering
output rather than hardcoding a name-to-cluster mapping.

The strata are numbered S1–S8 in ascending order of their mean value on the
same dimension. The two orders differ only in the positions of RLP and
MID-NdR (S5 is MID-NdR and S6 is RLP).

DDRTree requires the `monocle` package (not `monocle3`).
