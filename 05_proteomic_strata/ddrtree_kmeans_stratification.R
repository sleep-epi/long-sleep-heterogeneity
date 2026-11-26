# =============================================================================
# DDRTree embedding and k-means stratification of long sleepers' proteomic
# profiles, with cluster-validity diagnostics
#
# Implements the "Stratification" paragraph of the Methods subsection
# "Statistical analysis" (first half, up to the strata's definition and
# diagnostics; the disease-outcome half is implemented in
# stratum_disease_models.R):
#
#   "Stratification. Among the 1,117 long sleepers, the 1,012 long-sleep-
#   associated proteins were residualized on age, sex, ethnicity and body
#   mass index category, z-scored and embedded in two dimensions with
#   DDRTree. k-means clustering of the embedding, with k chosen by mean
#   silhouette width over 2-10, gave eight strata; across 100 random starts
#   the median adjusted Rand index was 0.981 (minimum 0.902), and a
#   one-nearest-neighbour classifier on the embedding recovered membership
#   with 99.6% accuracy. Strata were numbered S1-S8 in ascending order of
#   their mean value on the first dimension. Stratum assignment used
#   protein data only; burden, disease and enrichment results were examined
#   afterwards, and each stratum was then named by its protein, burden and
#   disease profile (Results). The risk terms in the names summarize
#   comparisons with all other long sleepers; they are descriptive labels,
#   not tested classifications."
#
# In code, the eight names are assigned in ascending order of each
# stratum's lowest value on the first DDRTree dimension; see README.md.
# The numbers S1-S8 follow the mean value on that dimension (step 5); the
# two orders differ only in the positions of RLP and MID-NdR.
#
# Input objects (analysis-ready; not included in this repository):
#   B      the analysis-ready base cohort used in 03_phenome_wide_disease/,
#          a list whose element base carries eid, Age, Sex, Race, BMI_3cat
#          and the long-sleep flag LS
#   PR     technically residualized protein values for all participants
#          with proteomics (eid plus one column per protein); output of
#          protein_regression_and_enrichment.R
#   assoc  per-protein long-sleep associations (outcome, FDR, ...), used
#          here only to pick the FDR < 0.05 protein set; output of
#          protein_regression_and_enrichment.R
#
# Output:
#   stratum_assignment.csv: one row per long sleeper: eid, dim1,
#                                   dim2, cluster (arbitrary k-means label),
#                                   stratum (the stratum name)
#   silhouette_by_k.csv: mean silhouette width for k = 2..10
#   cluster_validity_diagnostics.csv: mean silhouette of the saved
#                                   partition; ARI vs the saved partition
#                                   across 100 seeds (median, minimum, share
#                                   > 0.95); 1-NN leave-one-out accuracy
#   component1_intervals.csv: min/max/median/mean of the first DDRTree
#                                   dimension per stratum, ordered ascending
#                                   by the minimum, and the stratum number
#                                   (S1-S8, ascending by the mean)
# =============================================================================

suppressMessages({ library(data.table); library(monocle); library(cluster); library(mclust); library(FNN) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

# The eight strata, named in ascending order of their lowest value on the
# first DDRTree dimension (see header comment and README.md).
STRATUM_NAMES <- c("GIU-MR", "MIU-MMR", "SPU-CR", "ID-NpR", "RLP", "MID-NdR", "GPD-BRR", "IGD-RR")

# -----------------------------------------------------------------------------
# 0. The 1,117 long sleepers and their 1,012 long-sleep-associated proteins
# -----------------------------------------------------------------------------
base <- B$base
assoc <- as.data.table(assoc)
sig_proteins <- assoc[FDR < .05, outcome]
cat(sprintf("[input] %d long-sleep-associated proteins (FDR < 0.05)\n", length(sig_proteins)))

RESID_COVS <- c("Age", "Sex", "Race", "BMI_3cat")
stopifnot(all(RESID_COVS %in% names(base)))

ls_eid <- base[LS == "long", eid]
d <- merge(PR[eid %in% ls_eid, c("eid", sig_proteins), with = FALSE], base[eid %in% ls_eid, c("eid", RESID_COVS), with = FALSE], by = "eid")
stopifnot(nrow(d) == 1117)

# -----------------------------------------------------------------------------
# 1. Residualize each protein on age, sex, ethnicity and BMI category, then
#    z-score ("residualized on age, sex, ethnicity and body mass index
#    category, z-scored")
# -----------------------------------------------------------------------------
residualize_demographic <- function(colname, d) {
  y <- d[[colname]]; ok <- complete.cases(d[, ..RESID_COVS]) & !is.na(y)
  fit <- lm(as.formula(paste("y ~", paste(RESID_COVS, collapse = " + "))), data = d[ok, ])
  r <- rep(NA_real_, nrow(d)); r[ok] <- residuals(fit); r
}

cat("[step 1] residualizing 1,012 proteins on age, sex, ethnicity, BMI category\n")
resid_mat <- sapply(sig_proteins, residualize_demographic, d = d)
resid_z <- scale(resid_mat)   # z-score each protein across the 1,117 long sleepers
stopifnot(!anyNA(resid_z))    # DDRTree requires a complete matrix

# -----------------------------------------------------------------------------
# 2. DDRTree embedding into two dimensions
# -----------------------------------------------------------------------------
cat("[step 2] DDRTree embedding (monocle::reduceDimension)\n")
expr_mat <- t(resid_z)   # monocle expects features (proteins) in rows, samples in columns
cds <- newCellDataSet(expr_mat, expressionFamily = gaussianff())
set.seed(123)
cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree", norm_method = "none", pseudo_expr = 0)
coords <- t(reducedDimS(cds)); colnames(coords) <- c("dim1", "dim2")
CL <- data.table(eid = d$eid, dim1 = coords[, "dim1"], dim2 = coords[, "dim2"])

# -----------------------------------------------------------------------------
# 3. k-means clustering: k chosen by mean silhouette width over 2-10
# -----------------------------------------------------------------------------
cat("[step 3] k-means, k = 2..10, mean silhouette width\n")
xy <- as.matrix(CL[, .(dim1, dim2)]); dd <- dist(xy)
sil_by_k <- rbindlist(lapply(2:10, function(k) {
  set.seed(123)
  km <- kmeans(xy, centers = k, nstart = 25)
  data.table(k = k, mean_silhouette = mean(silhouette(km$cluster, dd)[, "sil_width"]))
}))
fwrite(sil_by_k, "silhouette_by_k.csv")
best_k <- sil_by_k[which.max(mean_silhouette), k]
cat(sprintf("[result] best k = %d (mean silhouette %.3f)\n", best_k, sil_by_k[k == best_k, mean_silhouette]))
if (best_k != 8) stop(sprintf("Mean silhouette selected k = %d, not 8; see silhouette_by_k.csv.", best_k))

# Final partition at the chosen k. This is "the saved partition" referred to
# throughout the rest of this folder's scripts.
set.seed(123)
km_final <- kmeans(xy, centers = best_k, nstart = 25)
CL[, cluster := km_final$cluster]

# -----------------------------------------------------------------------------
# 4. Order strata by their lowest value on the first DDRTree dimension, and
#    assign the stratum names
# -----------------------------------------------------------------------------
dim1_min <- CL[, .(dim1_min = min(dim1)), by = cluster][order(dim1_min)]
dim1_min[, stratum := STRATUM_NAMES]
CL[, stratum := dim1_min$stratum[match(cluster, dim1_min$cluster)]]
CL[, stratum := factor(stratum, levels = STRATUM_NAMES)]
fwrite(CL, "stratum_assignment.csv")
cat("[result] stratum sizes:\n"); print(table(CL$stratum))

# -----------------------------------------------------------------------------
# 5. Cluster-validity diagnostics on the saved partition: mean silhouette;
#    stability (adjusted Rand index vs the saved partition across 100 random
#    k-means seeds); separability (1-nearest-neighbour leave-one-out
#    accuracy); and the per-stratum interval on the first DDRTree dimension,
#    with the stratum number (S1-S8 in ascending order of the mean)
# -----------------------------------------------------------------------------
cat("[step 5] cluster-validity diagnostics\n")
lab <- CL$cluster
sil <- mean(silhouette(lab, dd)[, 3])

set.seed(20261005); seeds <- sample.int(1e6, 100)
ari <- vapply(seeds, function(s) {
  set.seed(s)
  adjustedRandIndex(kmeans(xy, centers = best_k, nstart = 25)$cluster, lab)
}, numeric(1))

nn1 <- get.knn(xy, k = 1)$nn.index[, 1]
acc <- mean(lab[nn1] == lab)

diag <- data.table(
  metric = c("mean silhouette of the saved partition (2-D coordinates)",
             "ARI vs saved partition, k-means k = 8, nstart = 25, 100 seeds: median",
             "ARI: minimum", "ARI: share of seeds with ARI > 0.95",
             "1-NN leave-one-out accuracy on the 2-D coordinates"),
  value = c(round(sil, 3), round(median(ari), 3), round(min(ari), 3), round(mean(ari > .95), 2), round(acc, 4)))
fwrite(diag, "cluster_validity_diagnostics.csv")
print(diag)

iv <- CL[, .(n = .N, dim1_min = min(dim1), dim1_max = max(dim1), dim1_median = median(dim1),
             dim1_mean = mean(dim1)), by = stratum][order(dim1_min)]
iv[, number := paste0("S", rank(dim1_mean))]
fwrite(iv, "component1_intervals.csv")
print(iv)
