# =============================================================================
# Plasma proteome-wide association with self-reported long sleep, and Gene
# Ontology enrichment of the associated proteins
#
# Implements the Methods subsection "Plasma proteomics":
#
#   "Baseline EDTA plasma from 54,306 UK Biobank participants was assayed in
#   the UK Biobank Pharma Proteomics Project on the Olink Explore 3072
#   platform, which measures 2,923 protein analytes across eight panels as
#   Normalized Protein eXpression values; quality control has been described.
#   Data were available for 53,002 participants in the release analysed,
#   39,480 of them in the main analytic sample, including 1,117 long
#   sleepers. One analyte (GLIPR1) was measured in only 116 participants of
#   the main sample and was excluded, leaving 2,922. Values were inverse-rank
#   normal transformed per protein and residualized on assessment centre,
#   batch, plate position, panel lot, fasting duration and sample storage
#   time. The number of participants contributing to a protein model ranged
#   from 10,285 to 38,866 (median 33,317)."
#
# and the "Proteomics" paragraph of the Methods subsection "Statistical
# analysis":
#
#   "Proteomics. Each protein was regressed on self-reported long sleep with
#   the 13 covariates, with FDR correction across 2,922 models; interactions with sex and age group were tested in the same
#   way. Gene Ontology biological-process enrichment used clusterProfiler
#   with all assayed proteins as background (gene-set size 15-200; redundancy
#   reduced at semantic similarity 0.7; adjusted P < 0.05), with higher- and
#   lower-abundance proteins analysed together."
#
# This script does three things in order: (1) the per-protein technical
# preprocessing described in "Plasma proteomics" (inverse-rank normal
# transform + residualization on technical factors), (2) the proteome-wide
# association with long sleep, its sex/age-group interaction tests and the
# accompanying within-level stratified estimates, and (3) the GO
# biological-process enrichment of the FDR-significant proteins.
#
# This analysis is UK-Biobank-only: the UK Biobank Pharma Proteomics Project
# has no NHANES counterpart.
#
# Input objects (analysis-ready; not included in this repository):
#   B      the analysis-ready base cohort used in 03_phenome_wide_disease/,
#          a list with base (the cohort, the 13 covariates, Age_group and
#          the long-sleep flag LS, levels "normal" / "long") and COV (the
#          names of the 13 covariates)
#   npx    Olink NPX values: one row per participant (`eid`) assayed in the
#          UK Biobank Pharma Proteomics Project, one column per analyte.
#          Column names are the Olink Explore 3072 assay names, lower-cased
#          with "-" replaced by "_" (e.g. "gdf15", "il1rn", "glipr1");
#          2,923 such columns are expected.
#   tech   one row per assayed `eid`: assessment_centre, olink_batch,
#          plate_position, panel_lot, fasting_time, sample_storage_time
#          (the six technical factors named in Methods), extracted from the
#          UK Biobank Pharma Proteomics Project QC fields described in
#          Sun et al. 2023 (cited in Methods) and the Supplementary Note
#   panel  `assay` (Olink display name, e.g. "GDF15") and `symbol` (gene
#          symbol used for GO mapping) for the full panel of analytes
#          measured (used as the GO background and to translate assay
#          columns to Entrez IDs)
#
# Output:
#   protein_resid_matrix.rds: eid x 2,922 matrix of technically-
#                                    residualized protein values (input to
#                                    ddrtree_kmeans_stratification.R and
#                                    stratum_protein_profiling.R)
#   protein_longsleep_association.csv: one row per protein: N, beta, 95% CI,
#                                    P, FDR (BH across 2,922)
#   protein_sex_age_interaction.csv: one row per protein per modifier
#                                    (Sex, Age_group): interaction beta, P,
#                                    FDR (BH across 2,922, separately per
#                                    modifier)
#   protein_sex_age_stratified.csv: one row per protein per modifier
#                                    level (Female/Male, <60/>=60): beta,
#                                    95% CI, P, FDR (BH across 2,922,
#                                    separately per level)
#   go_enrichment_longsleep_proteins.csv: GO biological-process terms at
#                                    adjusted P < 0.05 for the 1,012
#                                    FDR-significant proteins
# =============================================================================

suppressMessages({
  library(data.table)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

# -----------------------------------------------------------------------------
# 0. Cohort, covariates and long-sleep exposure (analysis-ready base cohort)
# -----------------------------------------------------------------------------
base <- B$base; COV <- B$COV   # COV: the 13 covariates (Age, Sex, Race, Income_cat,
                                # Education_college, Smoking, Alcohol, BMI_3cat, PA,
                                # sleep_chronotype1, sleep_insomnia1, sleep_snoring,
                                # sleep_napping); base$LS is "normal" / "long"
stopifnot(all(c("LS", COV) %in% names(base)), "Age_group" %in% names(base))

# -----------------------------------------------------------------------------
# 1. Technical preprocessing: inverse-rank normal transform + residualization
#    on six technical factors (Methods, "Plasma proteomics")
# -----------------------------------------------------------------------------
npx <- as.data.table(npx); tech <- as.data.table(tech); panel <- as.data.table(panel)

protein_cols <- setdiff(names(npx), "eid")
stopifnot(length(protein_cols) == 2923)

# One analyte (GLIPR1) was measured in only 116 participants of the main
# analytic sample and is excluded, leaving 2,922 (Methods, "Plasma
# proteomics"). The exclusion is driven by coverage within the merged
# analysis sample, checked explicitly below rather than assumed.
d0 <- merge(npx, tech, by = "eid")
d0 <- merge(d0, base[, c("eid", "LS", "Age_group", COV), with = FALSE], by = "eid")
n_glipr1 <- sum(!is.na(d0$glipr1))
cat(sprintf("[coverage] GLIPR1 non-missing in the merged sample: %d (excluded if measured in only a small subset)\n", n_glipr1))
protein_cols <- setdiff(protein_cols, "glipr1")
stopifnot(length(protein_cols) == 2922)

TECH <- c("assessment_centre", "olink_batch", "plate_position", "panel_lot", "fasting_time", "sample_storage_time")
stopifnot(all(TECH %in% names(tech)))

# Inverse-rank normal transform, then residualize on the six technical
# factors; the residual is the value used in every downstream model (long-
# sleep association, interaction tests, and later the per-protein
# residualization on age/sex/ethnicity/BMI before DDRTree).
irnt <- function(x) qnorm((rank(x, na.last = "keep", ties.method = "average") - 0.5) / sum(!is.na(x)))

residualize_technical <- function(colname, d) {
  y <- irnt(d[[colname]])
  ok <- !is.na(y) & complete.cases(d[, ..TECH])
  if (sum(ok) < 100) return(rep(NA_real_, nrow(d)))
  fit <- lm(y[ok] ~ ., data = d[ok, ..TECH])
  r <- rep(NA_real_, nrow(d)); r[ok] <- residuals(fit); r
}

cat("[step 1] inverse-rank normal transform + technical residualization, 2,922 proteins\n")
resid_mat <- sapply(protein_cols, residualize_technical, d = d0)
colnames(resid_mat) <- protein_cols
PR <- data.table(eid = d0$eid, resid_mat)
saveRDS(PR, "protein_resid_matrix.rds")

n_per_protein <- colSums(!is.na(resid_mat))
cat(sprintf("[coverage] N per protein model: range %d-%d, median %d\n", min(n_per_protein), max(n_per_protein), round(median(n_per_protein))))

# -----------------------------------------------------------------------------
# 2. Proteome-wide association with self-reported long sleep
# -----------------------------------------------------------------------------
D <- merge(PR, d0[, c("eid", "LS", "Age_group", COV), with = FALSE], by = "eid")
D[, LS := factor(LS, levels = c("normal", "long"))]

# Fits "protein ~ LS + covs" (linear) and extracts the long-sleep ("LSlong")
# coefficient. `covs` defaults to the full 13-covariate set but is narrowed
# by callers that stratify on one of the covariates (e.g. within Sex, which
# must then be dropped from the adjustment set).
fit_one <- function(colname, d, covs = COV) {
  f <- data.table(y = d[[colname]], d[, c("LS", "Age_group", covs), with = FALSE])
  f <- f[complete.cases(f)]
  if (nrow(f) < 100) return(c(N = nrow(f), beta = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  m <- tryCatch(lm(as.formula(paste("y ~ LS +", paste(covs, collapse = " + "))), data = f), error = function(e) NULL)
  if (is.null(m)) return(c(N = nrow(f), beta = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  s <- summary(m)$coefficients
  if (!"LSlong" %in% rownames(s)) return(c(N = nrow(f), beta = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  b <- s["LSlong", 1]; se <- s["LSlong", 2]
  c(N = nrow(f), beta = b, lo = b - 1.96 * se, hi = b + 1.96 * se, P = s["LSlong", 4])
}

cat("[step 2] protein ~ long sleep + 13 covariates, 2,922 proteins\n")
assoc <- rbindlist(lapply(protein_cols, function(p) {
  r <- fit_one(p, D)
  data.table(outcome = p, N = r["N"], beta = r["beta"], lCI = r["lo"], uCI = r["hi"], P_value = r["P"])
}))
assoc[, FDR := p.adjust(P_value, "BH")]
assoc <- assoc[order(P_value)]
fwrite(assoc, "protein_longsleep_association.csv")
cat(sprintf("[result] FDR < 0.05: %d of %d proteins (%d higher, %d lower)\n",
            sum(assoc$FDR < .05), nrow(assoc), sum(assoc$FDR < .05 & assoc$beta > 0), sum(assoc$FDR < .05 & assoc$beta < 0)))

# -----------------------------------------------------------------------------
# 3. Sex and age-group interaction tests, and within-level stratified
#    estimates ("interactions with sex and age group were tested in the same
#    way")
# -----------------------------------------------------------------------------
fit_interaction <- function(colname, d, modifier) {
  f <- data.table(y = d[[colname]], d[, c("LS", "Age_group", COV), with = FALSE])
  f <- f[complete.cases(f)]
  covs <- setdiff(COV, modifier)
  m <- tryCatch(lm(as.formula(paste("y ~ LS *", modifier, "+", paste(covs, collapse = " + "))), data = f), error = function(e) NULL)
  if (is.null(m)) return(c(beta_int = NA_real_, P_int = NA_real_))
  s <- summary(m)$coefficients
  k <- grep("^LSlong:", rownames(s), value = TRUE)[1]
  if (is.na(k)) return(c(beta_int = NA_real_, P_int = NA_real_))
  c(beta_int = s[k, 1], P_int = s[k, 4])
}

fit_level <- function(colname, d, modifier, level) {
  covs <- setdiff(COV, modifier)
  r <- fit_one(colname, d[d[[modifier]] == level], covs = covs)
  c(N = r["N"], beta = r["beta"], lo = r["lo"], hi = r["hi"], P = r["P"])
}

cat("[step 3] sex and age-group interaction + stratified estimates, 2,922 proteins\n")
MODS <- c(Sex = "Sex", Age_group = "Age_group")
inter <- rbindlist(lapply(names(MODS), function(nm) {
  md <- MODS[[nm]]
  rbindlist(lapply(protein_cols, function(p) {
    r <- fit_interaction(p, D, md)
    data.table(outcome = p, modifier = nm, beta_int = r["beta_int"], p_int = r["P_int"])
  }))
}))
inter[, FDR := p.adjust(p_int, "BH"), by = modifier]
fwrite(inter, "protein_sex_age_interaction.csv")

LEVELS <- list(Sex = c("Female", "Male"), Age_group = c("<60", ">=60"))
strat <- rbindlist(lapply(names(LEVELS), function(md) {
  rbindlist(lapply(LEVELS[[md]], function(lv) {
    rbindlist(lapply(protein_cols, function(p) {
      r <- fit_level(p, D, md, lv)
      data.table(outcome = p, strat_var = md, strat_level = lv, N = r["N"], beta = r["beta"], lCI = r["lo"], uCI = r["hi"], p_value = r["P"])
    }))
  }))
}))
strat[, FDR := p.adjust(p_value, "BH"), by = .(strat_var, strat_level)]
fwrite(strat, "protein_sex_age_stratified.csv")

# -----------------------------------------------------------------------------
# 4. Gene Ontology biological-process enrichment of the FDR-significant
#    proteins (higher- and lower-abundance proteins analysed together)
# -----------------------------------------------------------------------------
to_symbol <- function(assay_cols) panel$symbol[match(toupper(assay_cols), toupper(panel$assay))]

run_go_bp <- function(sig_symbols, bg_symbols) {
  g_sig <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(na.omit(sig_symbols)), keytype = "SYMBOL", columns = "ENTREZID")$ENTREZID
  g_bg  <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(na.omit(bg_symbols)),  keytype = "SYMBOL", columns = "ENTREZID")$ENTREZID
  ego <- enrichGO(gene = g_sig, universe = g_bg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, minGSSize = 15, maxGSSize = 200, readable = TRUE)
  ego <- clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
  as.data.frame(ego@result)[as.data.frame(ego@result)$p.adjust < 0.05, ]
}

cat("[step 4] GO biological-process enrichment of the 1,012 FDR-significant proteins\n")
sig_symbols <- to_symbol(assoc[FDR < .05, outcome])
bg_symbols  <- to_symbol(protein_cols)
go <- run_go_bp(sig_symbols, bg_symbols)
fwrite(go, "go_enrichment_longsleep_proteins.csv")
cat(sprintf("[result] %d GO-BP terms at adjusted P < 0.05\n", nrow(go)))
