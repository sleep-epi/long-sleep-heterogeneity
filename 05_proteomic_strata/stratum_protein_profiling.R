# =============================================================================
# Differential protein levels between each proteomic stratum and the other
# long sleepers, their Gene Ontology enrichment, and the correlation between
# strata's protein-difference profiles
#
# Produces the per-stratum differential-protein and GO enrichment results
# and the Spearman correlations between the strata's difference profiles,
# using the same regression framework as
# protein_regression_and_enrichment.R with the exposure changed from
# long-sleep status to stratum membership.
#
# Input objects (analysis-ready; not included in this repository):
#   B      the analysis-ready base cohort used in 03_phenome_wide_disease/,
#          a list with base (cohort and 13 covariates) and COV (the names
#          of the 13 covariates)
#   PR     technically residualized protein values (eid plus one column
#          per protein); output of protein_regression_and_enrichment.R
#   assoc  per-protein long-sleep associations (outcome, FDR, ...), used to
#          pick the 1,012 long-sleep-associated proteins; output of
#          protein_regression_and_enrichment.R
#   CL     stratum assignment (eid, dim1, dim2, stratum); output of
#          ddrtree_kmeans_stratification.R
#   panel  the Olink assay/symbol table used for GO mapping (assay,
#          symbol), as in protein_regression_and_enrichment.R
#
# Output:
#   stratum_differential_proteins.csv: one row per stratum per protein (of
#     the 1,012 long-sleep-associated proteins): beta, 95% CI, P, FDR (BH
#     within stratum across the 1,012 proteins)
#   stratum_go_enrichment.csv: GO biological-process terms at
#     adjusted P < 0.05 for each stratum's FDR-significant differential
#     proteins (strata with none are simply absent)
#   stratum_beta_profile_correlation.csv: 8 x 8 Spearman correlation matrix
#     of the eight strata's differential-protein beta profiles
# =============================================================================

suppressMessages({ library(data.table); library(clusterProfiler); library(org.Hs.eg.db); library(AnnotationDbi) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

STRATUM_NAMES <- c("GIU-MR", "MIU-MMR", "SPU-CR", "ID-NpR", "RLP", "MID-NdR", "GPD-BRR", "IGD-RR")

base <- B$base; COV <- B$COV
assoc <- as.data.table(assoc)
sig_proteins <- assoc[FDR < .05, outcome]   # the 1,012 long-sleep-associated proteins
CL <- as.data.table(CL); CL[, stratum := factor(stratum, levels = STRATUM_NAMES)]
panel <- as.data.table(panel)

D <- merge(PR[, c("eid", sig_proteins), with = FALSE], base[, c("eid", COV), with = FALSE], by = "eid")
D <- merge(CL[, .(eid, stratum)], D, by = "eid")   # restricted to the 1,117 long sleepers with a stratum
stopifnot(nrow(D) == 1117)

# -----------------------------------------------------------------------------
# 1. Differential protein levels: each stratum vs the remaining long
#    sleepers, one versus the rest, across the 1,012 proteins
# -----------------------------------------------------------------------------
fit_one <- function(colname, d, covs) {
  f <- data.table(y = d[[colname]], g = d$g, d[, covs, with = FALSE])
  f <- f[complete.cases(f)]
  if (nrow(f) < 60 || sum(f$g == "Yes") < 10) return(c(N = nrow(f), N_g = sum(f$g == "Yes"), beta = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  m <- tryCatch(lm(as.formula(paste("y ~ g +", paste(covs, collapse = " + "))), data = f), error = function(e) NULL)
  if (is.null(m)) return(c(N = nrow(f), N_g = sum(f$g == "Yes"), beta = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  s <- summary(m)$coefficients
  if (!"gYes" %in% rownames(s)) return(c(N = nrow(f), N_g = sum(f$g == "Yes"), beta = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  b <- s["gYes", 1]; se <- s["gYes", 2]
  c(N = nrow(f), N_g = sum(f$g == "Yes"), beta = b, lo = b - 1.96 * se, hi = b + 1.96 * se, P = s["gYes", 4])
}

cat("[step 1] differential protein levels, each of 8 strata vs the rest, 1,012 proteins\n")
cl <- rbindlist(lapply(STRATUM_NAMES, function(st) {
  d <- copy(D); d[, g := factor(fifelse(stratum == st, "Yes", "No"), levels = c("No", "Yes"))]
  rbindlist(lapply(sig_proteins, function(p) {
    r <- fit_one(p, d, COV)
    data.table(stratum = st, outcome = p, N = r["N"], N_stratum = r["N_g"], beta = r["beta"], lCI = r["lo"], uCI = r["hi"], P_value = r["P"])
  }))
}))
# BH-FDR within each stratum, across the 1,012 proteins.
cl[, FDR := p.adjust(P_value, "BH"), by = stratum]
cl[, stratum := factor(stratum, levels = STRATUM_NAMES)]
fwrite(cl, "stratum_differential_proteins.csv")
print(cl[, .(up = sum(FDR < .05 & beta > 0), down = sum(FDR < .05 & beta < 0)), by = stratum][order(stratum)])

# -----------------------------------------------------------------------------
# 2. GO biological-process enrichment of each stratum's FDR-significant
#    differential proteins (same call as protein_regression_and_enrichment.R)
# -----------------------------------------------------------------------------
to_symbol <- function(assay_cols) panel$symbol[match(toupper(assay_cols), toupper(panel$assay))]
bg_symbols <- to_symbol(setdiff(names(PR), "eid"))

run_go_bp <- function(sig_symbols, bg_symbols) {
  g_sig <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(na.omit(sig_symbols)), keytype = "SYMBOL", columns = "ENTREZID")$ENTREZID
  g_bg  <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(na.omit(bg_symbols)),  keytype = "SYMBOL", columns = "ENTREZID")$ENTREZID
  ego <- enrichGO(gene = g_sig, universe = g_bg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, minGSSize = 15, maxGSSize = 200, readable = TRUE)
  ego <- clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
  as.data.frame(ego@result)[as.data.frame(ego@result)$p.adjust < 0.05, ]
}

cat("[step 2] GO enrichment of each stratum's FDR-significant differential proteins\n")
go_strat <- rbindlist(lapply(STRATUM_NAMES, function(st) {
  sig <- cl[stratum == st & FDR < .05, outcome]
  if (length(sig) == 0) return(NULL)   # a stratum with no differential protein has no enrichment to run
  go <- run_go_bp(to_symbol(sig), bg_symbols)
  if (nrow(go) == 0) return(NULL)      # no term reached adjusted P < 0.05
  data.table(stratum = st, go)
}))
fwrite(go_strat, "stratum_go_enrichment.csv")
cat(sprintf("[result] %d strata with at least one GO-BP term at adjusted P < 0.05\n", uniqueN(go_strat$stratum)))

# -----------------------------------------------------------------------------
# 3. Spearman correlation between the strata's differential-protein beta
#    profiles
# -----------------------------------------------------------------------------
cat("[step 3] Spearman correlation between strata's protein-difference profiles\n")
W <- dcast(cl, outcome ~ stratum, value.var = "beta")
R <- cor(as.matrix(W[, ..STRATUM_NAMES]), method = "spearman")
Rd <- as.data.table(as.table(R)); setnames(Rd, c("stratum_1", "stratum_2", "rho"))
fwrite(Rd, "stratum_beta_profile_correlation.csv")
print(round(R, 2))
