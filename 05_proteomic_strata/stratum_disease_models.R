# =============================================================================
# Proteomic stratum vs incident disease: one-versus-rest and common-reference
# Cox models, and kNN local disease prevalence on the DDRTree embedding
#
# Implements the "Stratification" paragraph of the Methods subsection
# "Statistical analysis" (second half; the embedding/clustering half is
# implemented in ddrtree_kmeans_stratification.R):
#
#   "...Each stratum was compared with all other long sleepers and, in a
#   separate model with stratum as a nine-level factor, with all
#   participants reporting 7-9 h. Disease
#   outcomes were the 278 long-sleep-associated outcomes with at least 20
#   events among the 1,117 long sleepers; participants with the outcome
#   before baseline were excluded. The local proportion with a diagnosis was
#   computed over each participant's 100 nearest neighbours in the
#   embedding."
#
# A. One-versus-rest: among the 1,117 long sleepers with a stratum, for each
#    of the 278 FDR-significant outcomes with >= 20 events in this
#    subsample, Cox model Surv(time, event) ~ I(stratum == k) + 13
#    covariates, one model per stratum k.
# B. Common 7-9 h reference: the main-analytic-sample 7-9 h group plus the
#    1,117 long sleepers with a stratum, Cox model Surv(time, event) ~
#    stratum (9-level factor, "Normal" [7-9 h] as reference) + 13
#    covariates. Same >= 20-events-in-the-1,117 rule as A; cells with fewer
#    than 10 events in a stratum are flagged unreliable rather than dropped.
# C. kNN local prevalence: for each of the 1,117 long sleepers, the k = 100
#    nearest neighbours on the 2-D DDRTree embedding (Euclidean distance),
#    and the proportion of those neighbours with a lifetime diagnosis
#    (baseline-prevalent or incident) of each of all 554 phenome-wide
#    outcomes. Descriptive; covers all 554 outcomes, not just the 278.
#
# Input objects (analysis-ready; not included in this repository):
#   CL              stratum assignment (eid, dim1, dim2, stratum) for the
#                   1,117 long sleepers; output of
#                   ddrtree_kmeans_stratification.R
#   B               the analysis-ready base cohort used in
#                   03_phenome_wide_disease/, a list with base (cohort, 13
#                   covariates, long-sleep flag LS) and COV (the names of
#                   the 13 covariates)
#   L               phenome-wide results for the 554 outcomes (disease_name,
#                   outcome, icd_code, chapter_short, file, FDR_main, ...),
#                   used here to pick the 278 FDR < 0.05 outcomes; output of
#                   03_phenome_wide_disease/phewas_cox_and_lag.R
#   LA              the list of all 554 outcomes (disease_name, outcome,
#                   icd_code, file), as used in 03_phenome_wide_disease/
#   outcome_blocks  per-outcome baseline-prevalence / incidence /
#                   follow-up-time columns for all 554 outcomes, as a named
#                   list of tables (one per outcome block, named by the
#                   `file` column of L and LA; columns eid,
#                   baseline_<disease>, new_onset_<disease>,
#                   cox_time_<disease>), as used in 03_phenome_wide_disease/
#
# Output:
#   stratum_disease_ovr.csv: section A: one row per outcome x stratum
#   stratum_disease_vs_normal.csv: section B: one row per outcome x stratum
#   stratum_disease_knn_prevalence.rds: section C: one row per long sleeper
#                                   x outcome (554 outcomes)
# =============================================================================

suppressMessages({ library(data.table); library(survival); library(parallel); library(FNN) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

NC <- 10

STRATUM_NAMES <- c("GIU-MR", "MIU-MMR", "SPU-CR", "ID-NpR", "RLP", "MID-NdR", "GPD-BRR", "IGD-RR")

CL <- as.data.table(CL)
base <- B$base; COV <- B$COV
L <- as.data.table(L)[FDR_main < 0.05]
stopifnot(nrow(L) == 278, all(CL$eid %in% base$eid))

base[, grp := factor(fifelse(LS == "normal", "Normal", CL$stratum[match(eid, CL$eid)]), levels = c("Normal", STRATUM_NAMES))]
cat(sprintf("[sample] 7-9 h: %d; long sleepers with a stratum: %d\n", sum(base$grp == "Normal", na.rm = TRUE), sum(!is.na(base$grp) & base$grp != "Normal")))

pick <- function(d, vs) vs[vapply(vs, function(v) length(unique(na.omit(d[[v]]))) >= 2, logical(1))]
extract_coef <- function(f, term) {
  s <- summary(f); ci <- s$conf.int; cf <- s$coefficients
  if (!term %in% rownames(cf)) return(c(HR = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  c(HR = unname(ci[term, 1]), lo = unname(ci[term, 3]), hi = unname(ci[term, 4]), P = unname(cf[term, "Pr(>|z|)"]))
}

# -----------------------------------------------------------------------------
# A, B: stratum x disease
# -----------------------------------------------------------------------------
one_outcome <- function(dn, o) {
  d <- data.table(base[, c("eid", "grp", COV), with = FALSE], prev = o[[paste0("baseline_", dn)]],
                  event = o[[paste0("new_onset_", dn)]], time = o[[paste0("cox_time_", dn)]])[!is.na(grp) & prev != 1 & time > 0]
  ls <- d[grp != "Normal"]; ls[, grp := droplevels(grp)]
  ev <- sum(ls$event)
  if (ev < 20) return(list(ovr = data.table(disease_name = dn, events_long = ev, status = "events < 20"), vn = NULL))
  cv <- pick(ls, COV)
  ovr <- rbindlist(lapply(STRATUM_NAMES, function(k) {
    ls[, x := as.integer(grp == k)]
    f <- tryCatch(coxph(as.formula(paste("Surv(time, event) ~ x +", paste(cv, collapse = " + "))), data = ls), error = function(e) NULL)
    r <- if (is.null(f)) c(HR = NA, lo = NA, hi = NA, P = NA) else extract_coef(f, "x")
    data.table(disease_name = dn, stratum = k, n = nrow(ls), n_stratum = sum(ls$x), events_long = ev, events_stratum = sum(ls$event[ls$x == 1]),
               HR = r[["HR"]], lo = r[["lo"]], hi = r[["hi"]], P = r[["P"]], status = "tested", n_cov = length(cv))
  }))
  cv_vn <- pick(d, COV)
  f <- tryCatch(coxph(as.formula(paste("Surv(time, event) ~ grp +", paste(cv_vn, collapse = " + "))), data = d), error = function(e) NULL)
  vn <- rbindlist(lapply(STRATUM_NAMES, function(k) {
    r <- if (is.null(f)) c(HR = NA, lo = NA, hi = NA, P = NA) else extract_coef(f, paste0("grp", k))
    data.table(disease_name = dn, stratum = k, n_normal = sum(d$grp == "Normal"), events_normal = sum(d$event[d$grp == "Normal"]),
               n_stratum = sum(d$grp == k), events_stratum = sum(d$event[d$grp == k]), HR = r[["HR"]], lo = r[["lo"]], hi = r[["hi"]], P = r[["P"]],
               reliable = sum(d$event[d$grp == k]) >= 10, n_cov = length(cv_vn))
  }))
  list(ovr = ovr, vn = vn)
}

cat("[A/B] stratum x 278 outcomes: one-versus-rest and common 7-9 h reference\n")
res <- list(); t0 <- Sys.time()
for (f in unique(L$file)) {
  o <- outcome_blocks[[f]]
  r <- mclapply(L[file == f, disease_name], one_outcome, o = o, mc.cores = NC)
  bad <- vapply(r, inherits, logical(1), "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
  res <- c(res, r)
  cat(sprintf("[%4.1f min] %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), f)); rm(o); invisible(gc())
}
nm <- L[, .(disease_name, outcome, icd_code, chapter_short)]
ovr <- merge(nm, rbindlist(lapply(res, `[[`, "ovr"), fill = TRUE), by = "disease_name")
vn <- merge(nm, rbindlist(lapply(res, `[[`, "vn")), by = "disease_name")
fwrite(ovr, "stratum_disease_ovr.csv")
fwrite(vn, "stratum_disease_vs_normal.csv")
tested <- ovr[status == "tested"]
cat(sprintf("[result] %d of 278 outcomes have >= 20 events among the 1,117 long sleepers; %d evaluable stratum x outcome cells\n",
            uniqueN(tested$disease_name), sum(!is.na(tested$HR))))
print(tested[!is.na(HR), .(evaluable = .N, elevated = sum(P < .05 & HR > 1), inverse = sum(P < .05 & HR < 1)), by = stratum][order(match(stratum, STRATUM_NAMES))])

# -----------------------------------------------------------------------------
# C: kNN (k = 100) local disease prevalence on the DDRTree embedding, across
#    all 554 phenome-wide outcomes
# -----------------------------------------------------------------------------
cat("[C] kNN (k = 100) local prevalence, 554 outcomes\n")
coords <- as.matrix(CL[, .(dim1, dim2)]); nn <- get.knn(coords, k = 100)$nn.index
LA <- as.data.table(LA)   # all 554 outcomes
knn <- rbindlist(lapply(unique(LA$file), function(f) {
  o <- outcome_blocks[[f]]; m <- match(CL$eid, o$eid)
  rbindlist(lapply(LA[file == f, disease_name], function(dn) {
    ever <- as.integer(o[[paste0("baseline_", dn)]][m] == 1 | o[[paste0("new_onset_", dn)]][m] == 1)
    data.table(eid = CL$eid, dim1 = CL$dim1, dim2 = CL$dim2, disease_name = dn, disease_ever = ever,
               local_prevalence = apply(nn, 1, function(i) mean(ever[i], na.rm = TRUE)))
  }))
}))
knn <- merge(knn, LA[, .(disease_name, outcome, icd_code)], by = "disease_name")
saveRDS(knn, "stratum_disease_knn_prevalence.rds")
cat(sprintf("[result] kNN local prevalence computed for %d long sleepers x %d outcomes\n", uniqueN(knn$eid), uniqueN(knn$disease_name)))
