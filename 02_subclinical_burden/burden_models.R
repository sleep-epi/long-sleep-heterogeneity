# =============================================================================
# Subclinical burden: forward/reverse regressions, stratification, interaction
# tests, and sleep-category comparisons
#
# Implements the Statistical analysis subsection's "Subclinical burden"
# paragraph and the regression results reported in the "Subclinical
# indicators and the burden index" Methods subsection:
#   - Single indicators: forward model  indicator_z ~ long_sleep + covariates
#     (linear regression) and reverse model  long_sleep ~ indicator_z +
#     covariates (logistic regression), per 1 s.d. of the indicator.
#     UK Biobank Model A (13 covariates) and Model B (10 covariates, matching
#     NHANES); NHANES uses the 10-covariate set with svyglm and each
#     indicator's own examination weight.
#   - Populations: overall, men, women, age <60 y, age >=60 y (the
#     stratifying variable itself is dropped from the covariate list when
#     stratifying on it).
#   - Burden index (all 3 schemes): forward model reports beta in index
#     points and beta per s.d. of the index; reverse model reports the OR per
#     s.d. of the index. NHANES burden models use the single analysis_weight
#     (not an indicator-specific weight, since the index combines indicators).
#   - Interactions: sex and age (<60 / >=60) interactions tested in the full
#     sample, for single indicators (section 2 below) and for the burden
#     index (section 4 below, forward model). FDR correction for the
#     single-indicator interactions is applied within cohort x model x
#     modifier, across the 10 indicators. Section 4b applies the correction
#     stated in Methods, within population across the 10 indicators and the
#     three index scorings (UK Biobank Model A and NHANES); these are the
#     FDR-adjusted interaction P values reported in Results.
#   - Sleep-category comparisons: share flagged on each indicator
#     across the 3 sleep categories (chi-squared test, 2 d.f.; Rao-Scott in
#     NHANES), the indicator's mean z-score by category (F test), and each
#     burden-index scheme's mean by category (unadjusted) and linear trend
#     across category coded 1-3 (covariate-adjusted).
#
# Input objects (analysis-ready; not included in this repository):
#   X    list of indicator metadata, covariate sets, per-cohort data,
#        single-indicator z-scores and burden-index scores; output of
#        build_indicators_and_burden_index.R (subclinical_burden_data.rds)
#
# Output (one CSV per analysis):
#   burden_indicator_forward_reverse.csv: single-indicator forward/reverse models
#   burden_indicator_interaction.csv: single-indicator sex/age interactions
#   burden_index_forward_reverse.csv: burden-index forward/reverse models
#   burden_index_interaction.csv: burden-index sex/age interactions (forward model)
#   burden_interaction_fdr_13.csv: sex/age interaction P values with FDR
#     across the 10 indicators and three index scorings (Results)
#   burden_tier_flag_by_category.csv: % flagged and mean z-score by sleep category
#   burden_tier_flag_tests.csv: chi-squared / F tests for the above
#   burden_tier_scheme_means.csv: unadjusted burden-index means by sleep category
#   burden_tier_scheme_trend.csv: covariate-adjusted linear trend across sleep category
# =============================================================================

suppressMessages({ library(data.table); library(survey); library(parallel) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

IT <- X$IT
COV_A <- X$COV_A; COV_B <- X$COV_B; COV_N <- X$COV_N
u <- as.data.frame(X$UKB$d); n <- as.data.frame(X$NHANES$d)
for (k in IT$ikey) { u[[paste0("Z_", k)]] <- X$UKB$Zs[, k]; n[[paste0("Z_", k)]] <- X$NHANES$Zs[, k] }
SU <- X$UKB$B$scores; SN <- X$NHANES$B$scores
NC <- 4  # number of parallel cores for the UK Biobank mclapply() jobs; set to 1 if mclapply is unavailable (e.g. Windows)

pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]
co1 <- function(m, r) { s <- summary(m)$coefficients; s[r, ] }
gi <- function(m, pat) { k <- grep(pat, rownames(m), value = TRUE); if (!length(k)) c(NA_real_, NA_real_, NA_real_) else unname(m[k[1], c(1, 2, 4)]) }
gn <- function(m, pat) { k <- grep(pat, rownames(m), value = TRUE); if (!length(k)) NA_character_ else k[1] }
POPS <- list(list("All_population", NULL, character(0)), list("Sex: Male", "Male", "Sex"), list("Sex: Female", "Female", "Sex"),
             list("Age: <60", "<60", "Age"), list("Age: >=60", ">=60", "Age"))
popmask <- function(D, p) if (is.null(p[[2]])) rep(TRUE, nrow(D)) else if (p[[3]] == "Sex") D$Sex == p[[2]] & !is.na(D$Sex) else D$Age_2cat == p[[2]] & !is.na(D$Age_2cat)
chk <- function(L) { e <- vapply(L, inherits, logical(1), "try-error"); if (any(e)) stop(L[[which(e)[1]]]); rbindlist(L) }
t0 <- Sys.time(); tick <- function(s) cat(sprintf("[%5.1f min] %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), s))

## ---- 1. Single indicators: forward / reverse --------------------------------
indU <- function(i, covs, model, p) {
  v <- paste0("Z_", IT$ikey[i]); use <- setdiff(covs, p[[3]])
  D <- u[popmask(u, p), c("LS", v, use)]; names(D)[2] <- "z"; D <- D[complete.cases(D), ]
  if (nrow(D) < 50 || nlevels(droplevels(D$LS)) < 2) return(NULL)
  uc <- pick(D, use); cv <- paste(uc, collapse = " + ")
  fw <- co1(lm(as.formula(paste("z ~ LS +", cv)), D), "LSlong")
  rv <- co1(glm(as.formula(paste("LS ~ z +", cv)), D, family = binomial()), "z")
  data.table(cohort = "UKB", model = model, population = p[[1]], ikey = IT$ikey[i], domain = IT$domain[i], label = IT$lab_U[i],
             N = nrow(D), n_long = sum(D$LS == "long"),
             fwd_beta = fw[1], fwd_se = fw[2], fwd_lo = fw[1] - 1.96 * fw[2], fwd_hi = fw[1] + 1.96 * fw[2], fwd_P = fw[4],
             rev_OR = exp(rv[1]), rev_lo = exp(rv[1] - 1.96 * rv[2]), rev_hi = exp(rv[1] + 1.96 * rv[2]), rev_P = rv[4], n_cov = length(uc))
}
mkdesN <- function(i, y = NULL, wcol = NULL) {
  w <- if (is.null(wcol)) IT$wt_N[i] else wcol
  D <- n[, c("SEQN", "LS", "Age_2cat", "SDMVPSU", "SDMVSTRA", COV_N)]
  D$z <- if (is.null(y)) n[[paste0("Z_", IT$ikey[i])]] else y; D$wt <- n[[w]]
  D <- D[!is.na(D$z) & !is.na(D$wt) & D$wt > 0 & !is.na(D$SDMVPSU) & complete.cases(D[, COV_N]), ]
  list(D = D, des = svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, data = D, nest = TRUE))
}
indN <- function(i, p) {
  o <- mkdesN(i); mk <- popmask(o$D, p); sub <- if (is.null(p[[2]])) o$des else subset(o$des, mk); Ds <- o$D[mk, ]
  if (nrow(Ds) < 50 || nlevels(droplevels(Ds$LS)) < 2) return(NULL)
  uc <- pick(Ds, setdiff(COV_N, p[[3]])); cv <- paste(uc, collapse = " + ")
  fw <- co1(svyglm(as.formula(paste("z ~ LS +", cv)), design = sub), "LSlong")
  rv <- co1(svyglm(as.formula(paste("LS ~ z +", cv)), design = sub, family = quasibinomial()), "z")
  data.table(cohort = "NHANES", model = "NHANES (10 cov, weighted)", population = p[[1]], ikey = IT$ikey[i], domain = IT$domain[i], label = IT$lab_N[i],
             N = nrow(Ds), n_long = sum(Ds$LS == "long"),
             fwd_beta = fw[1], fwd_se = fw[2], fwd_lo = fw[1] - 1.96 * fw[2], fwd_hi = fw[1] + 1.96 * fw[2], fwd_P = fw[4],
             rev_OR = exp(rv[1]), rev_lo = exp(rv[1] - 1.96 * rv[2]), rev_hi = exp(rv[1] + 1.96 * rv[2]), rev_P = rv[4], n_cov = length(uc))
}
jobs <- c(unlist(lapply(c("A", "B"), function(mo) lapply(POPS, function(p) lapply(seq_len(nrow(IT)), function(i) list(mo, p, i)))), recursive = FALSE))
jobs <- unlist(jobs, recursive = FALSE)
rU <- chk(mclapply(jobs, function(j) indU(j[[3]], if (j[[1]] == "A") COV_A else COV_B, paste0("Model ", j[[1]]), j[[2]]), mc.cores = NC))
tick("UKB single-indicator models done")
rN <- rbindlist(lapply(POPS, function(p) rbindlist(lapply(seq_len(nrow(IT)), function(i) indN(i, p)))))
# FDR (BH) across the 10 indicators, within cohort x model x population, separately for forward and reverse direction.
ind <- rbind(rU, rN)[, `:=`(fwd_FDR = p.adjust(fwd_P, "BH"), rev_FDR = p.adjust(rev_P, "BH")), by = .(cohort, model, population)]
fwrite(ind, "burden_indicator_forward_reverse.csv"); tick("NHANES single-indicator models done")

## ---- 2. Single indicators: sex / age interaction -----------------------------
intIndU <- function(i, covs, model, md) {
  v <- paste0("Z_", IT$ikey[i]); use <- setdiff(covs, c(md, if (md == "Age_2cat") "Age"))
  D <- u[, c("LS", v, md, use)]; names(D)[2] <- "z"; D <- D[complete.cases(D), ]
  cv <- paste(pick(D, use), collapse = " + ")
  f1 <- summary(lm(as.formula(paste0("z ~ LS * ", md, " + ", cv)), D))$coefficients
  r1 <- summary(glm(as.formula(paste0("LS ~ z * ", md, " + ", cv)), D, family = binomial()))$coefficients
  a <- gi(f1, paste0("^LSlong:", md)); b <- gi(r1, paste0("^z:", md))
  data.table(cohort = "UKB", model = model, ikey = IT$ikey[i], label = IT$lab_U[i], modifier = md, term_int = gn(f1, paste0("^LSlong:", md)),
             beta_int_fwd = a[1], se_int_fwd = a[2], P_int_fwd = a[3], beta_int_rev = b[1], se_int_rev = b[2], P_int_rev = b[3])
}
intIndN <- function(i, md) {
  o <- mkdesN(i)
  if (md == "Age_2cat" && nlevels(droplevels(o$D$Age_2cat)) < 2) {
    return(data.table(cohort = "NHANES", model = "NHANES (10 cov, weighted)", ikey = IT$ikey[i], label = IT$lab_N[i], modifier = md,
      term_int = NA_character_, beta_int_fwd = NA_real_, se_int_fwd = NA_real_, P_int_fwd = NA_real_, beta_int_rev = NA_real_, se_int_rev = NA_real_, P_int_rev = NA_real_))
  }
  cv <- paste(pick(o$D, setdiff(COV_N, c(md, if (md == "Age_2cat") "Age"))), collapse = " + ")
  f1 <- tryCatch(summary(svyglm(as.formula(paste0("z ~ LS * ", md, " + ", cv)), design = o$des))$coefficients, error = function(e) NULL)
  r1 <- tryCatch(summary(svyglm(as.formula(paste0("LS ~ z * ", md, " + ", cv)), design = o$des, family = quasibinomial()))$coefficients, error = function(e) NULL)
  a <- if (is.null(f1)) rep(NA_real_, 3) else gi(f1, paste0("^LSlong:", md)); b <- if (is.null(r1)) rep(NA_real_, 3) else gi(r1, paste0("^z:", md))
  data.table(cohort = "NHANES", model = "NHANES (10 cov, weighted)", ikey = IT$ikey[i], label = IT$lab_N[i], modifier = md,
             term_int = if (is.null(f1)) NA_character_ else gn(f1, paste0("^LSlong:", md)),
             beta_int_fwd = a[1], se_int_fwd = a[2], P_int_fwd = a[3], beta_int_rev = b[1], se_int_rev = b[2], P_int_rev = b[3])
}
jobs <- unlist(lapply(c("A", "B"), function(mo) unlist(lapply(c("Sex", "Age_2cat"), function(md) lapply(seq_len(nrow(IT)), function(i) list(mo, md, i))), recursive = FALSE)), recursive = FALSE)
iU <- chk(mclapply(jobs, function(j) intIndU(j[[3]], if (j[[1]] == "A") COV_A else COV_B, paste0("Model ", j[[1]]), j[[2]]), mc.cores = NC))
iN <- rbindlist(lapply(c("Sex", "Age_2cat"), function(md) rbindlist(lapply(seq_len(nrow(IT)), function(i) intIndN(i, md)))))
# FDR (BH) across the 10 indicators, within cohort x model x modifier.
iind <- rbind(iU, iN)[, `:=`(FDR_int_fwd = p.adjust(P_int_fwd, "BH"), FDR_int_rev = p.adjust(P_int_rev, "BH")), by = .(cohort, model, modifier)]
fwrite(iind, "burden_indicator_interaction.csv"); tick("Single-indicator interactions done")

## ---- 3. Burden index: forward / reverse --------------------------------------
burU <- function(sc, covs, model, p) {
  D <- data.frame(y = SU[[sc]], LS = u$LS, u[, covs])[popmask(u, p), ]; D <- D[complete.cases(D), ]
  uc <- pick(D, setdiff(covs, p[[3]])); cv <- paste(uc, collapse = " + "); sdy <- sd(D$y)
  fw <- co1(lm(as.formula(paste("y ~ LS +", cv)), D), "LSlong"); D$z <- as.numeric(scale(D$y))
  rv <- co1(glm(as.formula(paste("LS ~ z +", cv)), D, family = binomial()), "z")
  data.table(cohort = "UKB", model = model, population = p[[1]], scheme = sc, N = nrow(D), n_long = sum(D$LS == "long"), SD_y = sdy,
             fwd_beta_pts = fw[1], fwd_se_pts = fw[2], fwd_lo_pts = fw[1] - 1.96 * fw[2], fwd_hi_pts = fw[1] + 1.96 * fw[2], fwd_beta_sd = fw[1] / sdy, fwd_P = fw[4],
             rev_OR = exp(rv[1]), rev_lo = exp(rv[1] - 1.96 * rv[2]), rev_hi = exp(rv[1] + 1.96 * rv[2]), rev_P = rv[4])
}
burN <- function(sc, p) {
  D <- data.frame(y = SN[[sc]], LS = n$LS, Age_2cat = n$Age_2cat, wt = n$analysis_weight, psu = n$SDMVPSU, str = n$SDMVSTRA, n[, COV_N])
  D <- D[!is.na(D$y) & !is.na(D$wt) & D$wt > 0 & !is.na(D$psu) & complete.cases(D[, COV_N]), ]
  de <- svydesign(ids = ~psu, strata = ~str, weights = ~wt, data = D, nest = TRUE)
  mk <- popmask(D, p); sub <- if (is.null(p[[2]])) de else subset(de, mk); Ds <- D[mk, ]
  if (nrow(Ds) < 50 || nlevels(droplevels(Ds$LS)) < 2) return(NULL)
  uc <- pick(Ds, setdiff(COV_N, p[[3]])); cv <- paste(uc, collapse = " + "); sdy <- sd(Ds$y)
  fw <- co1(svyglm(as.formula(paste("y ~ LS +", cv)), design = sub), "LSlong")
  de2 <- update(sub, z = (y - mean(Ds$y)) / sdy)
  rv <- co1(svyglm(as.formula(paste("LS ~ z +", cv)), design = de2, family = quasibinomial()), "z")
  data.table(cohort = "NHANES", model = "NHANES (10 cov, weighted)", population = p[[1]], scheme = sc, N = nrow(Ds), n_long = sum(Ds$LS == "long"), SD_y = sdy,
             fwd_beta_pts = fw[1], fwd_se_pts = fw[2], fwd_lo_pts = fw[1] - 1.96 * fw[2], fwd_hi_pts = fw[1] + 1.96 * fw[2], fwd_beta_sd = fw[1] / sdy, fwd_P = fw[4],
             rev_OR = exp(rv[1]), rev_lo = exp(rv[1] - 1.96 * rv[2]), rev_hi = exp(rv[1] + 1.96 * rv[2]), rev_P = rv[4])
}
jobs <- unlist(lapply(names(SU), function(sc) unlist(lapply(c("A", "B"), function(mo) lapply(POPS, function(p) list(sc, mo, p))), recursive = FALSE)), recursive = FALSE)
bU <- chk(mclapply(jobs, function(j) burU(j[[1]], if (j[[2]] == "A") COV_A else COV_B, paste0("Model ", j[[2]]), j[[3]]), mc.cores = NC))
bN <- rbindlist(lapply(names(SN), function(sc) rbindlist(lapply(POPS, function(p) burN(sc, p)))))
bur <- rbind(bU, bN); fwrite(bur, "burden_index_forward_reverse.csv"); tick("Burden index forward/reverse done")

## ---- 4. Burden index: sex / age interaction (forward model only) ----------
burIntU <- function(sc, md, covs = COV_A, model = "Model A") {
  D <- data.frame(y = SU[[sc]], LS = u$LS, Age_2cat = u$Age_2cat, u[, covs]); D <- D[complete.cases(D), ]
  cv <- paste(pick(D, setdiff(covs, c(md, if (md == "Age_2cat") "Age"))), collapse = " + ")
  m <- summary(lm(as.formula(paste0("y ~ LS * ", md, " + ", cv)), D))$coefficients; v <- gi(m, paste0("^LSlong:", md))
  data.table(cohort = "UKB", model = model, label = sc, modifier = md, term_int = gn(m, paste0("^LSlong:", md)), beta_int = v[1], se_int = v[2], P_int = v[3])
}
burIntN <- function(sc, md) {
  D <- data.frame(y = SN[[sc]], LS = n$LS, Age_2cat = n$Age_2cat, w = n$analysis_weight, psu = n$SDMVPSU, str = n$SDMVSTRA, n[, COV_N])
  D <- D[!is.na(D$y) & !is.na(D$w) & D$w > 0 & !is.na(D$psu) & complete.cases(D[, COV_N]), ]
  de <- svydesign(ids = ~psu, strata = ~str, weights = ~w, data = D, nest = TRUE)
  cv <- paste(pick(D, setdiff(COV_N, c(md, if (md == "Age_2cat") "Age"))), collapse = " + ")
  m <- summary(svyglm(as.formula(paste0("y ~ LS * ", md, " + ", cv)), design = de))$coefficients; v <- gi(m, paste0("^LSlong:", md))
  data.table(cohort = "NHANES", model = "NHANES (10 cov, weighted)", label = sc, modifier = md, term_int = gn(m, paste0("^LSlong:", md)), beta_int = v[1], se_int = v[2], P_int = v[3])
}
jobs <- unlist(lapply(names(SU), function(sc) unlist(lapply(c("A", "B"), function(mo) lapply(c("Sex", "Age_2cat"), function(md) list(sc, mo, md))), recursive = FALSE)), recursive = FALSE)
biU <- chk(mclapply(jobs, function(j) burIntU(j[[1]], j[[3]], if (j[[2]] == "A") COV_A else COV_B, paste0("Model ", j[[2]])), mc.cores = NC))
biN <- rbindlist(lapply(names(SN), function(sc) rbindlist(lapply(c("Sex", "Age_2cat"), function(md) burIntN(sc, md)))))
fwrite(rbind(biU, biN), "burden_index_interaction.csv"); tick("Burden index interaction (forward) done")
# Note: the reverse-model (long sleep ~ burden index) version of this
# interaction is not computed here; see burden_reverse_interaction.R in
# this folder.

## ---- 4b. Interaction FDR across the 10 indicators and three index scorings --
# BH across the 13 forward-model interaction P values (three burden-index
# scorings + 10 indicators), within cohort and modifier, for the main models
# (UK Biobank Model A; NHANES). In NHANES the age interaction for DSST is not
# estimable, so that family has 12 tests.
MOD <- c("Model A", "NHANES (10 cov, weighted)")
i13 <- rbind(rbind(biU, biN)[model %in% MOD, .(cohort, block = "Burden index", label, modifier, P_int)],
             iind[model %in% MOD, .(cohort, block = "Indicator", label, modifier, P_int = P_int_fwd)])
i13[, FDR_int_13 := p.adjust(P_int, "BH"), by = .(cohort, modifier)]
fwrite(i13, "burden_interaction_fdr_13.csv")
print(i13[block == "Burden index", .(cohort, label, modifier, P_int = signif(P_int, 3), FDR_int_13 = signif(FDR_int_13, 3))])

## ---- 5. Sleep-category ("tier") comparisons -----------------------------------
TIER <- c("7-9h", "mid", ">=11h")
flagU <- function(i) {
  k <- IT$ikey[i]; D <- data.frame(q = X$UKB$B$Q[, k], z = X$UKB$B$Z[, k], tier = u$tier); D <- D[!is.na(D$tier), ]
  Dq <- D[!is.na(D$q), ]; Dz <- D[!is.na(D$z), ]
  m <- as.data.table(Dq)[, .(n = .N, flag_pct = 100 * mean(q)), by = tier][, flag_se := 100 * sqrt((flag_pct / 100) * (1 - flag_pct / 100) / n)]
  m <- merge(m, as.data.table(Dz)[, .(z_mean = mean(z), z_sd = sd(z)), by = tier], by = "tier")[, flag_pct_indwt := NA_real_]
  ct <- chisq.test(table(Dq$tier, Dq$q)); av <- anova(lm(z ~ tier, Dz))
  list(by = m[, `:=`(cohort = "UKB", domain = IT$domain[i], item = IT$lab_U[i])],
       tr = data.table(cohort = "UKB", domain = IT$domain[i], item = IT$lab_U[i], test_flag = sprintf("chi-squared = %.1f, df = %d", unname(ct$statistic), unname(ct$parameter)),
                       P_flag = ct$p.value, test_z = sprintf("F = %.1f, df = %d, %d", av$`F value`[1], av$Df[1], av$Df[2]), P_z = av$`Pr(>F)`[1]))
}
flagN <- function(i) {
  k <- IT$ikey[i]; tv <- n$tier; wq <- n[[IT$wt_N[i]]]
  mk <- function(y, w) { D <- data.frame(y = y, tier = tv, w = w, psu = n$SDMVPSU, str = n$SDMVSTRA)
    D <- D[!is.na(D$y) & !is.na(D$tier) & !is.na(D$w) & D$w > 0 & !is.na(D$psu), ]
    list(D = D, de = svydesign(ids = ~psu, strata = ~str, weights = ~w, data = D, nest = TRUE)) }
  q <- X$NHANES$B$Q[, k]; z <- X$NHANES$B$Z[, k]
  gq <- mk(q, n$analysis_weight); gI <- mk(q, wq); gz <- mk(z, wq)
  sb <- svyby(~y, ~tier, gq$de, svymean, na.rm = TRUE); si <- svyby(~y, ~tier, gI$de, svymean, na.rm = TRUE); sz <- svyby(~y, ~tier, gz$de, svymean, na.rm = TRUE)
  vz <- sapply(levels(tv), function(t) { d <- subset(gz$de, tier == t); v <- tryCatch(as.numeric(svyvar(~y, d, na.rm = TRUE)), error = function(e) NA_real_); sqrt(max(v, 0)) })
  tt <- as.character(sb$tier)
  m <- data.table(tier = tt, n = as.integer(table(gq$D$tier)[tt]), flag_pct = 100 * sb$y, flag_se = 100 * sb$se,
                  z_mean = sz$y[match(tt, as.character(sz$tier))], z_sd = unname(vz[tt]), flag_pct_indwt = 100 * si$y[match(tt, as.character(si$tier))])
  gq$D$yf <- factor(gq$D$y); gq$D$tier <- droplevels(gq$D$tier); gz$D$tier <- droplevels(gz$D$tier)
  ct <- tryCatch(svychisq(~yf + tier, svydesign(ids = ~psu, strata = ~str, weights = ~w, data = gq$D, nest = TRUE), statistic = "Chisq"), error = function(e) NULL)
  wt <- tryCatch(regTermTest(svyglm(y ~ tier, design = svydesign(ids = ~psu, strata = ~str, weights = ~w, data = gz$D, nest = TRUE)), ~tier), error = function(e) NULL)
  list(by = m[, `:=`(cohort = "NHANES", domain = IT$domain[i], item = IT$lab_N[i])],
       tr = data.table(cohort = "NHANES", domain = IT$domain[i], item = IT$lab_N[i],
                       test_flag = if (is.null(ct)) "-" else sprintf("Rao-Scott chi-squared = %.1f", unname(ct$statistic)), P_flag = if (is.null(ct)) NA_real_ else unname(ct$p.value),
                       test_z = if (is.null(wt)) "-" else sprintf("Wald F = %.1f, df = %d", unname(wt$Ftest), as.integer(wt$df)), P_z = if (is.null(wt)) NA_real_ else as.numeric(wt$p)))
}
F <- c(lapply(seq_len(nrow(IT)), flagU), lapply(seq_len(nrow(IT)), flagN))
ftr <- rbindlist(lapply(F, `[[`, "tr"))[, `:=`(FDR_flag = p.adjust(P_flag, "BH"), FDR_z = p.adjust(P_z, "BH")), by = cohort]
fby <- rbindlist(lapply(F, `[[`, "by"), use.names = TRUE)
fwrite(fby, "burden_tier_flag_by_category.csv"); fwrite(ftr, "burden_tier_flag_tests.csv")

# Burden-index scheme means by sleep category (unadjusted) and linear trend
# across category coded 1-3 (covariate-adjusted).
statU <- function(y) {
  D <- data.frame(y = y, tier = u$tier, u[, COV_A]); D <- D[!is.na(D$y) & !is.na(D$tier), ]
  m <- as.data.table(D)[, .(N = .N, mean = mean(y), se = sd(y) / sqrt(.N)), by = tier]
  D$t <- as.integer(D$tier); tr <- co1(lm(as.formula(paste("y ~ t +", paste(pick(D, COV_A), collapse = " + "))), D), "t")
  list(m = m, tr = tr)
}
statN <- function(y) {
  D <- data.frame(y = y, tier = n$tier, w = n$analysis_weight, psu = n$SDMVPSU, str = n$SDMVSTRA, n[, COV_N])
  D <- D[!is.na(D$y) & !is.na(D$tier) & !is.na(D$w) & D$w > 0 & !is.na(D$psu), ]
  de <- svydesign(ids = ~psu, strata = ~str, weights = ~w, data = D, nest = TRUE); sb <- svyby(~y, ~tier, de, svymean, na.rm = TRUE)
  tt <- as.character(sb$tier); m <- data.table(tier = tt, N = as.integer(table(D$tier)[tt]), mean = sb$y, se = sb$se)
  tr <- co1(svyglm(as.formula(paste("y ~ as.integer(tier) +", paste(pick(D, COV_N), collapse = " + "))), design = de), "as.integer(tier)")
  list(m = m, tr = tr)
}
SM <- list(); STR <- list()
for (sc in names(SU)) {
  a <- statU(SU[[sc]]); b <- statN(SN[[sc]])
  SM[[length(SM) + 1]] <- a$m[, `:=`(cohort = "UKB", scheme = sc)]; SM[[length(SM) + 1]] <- b$m[, `:=`(cohort = "NHANES", scheme = sc)]
  for (r in list(list("UKB", a$tr), list("NHANES", b$tr)))
    STR[[length(STR) + 1]] <- data.table(cohort = r[[1]], scheme = sc, b = r[[2]][1], lo = r[[2]][1] - 1.96 * r[[2]][2], hi = r[[2]][1] + 1.96 * r[[2]][2], P = r[[2]][4])
}
sm <- rbindlist(SM, use.names = TRUE)[, `:=`(lo = mean - 1.96 * se, hi = mean + 1.96 * se)]
fwrite(sm, "burden_tier_scheme_means.csv"); fwrite(rbindlist(STR), "burden_tier_scheme_trend.csv")
tick("Sleep-category comparisons done")
