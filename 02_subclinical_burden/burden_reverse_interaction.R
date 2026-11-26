# =============================================================================
# Burden index: reverse-model sex/age interaction
# (long sleep ~ burden index * modifier + covariates)
#
# burden_models.R (in this folder) computes the sex/age interaction for the
# forward burden-index model (burden index ~ long sleep * modifier +
# covariates) in its section 4. This script computes the corresponding
# interaction for the reverse model (self-reported long sleep regressed on
# the burden index, by logistic regression), for all 3 burden-index scoring
# schemes, modifiers Sex and Age_2cat, UK Biobank Model A (13 covariates) and
# NHANES (10 covariates, weighted). Together with burden_models.R's forward
# interaction output, this supplies both directions of the burden-index
# interaction test referred to in the Methods ("Statistical analysis",
# "Subclinical burden" paragraph: "with interactions tested in the full
# sample ... across the 10 indicators and three index scorings").
#
# Input objects (analysis-ready; not included in this repository):
#   X    list of indicator metadata, covariate sets, per-cohort data and
#        burden-index scores; output of build_indicators_and_burden_index.R
#        (subclinical_burden_data.rds)
#
# Output:
#   burden_index_reverse_interaction.csv
# =============================================================================

suppressMessages({ library(data.table); library(survey) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

u <- X$UKB$d; n <- X$NHANES$d

pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]
gi <- function(m, pat) { k <- grep(pat, rownames(m), value = TRUE); if (!length(k)) c(NA_real_, NA_real_, NA_real_) else unname(m[k[1], c(1, 2, 4)]) }

brI <- list()
for (sc in names(X$UKB$B$scores)) for (md in c("Sex", "Age_2cat")) {
  # UK Biobank, Model A (13 covariates): reverse model
  # LS ~ scale(burden index) * modifier + covariates.
  D <- data.frame(y = X$UKB$B$scores[[sc]], LS = u$LS, Age_2cat = u$Age_2cat, as.data.frame(u)[, X$COV_A])
  D <- D[complete.cases(D), ]; D$z <- as.numeric(scale(D$y))
  cv <- paste(pick(D, setdiff(X$COV_A, c(md, if (md == "Age_2cat") "Age"))), collapse = " + ")
  v <- gi(summary(glm(as.formula(paste0("LS ~ z * ", md, " + ", cv)), D, family = binomial()))$coefficients, paste0("^z:", md))
  brI[[length(brI) + 1]] <- data.table(cohort = "UKB", scheme = sc, modifier = md, beta = v[1], se = v[2], P = v[3])

  # NHANES (10 covariates, weighted, single analysis_weight): same reverse model.
  Dn <- data.frame(y = X$NHANES$B$scores[[sc]], LS = n$LS, Age_2cat = n$Age_2cat, w = n$analysis_weight,
                    psu = n$SDMVPSU, str = n$SDMVSTRA, as.data.frame(n)[, X$COV_N])
  Dn <- Dn[!is.na(Dn$y) & !is.na(Dn$w) & Dn$w > 0 & !is.na(Dn$psu) & complete.cases(Dn[, X$COV_N]), ]
  Dn$z <- (Dn$y - mean(Dn$y)) / sd(Dn$y)
  de <- svydesign(ids = ~psu, strata = ~str, weights = ~w, data = Dn, nest = TRUE)
  cv <- paste(pick(Dn, setdiff(X$COV_N, c(md, if (md == "Age_2cat") "Age"))), collapse = " + ")
  v <- gi(summary(svyglm(as.formula(paste0("LS ~ z * ", md, " + ", cv)), design = de, family = quasibinomial()))$coefficients, paste0("^z:", md))
  brI[[length(brI) + 1]] <- data.table(cohort = "NHANES", scheme = sc, modifier = md, beta = v[1], se = v[2], P = v[3])
}
brI <- rbindlist(brI)
fwrite(brI, "burden_index_reverse_interaction.csv")
