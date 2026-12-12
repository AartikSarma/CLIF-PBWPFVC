# =============================================================================
# Shared code for the surrogate analysis: is PBW a biased surrogate for lung size?
# =============================================================================
# Sourced by surrogate_analysis.R, surrogate_recovery.R, surrogate_tests.R and
# code/tools/make_synthetic_sites.R. It reads and writes no files. The plan is
# code/supplement/SURROGATE_PLAN.md.
#
# The model. For an outcome Y that should scale with lung size,
#     Y = b1 * log PBW + b2 * log alt + covariates
# which is the same model as
#     Y = (b1 + b2) * log PBW - b2 * lambda,   lambda = log(PBW / alt)
# so gamma = -b2 is the association of the error lambda with Y at a fixed PBW. If alt
# is the true size and Y scales with it, b1 = 0 and b2 = the scaling exponent.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(splines)
})

# The alternative sizes (litres), GLI reference equations (script 03).
SURROGATE_SIZES <- c(pfvc = "PFVC (GLI 2012)", pfvc_age25 = "PFVC at age 25",
                     pva = "Alveolar volume (GLI 2017)", ptlc = "TLC (GLI 2021)",
                     pfvc_gl = "PFVC (GLI Global)", pfvc_gl_age25 = "PFVC (GLI Global) at age 25")
# GLI 2012 PFVC stays the main size. GLI Global (2022) is its race-neutral successor,
# a sensitivity size (added 2026-12-12), with its age-25 version beside it.
# FRC (GLI 2021) is not a candidate (dropped 2026-12-10): it rises with age while the
# functional lung volume falls, so it cannot stand for the size that sets strain.

# The adjustment sets, one input at a time (the PI's design). Age + race was dropped
# (2026-12-12): age and race are each kept alone.
# Sex + height leaves log PBW with no variation, and all four inputs leave lambda with
# only formula nonlinearity, so both are refused rather than fitted.
SURROGATE_ADJUSTMENTS <- c(
  none     = "",
  age      = "ns(age, 4)",
  sex      = "female",
  height   = "ns(height_cm, 3)",
  race     = "race3"
)
REFUSED_ADJUSTMENTS <- c(sex_height = "sex + height leaves log PBW with no variation, so b1 is not identified",
                         all = "age, sex, race and height together leave lambda with only formula nonlinearity")
adjustment_terms <- function(adj) {
  if (adj %in% names(REFUSED_ADJUSTMENTS))
    stop("adjustment '", adj, "' is refused: ", REFUSED_ADJUSTMENTS[[adj]])
  if (!adj %in% names(SURROGATE_ADJUSTMENTS))
    stop("unknown adjustment '", adj, "'; use one of ", paste(names(SURROGATE_ADJUSTMENTS), collapse = ", "))
  SURROGATE_ADJUSTMENTS[[adj]]
}

# A row whose lambda has less residual variation than this (log units) after the
# adjustment is not interpreted (shown greyed in the report).
IDENTIFIABLE_SD <- 0.02

# The analysable cohort (amendment 1): PBW and PFVC defined. Every other size is used
# where its own reference equation is valid (rspiro returns NA outside it: TLC
# stop at 80), so each analysis uses its own valid range and a head-to-head uses the
# intersection.
valid_cohort <- function(d) d[!is.na(d$pbw) & d$pbw > 0 & !is.na(d$pfvc) & d$pfvc > 0, , drop = FALSE]
size_ok <- function(d, s) !is.na(d[[s]]) & d[[s]] > 0

# Standard derived columns, whatever the source table.
prepare_surrogate <- function(d) {
  d %>% mutate(
    age = age_at_admission,
    female = as.integer(sex_category == "Female"),
    race3 = factor(dplyr::case_when(race_category == "WHITE" ~ "White",
                                    race_category == "BLACK" ~ "Black",
                                    TRUE ~ "Other"), levels = c("White", "Black", "Other")),
    log_pbw = log(pbw)
  )
}

z <- function(x) { m <- mean(x, na.rm = TRUE); s <- sd(x, na.rm = TRUE); if (!is.finite(s) || s == 0) x * 0 else (x - m) / s }

# Severity: log SF on one scale shared by the cohorts (2026-12-12), standardised over
# the ventilated and control patients together, not within each cohort, so a control and
# a ventilated patient with the same SF have the same zlsf.
add_severity <- function(d) {
  d %>% mutate(zlsf = { v <- log(sf_ratio); v[is.na(v)] <- mean(v, na.rm = TRUE); z(v) })
}

# ---- E-values (VanderWeele & Ding 2017) ----------------------------------------
evalue_rr <- function(rr) {
  rr <- ifelse(rr < 1, 1 / rr, rr)
  rr + sqrt(rr * (rr - 1))
}
# rr, lo, hi on the risk-ratio scale; E-value of the estimate and of the CI limit
# nearer the null (1 if the interval crosses 1).
evalue_with_ci <- function(rr, lo, hi) {
  e_est <- evalue_rr(rr)
  crosses <- lo <= 1 & hi >= 1
  near <- ifelse(rr >= 1, lo, hi)
  e_ci <- ifelse(crosses, 1, evalue_rr(near))
  list(e_est = e_est, e_ci = e_ci)
}
# Convert a coefficient (per unit of the exposure contrast) to an approximate RR.
#   gaussian: d = coef * delta / sigma, RR ~ exp(0.91 d)   (VanderWeele 2017, continuous outcomes)
#   binomial: OR = exp(coef * delta), RR ~ sqrt(OR)        (common outcome, > 15%)
approx_rr <- function(coef, se, delta, family, sigma = NA_real_) {
  if (family == "gaussian") {
    d <- coef * delta / sigma; sd_d <- abs(se * delta / sigma)
    rr <- exp(0.91 * d); lo <- exp(0.91 * d - 1.78 * sd_d); hi <- exp(0.91 * d + 1.78 * sd_d)
  } else {
    rr <- sqrt(exp(coef * delta)); lo <- sqrt(exp((coef - 1.96 * se) * delta)); hi <- sqrt(exp((coef + 1.96 * se) * delta))
  }
  c(rr = rr, lo = min(lo, hi), hi = max(lo, hi))
}

# ---- The two-size fit ----------------------------------------------------------
# outcome: column name; base: covariate string; family: "gaussian" or "binomial".
# expect_b2: the value of b2 expected if alt is the true size (tested beside b2 = 0).
# Returns one row: b1, b2 and their SEs, gamma = -b2 (lambda at fixed PBW), the tests,
# the E-values for 0.1 log units and for one residual SD of lambda, and n.
fit_two_size <- function(d, outcome, alt, adj = "none", base = "", family = "gaussian",
                         expect_b2 = NA_real_, min_n = 30) {
  adj_t <- adjustment_terms(adj)
  dd <- d
  dd$log_alt <- log(dd[[alt]])
  dd$lambda <- dd$log_pbw - dd$log_alt
  rhs <- paste(c("log_pbw", "log_alt", if (nzchar(base)) base, if (nzchar(adj_t)) adj_t), collapse = " + ")
  f <- stats::as.formula(paste(outcome, "~", rhs))
  vars <- all.vars(f)
  dd <- dd[stats::complete.cases(dd[, vars, drop = FALSE]), , drop = FALSE]
  out <- tibble(outcome = outcome, alt = alt, adjustment = adj, n = nrow(dd))
  na_row <- mutate(out, b1 = NA_real_, se_b1 = NA_real_, b2 = NA_real_, se_b2 = NA_real_, cov_b1b2 = NA_real_,
                   p_b1_zero = NA_real_, p_b2_zero = NA_real_, p_b2_expected = NA_real_, p_ratio_only = NA_real_,
                   sum_b = NA_real_, gamma = NA_real_, se_gamma = NA_real_, lambda_resid_sd = NA_real_,
                   sigma = NA_real_, n_events = NA_real_,
                   rr_01 = NA_real_, e_01 = NA_real_, e_01_ci = NA_real_, rr_sd = NA_real_, e_sd = NA_real_, e_sd_ci = NA_real_)
  if (nrow(dd) < min_n) return(na_row)
  fit <- tryCatch(if (family == "gaussian") stats::lm(f, data = dd) else
                    suppressWarnings(stats::glm(f, data = dd, family = stats::binomial())),
                  error = function(e) NULL)
  if (is.null(fit)) return(na_row)
  cf <- stats::coef(fit); V <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  if (is.null(V) || any(is.na(cf[c("log_pbw", "log_alt")]))) return(na_row)
  b <- cf[c("log_pbw", "log_alt")]; Vb <- V[c("log_pbw", "log_alt"), c("log_pbw", "log_alt")]
  se <- sqrt(diag(Vb))
  dfr <- if (family == "gaussian") fit$df.residual else Inf
  pt2 <- function(t) 2 * stats::pt(-abs(t), df = dfr)
  sum_b <- sum(b); se_sum <- sqrt(sum(Vb))
  sigma <- if (family == "gaussian") summary(fit)$sigma else NA_real_
  # residual SD of lambda given the adjustment and log PBW: the variation gamma is read from
  adj_rhs <- paste(c("log_pbw", if (nzchar(adj_t)) adj_t), collapse = " + ")
  lam_sd <- stats::sd(stats::resid(stats::lm(stats::as.formula(paste("lambda ~", adj_rhs)), data = dd)))
  gamma <- -b[[2]]; se_g <- se[[2]]
  e01 <- approx_rr(gamma, se_g, 0.1, family, sigma); esd <- approx_rr(gamma, se_g, lam_sd, family, sigma)
  ev01 <- evalue_with_ci(e01[["rr"]], e01[["lo"]], e01[["hi"]]); evsd <- evalue_with_ci(esd[["rr"]], esd[["lo"]], esd[["hi"]])
  mutate(out,
         b1 = b[[1]], se_b1 = se[[1]], b2 = b[[2]], se_b2 = se[[2]], cov_b1b2 = Vb[1, 2],
         p_b1_zero = pt2(b[[1]] / se[[1]]),
         p_b2_zero = pt2(b[[2]] / se[[2]]),
         p_b2_expected = if (is.na(expect_b2)) NA_real_ else pt2((b[[2]] - expect_b2) / se[[2]]),
         p_ratio_only = pt2(sum_b / se_sum),
         sum_b = sum_b, gamma = gamma, se_gamma = se_g, lambda_resid_sd = lam_sd, sigma = sigma,
         n_events = if (family == "binomial") sum(dd[[outcome]] == 1) else NA_real_,
         rr_01 = e01[["rr"]], e_01 = ev01$e_est, e_01_ci = ev01$e_ci,
         rr_sd = esd[["rr"]], e_sd = evsd$e_est, e_sd_ci = evsd$e_ci)
}

# The observed benchmark beside every E-value: the approximate RR per SD of each
# demographic input (age, height) or for each group (female, Black) on the same
# outcome and base covariates, without the sizes. Since lambda is an exact function of
# these, an unmeasured confounder needs only an association of this order to matter.
demographic_benchmark <- function(d, outcome, base = "", family = "gaussian") {
  terms <- c(age = "z(age)", height = "z(height_cm)", female = "female", black = "I(race3 == 'Black')")
  purrr::map_dfr(names(terms), function(nm) {
    f <- stats::as.formula(paste(outcome, "~", paste(c(terms[[nm]], if (nzchar(base)) base), collapse = " + ")))
    dd <- d[stats::complete.cases(d[, intersect(all.vars(f), names(d)), drop = FALSE]), , drop = FALSE]
    fit <- tryCatch(if (family == "gaussian") stats::lm(f, data = dd) else
                      suppressWarnings(stats::glm(f, data = dd, family = stats::binomial())), error = function(e) NULL)
    if (is.null(fit)) return(tibble(outcome = outcome, demographic = nm, rr = NA_real_))
    co <- stats::coef(fit)[[2]]; s <- sqrt(stats::vcov(fit)[2, 2])
    sigma <- if (family == "gaussian") summary(fit)$sigma else NA_real_
    rr <- approx_rr(co, s, 1, family, sigma)[["rr"]]
    tibble(outcome = outcome, demographic = nm, rr = ifelse(rr < 1, 1 / rr, rr))
  })
}

# ---- Identifiability ---------------------------------------------------------------
# Residual SD of lambda and of log alt after each adjustment set (no outcome read).
identifiability <- function(d) {
  purrr::map_dfr(intersect(names(SURROGATE_SIZES), names(d)), function(alt) {
    dd <- d; dd$lambda <- dd$log_pbw - log(dd[[alt]]); dd$log_alt <- log(dd[[alt]])
    dd <- dd[!is.na(dd$lambda), , drop = FALSE]
    purrr::map_dfr(names(SURROGATE_ADJUSTMENTS), function(adj) {
      t <- adjustment_terms(adj)
      r_l <- if (nzchar(t)) stats::resid(stats::lm(stats::as.formula(paste("lambda ~", t)), data = dd)) else dd$lambda - mean(dd$lambda)
      r_a <- if (nzchar(t)) stats::resid(stats::lm(stats::as.formula(paste("log_alt ~", t)), data = dd)) else dd$log_alt - mean(dd$log_alt)
      r_p <- if (nzchar(t)) stats::resid(stats::lm(stats::as.formula(paste("log_pbw ~", t)), data = dd)) else dd$log_pbw - mean(dd$log_pbw)
      tibble(alt = alt, adjustment = adj, n = nrow(dd),
             sd_lambda = stats::sd(r_l), share_lambda_left = stats::sd(r_l) / stats::sd(dd$lambda),
             sd_log_alt = stats::sd(r_a), sd_log_pbw = stats::sd(r_p),
             cor_pbw_alt = suppressWarnings(stats::cor(r_p, r_a)),
             identifiable = stats::sd(r_l) >= IDENTIFIABLE_SD)
    })
  })
}

# ---- Normalised elastance ----------------------------------------------------------
# The right size makes Ers x size least dependent on the demographics. For each size
# (PBW and the alternatives), log(Ers x size) is regressed on each input alone; the
# summary is the sum of squared standardised gradients (t statistics) and the
# gradient per SD.
elastance_gradients <- function(d, base = "") {
  sizes <- c(pbw = "PBW", SURROGATE_SIZES); sizes <- sizes[names(sizes) %in% names(d)]
  terms <- c(age = "z(age)", height = "z(height_cm)", female = "female", black = "I(race3 == 'Black')")
  purrr::map_dfr(names(sizes), function(s) {
    dd <- d; dd$y <- log(dd$ers * dd[[s]])
    dd <- dd[is.finite(dd$y), , drop = FALSE]
    purrr::map_dfr(names(terms), function(nm) {
      f <- stats::as.formula(paste("y ~", paste(c(terms[[nm]], if (nzchar(base)) base), collapse = " + ")))
      fit <- stats::lm(f, data = dd)
      co <- stats::coef(fit)[[2]]; se <- sqrt(stats::vcov(fit)[2, 2])
      tibble(size = s, demographic = nm, n = stats::nobs(fit), gradient = co, se = se, t = co / se,
             sd_log_norm_ers = stats::sd(dd$y))
    })
  })
}

# ---- Head-to-head between alternatives (amendment 1) ---------------------------------
# Encompassing model on the patients for whom both sizes are valid:
#   Y = b0 log PBW + bi log alt_i + bj log alt_j + covariates
# Wald test that each alternative adds to the other, and the AIC of each two-term model
# (PBW + one alternative) on the same sample. If alt_i is the size Y scales with, bi is
# the scaling exponent and bj = 0.
fit_head_to_head <- function(d, outcome, alt_i, alt_j, adj = "none", base = "", family = "gaussian", min_n = 30) {
  adj_t <- adjustment_terms(adj)
  dd <- d; dd$la_i <- log(dd[[alt_i]]); dd$la_j <- log(dd[[alt_j]])
  extra <- c(if (nzchar(base)) base, if (nzchar(adj_t)) adj_t)
  f_ij <- stats::as.formula(paste(outcome, "~", paste(c("log_pbw", "la_i", "la_j", extra), collapse = " + ")))
  dd <- dd[stats::complete.cases(dd[, all.vars(f_ij), drop = FALSE]), , drop = FALSE]
  out <- tibble(outcome = outcome, alt_i = alt_i, alt_j = alt_j, adjustment = adj, n = nrow(dd))
  na <- mutate(out, b_i = NA_real_, se_i = NA_real_, b_j = NA_real_, se_j = NA_real_, cov_ij = NA_real_,
               p_i_adds = NA_real_, p_j_adds = NA_real_, aic_i = NA_real_, aic_j = NA_real_, pair_resid_sd = NA_real_,
               verdict = NA_character_)
  if (nrow(dd) < min_n) return(na)
  # what is left of log(alt_i / alt_j) given log PBW and the adjustment: below the
  # identifiability floor the pair cannot be told apart (e.g. PFVC and PFVC at 25 once
  # age is adjusted for, since they differ only by GLI's age curve)
  dd$diff_ij <- dd$la_i - dd$la_j
  pair_sd <- stats::sd(stats::resid(stats::lm(stats::as.formula(paste("diff_ij ~", paste(c("log_pbw", if (nzchar(adj_t)) adj_t), collapse = " + "))), data = dd)))
  fitf <- function(f) tryCatch(if (family == "gaussian") stats::lm(f, data = dd) else
    suppressWarnings(stats::glm(f, data = dd, family = stats::binomial())), error = function(e) NULL)
  m <- fitf(f_ij)
  m_i <- fitf(stats::as.formula(paste(outcome, "~", paste(c("log_pbw", "la_i", extra), collapse = " + "))))
  m_j <- fitf(stats::as.formula(paste(outcome, "~", paste(c("log_pbw", "la_j", extra), collapse = " + "))))
  if (is.null(m) || is.null(m_i) || is.null(m_j) || any(is.na(stats::coef(m)[c("la_i", "la_j")]))) return(na)
  cf <- stats::coef(m); V <- stats::vcov(m)
  se <- sqrt(diag(V)[c("la_i", "la_j")])
  dfr <- if (family == "gaussian") m$df.residual else Inf
  p <- 2 * stats::pt(-abs(cf[c("la_i", "la_j")] / se), df = dfr)
  verdict <- if (pair_sd < IDENTIFIABLE_SD) "not identifiable" else h2h_verdict(p[[1]], p[[2]])
  mutate(out, b_i = cf[["la_i"]], se_i = se[[1]], b_j = cf[["la_j"]], se_j = se[[2]], cov_ij = V["la_i", "la_j"],
         p_i_adds = p[[1]], p_j_adds = p[[2]], aic_i = stats::AIC(m_i), aic_j = stats::AIC(m_j), pair_resid_sd = pair_sd,
         verdict = verdict)
}
h2h_verdict <- function(p_i, p_j, alpha = 0.05) dplyr::case_when(
  is.na(p_i) | is.na(p_j) ~ NA_character_,
  p_i < alpha & p_j >= alpha ~ "i preferred",
  p_j < alpha & p_i >= alpha ~ "j preferred",
  p_i < alpha & p_j < alpha ~ "both add",
  TRUE ~ "not separable")
# Head-to-head pairs: every pair of the main sizes, and each GLI Global size against its
# GLI 2012 counterpart (the sensitivity sizes are not paired with the rest).
SENSITIVITY_SIZES <- c("pfvc_gl", "pfvc_gl_age25")
alt_pairs <- function() {
  a <- setdiff(names(SURROGATE_SIZES), SENSITIVITY_SIZES)
  c(utils::combn(a, 2, simplify = FALSE),
    Filter(function(pr) all(pr %in% names(SURROGATE_SIZES)), list(c("pfvc", "pfvc_gl"), c("pfvc_age25", "pfvc_gl_age25"))))
}

# ---- Masking (amendment 1: every exported file is ready to leave the site) -------
MIN_CELL <- 10
COUNT_COLUMNS <- "(^n$|_n$|^n_|^deaths$|^n_events$|^rows$)"
mask_small <- function(x, threshold = MIN_CELL) {
  if (is.character(x)) return(x)
  ifelse(!is.na(x) & x > 0 & x < threshold, paste0("<", threshold), as.character(x))
}
# Mask count columns; where a row describes a group (subgroup rows of the distribution
# table), blank its estimates when the group is smaller than the threshold.
mask_export <- function(x, threshold = MIN_CELL, group_estimates = character()) {
  cnt <- grep(COUNT_COLUMNS, names(x), value = TRUE)
  if (length(group_estimates) && "n" %in% names(x) && is.numeric(x$n)) {
    small <- !is.na(x$n) & x$n > 0 & x$n < threshold
    for (g in intersect(group_estimates, names(x))) x[[g]][small] <- NA
  }
  for (cn in cnt) if (is.numeric(x[[cn]])) x[[cn]] <- mask_small(x[[cn]], threshold)
  x
}
# Refuse to write a table that still holds an unmasked small count.
assert_export_safe <- function(x, threshold = MIN_CELL, what = "table") {
  for (cn in grep(COUNT_COLUMNS, names(x), value = TRUE)) {
    v <- suppressWarnings(as.numeric(x[[cn]]))
    if (any(!is.na(v) & v > 0 & v < threshold)) stop("export check: ", what, " column ", cn, " holds a count under ", threshold)
  }
  invisible(x)
}
