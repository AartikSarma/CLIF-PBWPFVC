# =============================================================================
# Unit tests for the surrogate analysis (synthetic CLIF only)
# =============================================================================
# Run after surrogate_extract.R on synthetic CLIF:  uvr run code/supplement/surrogate_tests.R
# Prints "all surrogate tests passed" or stops at the first failure.
# =============================================================================

# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
suppressPackageStartupMessages({ library(dplyr); library(arrow) })
source("utils/config.R")
source(file.path("code", "lib", "surrogate_common.R"))
source(file.path("code", "dev", "surrogate_generator.R"))
if (!identical(config$base_site, "synthetic_clif")) stop("surrogate_tests.R runs on synthetic CLIF only.")

check <- function(ok, what) { if (!isTRUE(ok)) stop("FAILED: ", what); message("  ok  ", what) }
near <- function(a, b, tol = 1e-6) isTRUE(all(abs(a - b) < tol))

base <- valid_cohort(prepare_surrogate(arrow::read_parquet(file.path(config$intermediate_site, "analysis_surrogate.parquet"))))
native <- make_site(base, "synth_A", 1)
mech_base <- "log_vt + peep_set + zlsf + ns(bmi, 3)"
prep <- function(d) d %>% mutate(log_vt = log(tidal_volume_set))

message("1. Exact recovery without noise or rounding")
for (truth in c("pfvc", "pfvc_age25", "pva", "ptlc")) {
  d <- prep(plant(native, "synth_A", truth, 2, noise = FALSE, round = FALSE))
  v <- d[d$cohort == "vent", ]
  vm <- v %>% filter(!is.na(crs)) %>% mutate(log_crs = log(crs))
  f <- fit_two_size(vm, "log_crs", truth, "none", mech_base)
  check(near(f$b1, 0) && near(f$b2, 1), paste("compliance, truth", truth, ": b1 = 0, b2 = 1"))
  fa <- fit_two_size(vm, "log_crs", truth, "age", mech_base)
  check(near(fa$b1, 0) && near(fa$b2, 1), paste("compliance, truth", truth, ", age-adjusted: b1 = 0, b2 = 1"))
  vp <- v %>% filter(!is.na(psv_vt)) %>% mutate(log_psv = log(psv_vt))
  p <- fit_two_size(vp, "log_psv", truth, "none", "psv_ps + psv_peep")
  check(near(p$b1, 0) && near(p$b2, 1), paste("pressure-support VT, truth", truth, ": b1 = 0, b2 = 1"))
  m <- suppressWarnings(stats::glm(stats::as.formula("deceased ~ log_pbw + log(get(truth)) + log_vt + zlsf + ns(age, 4)"),
                                   data = v, family = stats::quasibinomial()))
  check(near(stats::coef(m)[[3]], -PLANT_DEFAULTS$death_strain, 1e-5) && near(stats::coef(m)[[2]], 0, 1e-5),
        paste("mortality, truth", truth, ": b2 = -strain, b1 = 0 (age-adjusted)"))
}
# Negative control for the method only (never a site, recovery or report world): if
# compliance did scale with PBW, the two-term model would say so (b1 = 1, b2 = 0).
check(inherits(try(plant(native, "synth_A", "pbw", 2), silent = TRUE), "try-error"), "PBW is refused as a planted truth")
d <- prep(plant(native, "synth_A", "pbw", 2, noise = FALSE, round = FALSE, allow_pbw = TRUE))
vm <- d[d$cohort == "vent", ] %>% filter(!is.na(crs)) %>% mutate(log_crs = log(crs))
for (a in names(SURROGATE_SIZES)) {
  f <- fit_two_size(vm, "log_crs", a, "none", mech_base)
  check(near(f$b1, 1) && near(f$b2, 0), paste("negative control (PBW-scaled compliance), analysed on", a, ": b1 = 1, b2 = 0"))
}

message("1b. Head-to-head: the encompassing model gives the true size 1 and the other 0")
for (pr in alt_pairs()) for (truth in pr) {
  d <- prep(plant(native, "synth_A", truth, 2, noise = FALSE, round = FALSE))
  vm <- d[d$cohort == "vent", ] %>% filter(!is.na(crs)) %>% mutate(log_crs = log(crs))
  h <- fit_head_to_head(vm, "log_crs", pr[1], pr[2], "none", mech_base)
  bt <- if (truth == pr[1]) h$b_i else h$b_j; bo <- if (truth == pr[1]) h$b_j else h$b_i
  check(near(bt, 1, 1e-5) && near(bo, 0, 1e-5), paste0("compliance, ", pr[1], " vs ", pr[2], ", truth ", truth))
}
check(identical(h2h_verdict(c(0.01, 0.5, 0.01, 0.5), c(0.5, 0.01, 0.01, 0.5)),
                c("i preferred", "j preferred", "both add", "not separable")), "head-to-head verdicts")

dA <- prep(plant(native, "synth_A", "pfvc", 2, noise = FALSE, round = FALSE))
vA <- dA[dA$cohort == "vent", ] %>% filter(!is.na(crs)) %>% mutate(log_crs = log(crs))
check(fit_head_to_head(vA, "log_crs", "pfvc", "pfvc_age25", "age", mech_base)$verdict == "not identifiable",
      "PFVC vs PFVC at 25, age-adjusted: not identifiable (they differ only by the age curve)")
check(fit_head_to_head(vA, "log_crs", "pva", "ptlc", "none", mech_base)$verdict == "not identifiable",
      "alveolar volume vs TLC: not identifiable (nearly the same variable)")

message("1c. Valid ranges: a truth undefined over 80 leaves those patients out of its world")
pt <- plant(native, "synth_A", "ptlc", 2)
check(all(pt$age <= 80) && any(native$age > 80) && nrow(pt) == sum(!is.na(native$ptlc)), "TLC world holds only patients with TLC defined")
check(nrow(plant(native, "synth_A", "pfvc", 2)) == nrow(native), "PFVC world keeps every patient (18-89)")

message("2. The titration trap at site C pulls pressure-support VT towards PBW")
nc <- make_site(base, "synth_C", 1)
dc <- prep(plant(nc, "synth_C", "pfvc", 2, noise = FALSE, round = FALSE))
vp <- dc[dc$cohort == "vent", ] %>% filter(!is.na(psv_vt)) %>% mutate(log_psv = log(psv_vt))
p <- fit_two_size(vp, "log_psv", "pfvc", "none", "psv_ps + psv_peep")
check(near(p$b1, 0.4) && near(p$b2, 0.6), "site C: b1 = titration share (0.4), b2 = 1 - 0.4")

message("3. Refusals, E-values, masking, reproducibility")
check(inherits(try(adjustment_terms("sex_height"), silent = TRUE), "try-error"), "sex + height adjustment is refused")
check(inherits(try(adjustment_terms("all"), silent = TRUE), "try-error"), "all-inputs adjustment is refused")
check(near(evalue_rr(2), 2 + sqrt(2)) && near(evalue_rr(0.5), 2 + sqrt(2)), "E-value of RR 2 (and 1/2) is 2 + sqrt(2)")
check(evalue_with_ci(1.5, 0.9, 2.5)$e_ci == 1, "E-value of a CI crossing 1 is 1")
check(identical(mask_small(c(0, 3, 10, NA)), c("0", "<10", "10", NA)), "counts 1-9 are masked")
mx <- mask_export(tibble(grouping = "g", n = c(4, 25), lambda_mean = c(0.1, 0.2), deaths_n = c(3, 40)), group_estimates = "lambda_mean")
check(identical(mx$n, c("<10", "25")) && is.na(mx$lambda_mean[1]) && mx$lambda_mean[2] == 0.2 && identical(mx$deaths_n, c("<10", "40")),
      "export masking: small counts masked and small-group estimates blanked")
check(inherits(try(assert_export_safe(tibble(n = c(5, 30))), silent = TRUE), "try-error"), "export check refuses an unmasked small count")
check(!inherits(try(assert_export_safe(mx), silent = TRUE), "try-error"), "export check passes a masked table")
a1 <- plant(native, "synth_A", "pfvc", 7); a2 <- plant(native, "synth_A", "pfvc", 7)
check(identical(a1$crs, a2$crs) && identical(a1$deceased, a2$deceased), "the same seed gives the same site")
check(identical(make_site(base, "synth_B", 3)$hospitalization_id, make_site(base, "synth_B", 3)$hospitalization_id), "site resampling is reproducible")
check(!any(make_site(base, "synth_B", 3)$hospitalization_id %in% base$hospitalization_id), "synthetic sites carry new ids")

message("4. E-values agree with the EValue package")
ev <- EValue::evalues.OLS(est = 0.3, se = 0.1, sd = 1.2, delta = 0.1)
r <- approx_rr(0.3, 0.1, 0.1, "gaussian", 1.2); e <- evalue_with_ci(r[["rr"]], r[["lo"]], r[["hi"]])
check(near(e$e_est, ev["E-values", "point"]) && near(e$e_ci, ev["E-values", "lower"]), "continuous outcome: evalues.OLS")
ev2 <- EValue::evalues.OR(est = exp(0.5), lo = exp(0.5 - 1.96 * 0.2), hi = exp(0.5 + 1.96 * 0.2), rare = FALSE)
r2 <- approx_rr(0.5, 0.2, 1, "binomial"); e2 <- evalue_with_ci(r2[["rr"]], r2[["lo"]], r2[["hi"]])
check(near(e2$e_est, ev2["E-values", "point"]) && near(e2$e_ci, ev2["E-values", "lower"]), "common binary outcome: evalues.OR(rare = FALSE)")

message("5. Pooling three identical sites returns the site estimate")
fe <- metafor::rma(yi = rep(0.8, 3), sei = rep(0.1, 3), method = "EE")
check(near(as.numeric(fe$b), 0.8) && near(fe$se, 0.1 / sqrt(3)), "common effect of three identical estimates")

message("all surrogate tests passed")
