# =============================================================================
# Planted-signal recovery for the core pipeline (dev; synthetic data only)
# =============================================================================
# Reads the masked site tables of the three planted worlds made by
# dev/make_planted_core.R (run as sites synthetic_core_null / _small / _large) and lines
# each core estimate up against the value planted in that world:
#   04 T7    death       gamma (per log unit of lambda at fixed PBW and VT)   = THETA
#   05 T4    compliance  b2 on log PFVC (b1 on log PBW = 0)                   = B_CRS
#   05 T5    PS tidal vol b2 on log PFVC (b1 = 0)                             = B_PSV
#   06       lab slopes  gamma, injury direction, per log unit per day         = BETA
#   06 T8    index labs  gamma at the index (nothing planted there)            = 0
#   06       controls    gamma in the never-intubated controls (no planting)   = 0
#   07       lambda: nominal planted 10 x BETA (dy is 100 x the daily change in the log marker,
#            lambda per 0.1 log units; the plant adds BETA x strain per ventilator day)
#   03       VT/PFVC vs VT/PBW for death: delta AIC (negative favours VT/PFVC)
#   08       joint models: the PFVC term of the longitudinal and hazard parts
# Usage: Rscript code/dev/planted_core_recovery.R <results root> [out.csv]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(purrr); library(tidyr); library(splines) })
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[[1]] else "results"
out  <- if (length(args) > 1) args[[2]] else file.path(root, "planted_core_recovery.csv")
inter <- if (length(args) > 2) args[[3]] else file.path(dirname(root), "intermediate")
# 08's longitudinal model has log PFVC (standardised) but no log PBW, and log PFVC is the
# only term that interacts with time (VT/PBW and the demographics enter the level only).
# The planted slope BETA x s x day therefore loads on PFVC x day through the projection of
# the strain on log PFVC alone: planted value BETA x c, c = minus the coefficient of
# standardised log PFVC in lm(s ~ z), the same with or without the adjustment
# (ventilated gated cohort; the joint model standardises within its own panel, so c is
# approximate).
jm_projection <- function(w) {
  p <- file.path(inter, paste0("synthetic_core_", w, SUFFIX), "analysis_cross_sectional.parquet")
  if (!file.exists(p) || !requireNamespace("nanoparquet", quietly = TRUE)) return(c(unadjusted = NA_real_, adjusted = NA_real_))
  d <- nanoparquet::read_parquet(p); d <- d[is.finite(d$pbw) & is.finite(d$pfvc) & is.finite(d$vtpbw) & d$vtpbw > 0, ]
  st <- log(d$vtpbw * d$pbw / d$pfvc); z <- (log(d$pfvc) - mean(log(d$pfvc))) / sd(log(d$pfvc))
  cz <- -coef(lm(st ~ z))[["z"]]
  c(unadjusted = cz, adjusted = cz)
}
SUFFIX <- Sys.getenv("PBWPFVC_RECOVERY_SUFFIX", "")  # replicate worlds: "_r1", ...
truth <- list(null = c(theta = 0, b_crs = 0, b_psv = 0, beta = 0), small = c(theta = 1, b_crs = 0.5, b_psv = 0.5, beta = 0.05),
              large = c(theta = 3, b_crs = 1, b_psv = 1, beta = 0.15),
              confnull = c(theta = 0, b_crs = 0, b_psv = 0, beta = 0),  # confnull: age and race act on death directly
              confall = c(theta = 0, b_crs = 0, b_psv = 0, beta = 0))   # confall: age and race act on death, compliance and marker slopes
worlds <- setNames(seq_along(truth) - 1, names(truth))
worlds <- worlds[file.exists(file.path(root, paste0("synthetic_core_", names(worlds), SUFFIX)))]
rd <- function(w, sub, name) {
  p <- file.path(root, paste0("synthetic_core_", w, SUFFIX), sub, paste0(name, "_synthetic_core_", w, SUFFIX, ".csv"))
  if (file.exists(p)) suppressWarnings(read_csv(p, show_col_types = FALSE, col_types = cols(.default = "c"))) %>% type_convert(col_types = cols()) else NULL
}
row <- function(w, analysis, estimand, planted, est, se, n, note = "") {
  tibble(world = w, analysis, estimand, planted, est, se, lo = est - 1.96 * se, hi = est + 1.96 * se, n = as.character(n), note)
}
res <- map_dfr(names(worlds), function(w) {
  t <- truth[[w]]; out <- list()
  m <- rd(w, "surrogate", "surrogate_mortality")
  if (!is.null(m)) out$m <- with(m %>% filter(adjustment == "none"), row(w, "04 death (T7)", "gamma", t[["theta"]], gamma, se_gamma, n))
  ma <- if (!is.null(m)) m %>% filter(adjustment != "none") else NULL
  if (!is.null(ma) && nrow(ma)) out$ma <- pmap_dfr(ma, function(...) { x <- list(...);
    row(w, paste0("04 death (T7), adjusted for ", x$adjustment), "gamma", t[["theta"]], x$gamma, x$se_gamma, x$n,
        sprintf("lambda residual SD %.3f", x$lambda_resid_sd)) })
  for (spec in list(list("surrogate_compliance", "05 compliance (T4)", "b_crs", "primary (given log VT)"),
                    list("surrogate_psv", "05 PS tidal volume (T5)", "b_psv", "all minimal support"))) {
    d <- rd(w, "surrogate", spec[[1]])
    if (is.null(d)) next
    d <- d %>% filter(model == spec[[4]])
    out[[spec[[1]]]] <- pmap_dfr(d, function(...) { x <- list(...); bind_rows(
      row(w, paste0(spec[[2]], if (x$adjustment != "none") paste0(", adjusted for ", x$adjustment)), "b2 (log PFVC)", t[[spec[[3]]]], x$b2, x$se_b2, x$n),
      row(w, paste0(spec[[2]], if (x$adjustment != "none") paste0(", adjusted for ", x$adjustment)), "b1 (log PBW)", 0, x$b1, x$se_b1, x$n)) })
  }
  q <- rd(w, "surrogate", "injury_quick")
  if (!is.null(q)) out$q <- pmap_dfr(q %>% filter(!is.na(gamma)), function(...) { x <- list(...)
    planted <- if (x$marker %in% c("platelets", "creatinine") && grepl("^ventilated", x$arm)) t[["beta"]] else 0
    row(w, paste0("06 ", x$marker, " slope, ", x$arm, if (x$adjustment != "none") paste0(", adjusted for ", x$adjustment)),
        "gamma (injury direction)", planted, x$gamma, x$se_gamma, x$n) })
  nc <- rd(w, "surrogate", "surrogate_negative_control")
  if (!is.null(nc)) out$nc <- pmap_dfr(nc %>% filter(!is.na(gamma)), function(...) { x <- list(...)
    row(w, paste0("06 T8 ", x$model, if (x$adjustment != "none") paste0(", adjusted for ", x$adjustment)), "gamma (index level)", 0, x$gamma, x$se_gamma, x$n) })
  lg <- rd(w, "surrogate", "injury_lag")
  if (!is.null(lg)) out$lg <- pmap_dfr(lg %>% filter(term == "lambda", adjustment == "none"), function(...) { x <- list(...)
    row(w, paste0("07 ", x$marker, " lag ", x$lag, ", ", x$model), "lambda (% per day per 0.1, toward injury)", 10 * t[["beta"]], x$est, x$se, x$n_patients) })
  a <- rd(w, "cross_sectional", "aic_comparison_all")
  if (!is.null(a)) out$a <- with(a %>% filter(exposure == "VT/PFVC"),
    row(w, paste0("03 VT/PFVC vs VT/PBW (death, ", ifelse(outcome == "Mortality", "adjusted models", "SOFA + SF only"), ")"), "delta AIC", NA_real_, delta_AIC, NA_real_, n_obs, sprintf("evidence ratio %.3g", evidence_ratio)))
  rr <- rd(w, "cross_sectional", "regression_results_long")
  if (!is.null(rr)) out$rr <- with(rr %>% filter(analysis == "Mortality", term %in% c("vtpfvc", "vtpbw")) %>%
                                     distinct(model_spec, adjustment, term, .keep_all = TRUE),
    row(w, paste0("03 ", model_spec, " (", adjustment, ")"), paste0("log OR per unit: ", term),
        ifelse(term == "vtpbw" & model_spec == "VT/PFVC + VT/PBW", 0, NA_real_), log(estimate), std_error, n_obs))
  jm <- bind_rows(lapply(list(rd(w, "injury", "jm_estimates_pfvc_7d"), rd(w, "injury", "jm_estimates_rrtcause_pfvc_7d")),
                         function(x) if (is.null(x)) NULL else mutate(x, across(any_of(c("n_deaths", "n_extubations", "n_rrt", "n_obs", "n_patients")), as.character))))
  if (!nrow(jm)) jm <- NULL
  if (!is.null(jm)) { cc <- jm_projection(w)
    out$jm <- with(jm %>% filter(block == "longitudinal", term == "log_pfvc_sd:vent_day"), {
      dir <- ifelse(marker == "platelets", 1, -1)   # larger PFVC protects: platelets fall less, creatinine rises less
      row(w, paste0("08 joint model, ", marker, ", ", adjustment), "PFVC x day, protective direction, per SD per day",
          t[["beta"]] * cc[adjustment], dir * estimate, sd, n_patients, sprintf("R-hat %.3f", rhat)) }) }
  distinct(bind_rows(out))
}) %>% mutate(covered = ifelse(is.na(planted) | is.na(se), NA, lo <= planted & planted <= hi),
             excludes_0 = ifelse(is.na(se), NA, lo > 0 | hi < 0))
write_csv(res, out)
message("recovery: ", nrow(res), " rows -> ", out)
print(as.data.frame(res %>% filter(!grepl("adjusted for|07 ", analysis)) %>%
  mutate(across(c(est, se, lo, hi), ~ round(.x, 3))) %>% select(world, analysis, estimand, planted, est, lo, hi, covered, excludes_0)), row.names = FALSE)
