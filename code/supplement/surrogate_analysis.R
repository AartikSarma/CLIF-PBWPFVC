# =============================================================================
# Surrogate analysis, step 2 of 2 at a site: is PBW a biased surrogate for lung size?
# =============================================================================
# Plan: code/supplement/SURROGATE_PLAN.md. Reads only this site's
# analysis_surrogate.parquet (surrogate_extract.R, or make_synthetic_sites.R for the
# synthetic sites). The same code runs on synthetic and real sites; it has no
# site-name branches and never reads a truth manifest.
#
# Every model has the PI's two-term form,  Y = b1 log PBW + b2 log alt + covariates,
# and gamma = -b2 is the association of the error lambda = log(PBW/alt) with Y at a
# fixed PBW. Sample: the common sample (every size defined, so age <= 80).
#
# Outputs (final/surrogate/, raw counts; the report masks small cells):
#   surrogate_cohort_<site>.csv             T1 the cohorts
#   surrogate_distribution_<site>.csv       T2 lambda and % of predicted volume at 6 mL/kg PBW, by subgroup
#   surrogate_identifiability_<site>.csv    T3 what is left of lambda after each adjustment
#   surrogate_compliance_<site>.csv         T4 log Crs (primary, conditioned on log VT; naive; healthier lungs)
#   surrogate_psv_<site>.csv                T5 pressure-support tidal volume (all; by PS level)
#   surrogate_elastance_<site>.csv          T6 demographic gradients of log(Ers x size)
#   surrogate_mortality_<site>.csv          T7 death, ventilated only and ventilated vs control, with E-values
#   surrogate_benchmark_<site>.csv          T7b the observed demographic RRs beside the E-values
#   surrogate_headtohead_<site>.csv         T7c every pair of alternatives in one model (amendment 1)
#   surrogate_negative_control_<site>.csv   T8 index creatinine and platelets
#   surrogate_dosing_<site>.csv             T9 the site's tidal-volume dosing rule
#   surrogate_coupling_<site>.csv           the coefficient on log VT in log Crs (0 = dP follows VT)
#   surrogate_co2_<site>.csv                T10 CO2 clearance (exploratory)
#   surrogate_fig{1..6}_*_<site>.png
#
# Settings: PBWPFVC_SURROGATE_BLOCKS (default all) = comma list of
#   distribution, mechanics, psv, mortality, headtohead, other. A real site may run the
#   outcome-free blocks (distribution) before the others.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(arrow) })
source("utils/config.R")
source(file.path("code", "supplement", "surrogate_common.R"))

site <- config$site_name
out_dir <- final_dir_for("surrogate")
blocks <- strsplit(Sys.getenv("PBWPFVC_SURROGATE_BLOCKS", "distribution,mechanics,psv,mortality,headtohead,other"), ",")[[1]]
src <- file.path(config$intermediate_site, "analysis_surrogate.parquet")
if (!file.exists(src)) stop("Missing ", src, "; run code/supplement/surrogate_extract.R first.")
raw <- arrow::read_parquet(src)
d_all <- add_severity(valid_cohort(prepare_surrogate(raw)))
vent <- d_all %>% filter(cohort == "vent") %>% mutate(log_vt = log(tidal_volume_set))
ctrl <- d_all %>% filter(cohort == "control")
message("surrogate_analysis [", site, "]: ", nrow(vent), " ventilated, ", nrow(ctrl), " controls with PBW and PFVC defined (of ",
        sum(raw$cohort == "vent"), " and ", sum(raw$cohort == "control"), ")")

# Every file written here is ready to leave the site (amendment 1): small counts masked,
# and a check refuses any table that still holds one.
min_cell <- suppressWarnings(as.integer(config$min_cell_size %||% MIN_CELL)); if (is.na(min_cell)) min_cell <- MIN_CELL
write_out <- function(x, name, group_estimates = character()) {
  x <- assert_export_safe(mask_export(x, min_cell, group_estimates), min_cell, name)
  readr::write_csv(x, file.path(out_dir, paste0("surrogate_", name, "_", site, ".csv"))); invisible(x) }
save_fig <- function(p, name, w = 10, h = 6) ggsave(file.path(out_dir, paste0("surrogate_", name, "_", site, ".png")), p, width = w, height = h, dpi = 150)
alts <- names(SURROGATE_SIZES)
adjs <- names(SURROGATE_ADJUSTMENTS)
size_label <- function(x) dplyr::recode(x, pbw = "PBW", !!!SURROGATE_SIZES)
grid_fit <- function(data, outcome, base, family = "gaussian", expect_b2 = NA_real_, adj_set = adjs, label = NA_character_)
  purrr::map_dfr(alts, function(a) purrr::map_dfr(adj_set, function(j)
    fit_two_size(data, outcome, a, j, base, family, expect_b2))) %>% mutate(model = label, .before = 1)

# ---- T1 cohort -------------------------------------------------------------------
cohort_tab <- d_all %>% group_by(cohort) %>% summarise(
  n = n(), age_mean = mean(age), female_n = sum(female == 1), black_n = sum(race3 == "Black"), other_race_n = sum(race3 == "Other"),
  height_mean = mean(height_cm), pbw_mean = mean(pbw), pfvc_mean = mean(pfvc), pfvc_age25_mean = mean(pfvc_age25),
  pva_mean = mean(pva, na.rm = TRUE), ptlc_mean = mean(ptlc, na.rm = TRUE), pfrc_mean = mean(pfrc, na.rm = TRUE),
  age_over_80_n = sum(age > 80), with_tlc_n = sum(!is.na(ptlc)),
  vt_mean = mean(tidal_volume_set, na.rm = TRUE), vtpbw_mean = mean(tidal_volume_set / pbw, na.rm = TRUE),
  with_compliance_n = sum(!is.na(crs)), with_psv_n = sum(!is.na(psv_vt)), deaths_n = sum(deceased == 1, na.rm = TRUE),
  .groups = "drop") %>% mutate(site = site, .before = 1)
write_out(cohort_tab, "cohort")

# ---- T2/T3 distribution and identifiability (no outcome) -------------------------
if ("distribution" %in% blocks) {
  dv <- vent %>% mutate(
    height_band = cut(height_cm, c(-Inf, 160, 170, 180, Inf), labels = c("<160", "160-169", "170-179", ">=180"), right = FALSE),
    age_band = cut(age, c(-Inf, 40, 60, 70, 80, Inf), labels = c("18-39", "40-59", "60-69", "70-79", "80-89"), right = FALSE),
    sex = ifelse(female == 1, "Female", "Male"))
  groupings <- list(sex_height = c("sex", "height_band"), age = "age_band", race = "race3", all = character())
  dist <- purrr::map_dfr(names(groupings), function(g) purrr::map_dfr(alts, function(a) {
    dv %>% filter(size_ok(dv, a)) %>% mutate(lambda = log(pbw / .data[[a]]), lambda_c = 100 * (lambda - mean(lambda)),
                  pct6 = 100 * 6 * pbw / (1000 * .data[[a]])) %>%
      group_by(across(all_of(groupings[[g]]))) %>%
      summarise(n = n(), lambda_mean = mean(lambda), lambda_sd = sd(lambda),
                lambda_centred_pct = mean(lambda_c), lambda_centred_sd = sd(lambda_c),
                pct_predicted_at_6 = mean(pct6), pct_p10 = quantile(pct6, .1), pct_p90 = quantile(pct6, .9), .groups = "drop") %>%
      mutate(grouping = g, alt = a)
  })) %>% tidyr::unite("subgroup", any_of(c("sex", "height_band", "age_band", "race3")), sep = " ", na.rm = TRUE) %>%
    mutate(subgroup = ifelse(subgroup == "", "all", subgroup), site = site) %>% relocate(site, grouping, subgroup, alt) %>%
    arrange(grouping, subgroup)
  dist <- write_out(dist, "distribution", group_estimates = c("lambda_mean", "lambda_sd", "lambda_centred_pct", "lambda_centred_sd",
                                                              "pct_predicted_at_6", "pct_p10", "pct_p90"))
  write_out(identifiability(vent) %>% mutate(site = site, .before = 1), "identifiability")

  p1 <- dist %>% filter(grouping != "all") %>%
    mutate(alt = factor(size_label(alt), levels = size_label(alts)),
           subgroup = factor(subgroup, levels = c("18-39", "40-59", "60-69", "70-79", "80-89", "White", "Black", "Other",
                                                  paste("Female", c("<160", "160-169", "170-179", ">=180")),
                                                  paste("Male", c("<160", "160-169", "170-179", ">=180"))))) %>%
    ggplot(aes(x = subgroup, y = lambda_centred_pct, ymin = lambda_centred_pct - lambda_centred_sd,
               ymax = lambda_centred_pct + lambda_centred_sd, colour = alt)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange(position = position_dodge(width = 0.6), size = 0.25) +
    facet_grid(. ~ grouping, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "100 x (lambda - cohort mean): % by which PBW over-states lung size\nrelative to the average patient (mean +/- SD)", colour = NULL,
         title = "PBW's error against each predicted lung size, by subgroup",
         subtitle = "lambda = log(PBW / predicted volume), centred on the ventilated cohort. Above 0: PBW (and so a mL/kg PBW dose) is large for this subgroup's lungs") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  save_fig(p1, "fig1_lambda_by_subgroup", 12, 6)
  p2 <- dist %>% filter(grouping %in% c("sex_height", "age", "race")) %>%
    mutate(alt = factor(size_label(alt), levels = size_label(alts)),
           subgroup = factor(subgroup, levels = c("18-39", "40-59", "60-69", "70-79", "80-89", "White", "Black", "Other",
                                                  paste("Female", c("<160", "160-169", "170-179", ">=180")),
                                                  paste("Male", c("<160", "160-169", "170-179", ">=180"))))) %>%
    ggplot(aes(x = subgroup, y = pct_predicted_at_6, ymin = pct_p10, ymax = pct_p90, colour = alt)) +
    geom_pointrange(position = position_dodge(width = 0.6), size = 0.25) +
    facet_grid(. ~ grouping, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "6 mL/kg PBW as % of predicted volume (mean, 10th-90th centile)", colour = NULL,
         title = "The same PBW dose is a different share of predicted lung size in each subgroup") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  save_fig(p2, "fig2_dose_by_subgroup", 12, 6)
}

forest <- function(tab, title, ref_b2 = NA_real_, ref_b1 = 0) {
  tab %>% filter(!is.na(b1)) %>%
    select(model, alt, adjustment, b1, se_b1, b2, se_b2, lambda_resid_sd) %>%
    pivot_longer(c(b1, b2), names_to = "term", values_to = "est") %>%
    mutate(se = ifelse(term == "b1", se_b1, se_b2), term = ifelse(term == "b1", "b1 (log PBW)", "b2 (log alternative)"),
           alt = factor(size_label(alt), levels = size_label(alts)), adjustment = factor(adjustment, levels = rev(adjs)),
           identifiable = lambda_resid_sd >= IDENTIFIABLE_SD) %>%
    ggplot(aes(x = est, y = adjustment, xmin = est - 1.96 * se, xmax = est + 1.96 * se, colour = term, alpha = identifiable)) +
    geom_vline(xintercept = 0, colour = "grey50") +
    { if (!is.na(ref_b2)) geom_vline(xintercept = ref_b2, linetype = 2, colour = "grey50") } +
    geom_pointrange(position = position_dodge(width = 0.5), size = 0.25) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    facet_grid(model ~ alt) + labs(x = "coefficient (95% CI)", y = "adjustment", colour = NULL, title = title) +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
}

# ---- T4 compliance, T6 elastance -----------------------------------------------------
if ("mechanics" %in% blocks) {
  vm <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs))
  base_mech <- "peep_set + zlsf + ns(bmi, 3)"
  comp <- bind_rows(
    grid_fit(vm, "log_crs", paste("log_vt +", base_mech), expect_b2 = 1, label = "primary (given log VT)"),
    grid_fit(vm, "log_crs", base_mech, expect_b2 = 1, label = "naive (coupled)"),
    grid_fit(vm %>% filter(peep_set <= 8, sf_ratio >= quantile(sf_ratio, 2 / 3, na.rm = TRUE)), "log_crs",
             paste("log_vt +", base_mech), expect_b2 = 1, adj_set = c("none", "age"),
             label = "healthier lungs (PEEP<=8, SF top third)")) %>% mutate(site = site, .before = 1)
  write_out(comp, "compliance")
  # Coupling diagnostic: the coefficient on log VT in log Crs (primary model, PFVC, no
  # adjustment). 0 = driving pressure follows VT one-for-one, so Crs = VT/dP carries no
  # VT and Ers x PBW = dP/(VT/PBW) is not coupled to the dosing rule; 1 = driving
  # pressure does not respond to VT, and compliance and normalised elastance are
  # coupled to the site's dosing rule by arithmetic.
  cfit <- stats::lm(stats::as.formula(paste("log_crs ~ log_vt + log(pbw) + log(pfvc) +", base_mech)), data = vm)
  write_out(tibble(site = site, log_vt_coef = stats::coef(cfit)[["log_vt"]], se = sqrt(stats::vcov(cfit)["log_vt", "log_vt"]),
                   n = stats::nobs(cfit)), "coupling")
  save_fig(forest(comp, "Compliance: log Crs = b1 log PBW + b2 log alternative (+ covariates). If the alternative is lung size: b1 = 0, b2 = 1", 1),
           "fig3_compliance", 13, 8)
  el <- elastance_gradients(vm, base = "") %>% mutate(site = site, .before = 1)
  write_out(el, "elastance")
  p6 <- el %>% mutate(size = factor(size_label(size), levels = size_label(c("pbw", alts)))) %>%
    ggplot(aes(x = t, y = size, colour = demographic)) + geom_vline(xintercept = 0, colour = "grey50") +
    geom_vline(xintercept = c(-1.96, 1.96), linetype = 2, colour = "grey70") +
    geom_point(position = position_dodge(width = 0.5)) +
    labs(x = "standardised gradient (t) of log(Ers x size) on each input alone", y = NULL, colour = NULL,
         title = "Normalised elastance: the right size leaves the least demographic gradient") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  save_fig(p6, "fig6_elastance_gradients", 9, 5)
  # binned calibration: log Crs (net of log VT and covariates) against each log size
  res <- stats::resid(stats::lm(stats::as.formula(paste("log_crs ~ log_vt +", base_mech)), data = vm, na.action = na.exclude))
  cal <- purrr::map_dfr(c("pbw", alts), function(s) {
    # each size on the patients for whom it is defined (TLC and FRC stop at 80): a missing
    # size must not reach mean(), which would empty the whole panel
    tibble(size = s, x = log(vm[[s]]), y = res) %>% filter(is.finite(x), is.finite(y)) %>% mutate(x = x - mean(x)) %>%
      mutate(bin = dplyr::ntile(x, 10)) %>% group_by(size, bin) %>% summarise(x = mean(x), y = mean(y), n = n(), .groups = "drop")
  })
  # the fitted exponent per size (slope of log Crs on log size, on the bins), printed in each panel
  slopes <- cal %>% group_by(size) %>% summarise(slope = if (n() >= 3) stats::coef(stats::lm(y ~ x))[[2]] else NA_real_, .groups = "drop") %>%
    mutate(size = factor(size_label(size), levels = size_label(c("pbw", alts))), lab = sprintf("fitted exponent %.2f", slope))
  p4 <- cal %>% mutate(size = factor(size_label(size), levels = size_label(c("pbw", alts)))) %>%
    ggplot(aes(x, y)) + geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "steelblue", linewidth = 0.5) + geom_point() + geom_line() +
    geom_text(data = slopes, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.5, size = 3, inherit.aes = FALSE) +
    facet_wrap(~size, ncol = 3) +
    labs(x = "log size (centred), decile means", y = "log Crs net of log VT, PEEP, severity, BMI",
         title = "Compliance against each size",
         subtitle = "Blue: fitted line. Dashed: proportionality (exponent 1), shown where it falls inside the y range") +
    theme_bw(base_size = 10)
  save_fig(p4, "fig4_compliance_calibration", 10, 6.5)
}

# ---- T5 pressure support ----------------------------------------------------------
if ("psv" %in% blocks) {
  vp <- vent %>% filter(!is.na(psv_vt), psv_vt > 0) %>% mutate(log_psv = log(psv_vt))
  psv <- bind_rows(
    grid_fit(vp, "log_psv", "psv_ps + psv_peep", expect_b2 = 1, label = "all minimal support"),
    grid_fit(vp %>% filter(psv_ps <= 5), "log_psv", "psv_peep", expect_b2 = 1, adj_set = c("none", "age"), label = "PS <= 5"),
    grid_fit(vp %>% filter(psv_ps > 5), "log_psv", "psv_peep", expect_b2 = 1, adj_set = c("none", "age"), label = "PS 6-8")) %>%
    mutate(site = site, .before = 1)
  write_out(psv, "psv")
  save_fig(forest(psv, "Pressure-support tidal volume: if the alternative is lung size, b1 = 0, b2 = 1", 1), "fig5_psv", 13, 7)
}

# ---- T7 mortality ------------------------------------------------------------------
if ("mortality" %in% blocks) {
  base_mort <- "log_vt + zlsf"
  mv <- grid_fit(vent, "deceased", base_mort, family = "binomial", label = "ventilated only")
  # ventilated against the no-support control: the ventilation-specific size terms
  dd <- bind_rows(vent, ctrl) %>% mutate(v = as.integer(cohort == "vent"),
                                          vt_c = ifelse(v == 1, log(tidal_volume_set) - mean(log(tidal_volume_set[v == 1]), na.rm = TRUE), 0))
  fit_did <- function(a, adj) {
    adj_t <- c(none = "", age = " + v * ns(age, 4)")[[adj]]
    x <- dd %>% mutate(log_alt = log(.data[[a]]), lambda = log_pbw - log_alt)
    f <- stats::as.formula(paste0("deceased ~ v * (log_pbw + log_alt + zlsf) + vt_c", adj_t))
    fit <- suppressWarnings(stats::glm(f, data = x, family = stats::binomial()))
    cf <- stats::coef(fit); V <- stats::vcov(fit); k <- c("v:log_pbw", "v:log_alt")
    se <- sqrt(diag(V[k, k])); g <- -cf[[k[2]]]
    lam_sd <- stats::sd(stats::resid(stats::lm(stats::as.formula(paste0("lambda ~ log_pbw", if (adj == "age") " + ns(age, 4)" else "")), data = x[x$v == 1, ])))
    r01 <- approx_rr(g, se[[2]], 0.1, "binomial"); rsd <- approx_rr(g, se[[2]], lam_sd, "binomial")
    e01 <- evalue_with_ci(r01[["rr"]], r01[["lo"]], r01[["hi"]]); esd <- evalue_with_ci(rsd[["rr"]], rsd[["lo"]], rsd[["hi"]])
    tibble(model = "ventilated vs control", outcome = "deceased", alt = a, adjustment = adj, n = stats::nobs(fit),
           b1 = cf[[k[1]]], se_b1 = se[[1]], b2 = cf[[k[2]]], se_b2 = se[[2]], cov_b1b2 = V[k[1], k[2]],
           p_b1_zero = 2 * stats::pnorm(-abs(cf[[k[1]]] / se[[1]])), p_b2_zero = 2 * stats::pnorm(-abs(cf[[k[2]]] / se[[2]])),
           sum_b = sum(cf[k]), gamma = g, se_gamma = se[[2]], lambda_resid_sd = lam_sd, n_events = sum(x$deceased == 1),
           rr_01 = r01[["rr"]], e_01 = e01$e_est, e_01_ci = e01$e_ci, rr_sd = rsd[["rr"]], e_sd = esd$e_est, e_sd_ci = esd$e_ci)
  }
  md <- purrr::map_dfr(alts, function(a) purrr::map_dfr(c("none", "age"), function(j) fit_did(a, j)))
  mort <- bind_rows(mv, md) %>% mutate(site = site, .before = 1)
  write_out(mort, "mortality")
  bench <- bind_rows(demographic_benchmark(vent, "deceased", base_mort, "binomial") %>% mutate(model = "ventilated only"),
                     demographic_benchmark(vm_or_vent <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs)),
                                           "log_crs", "log_vt + peep_set + zlsf", "gaussian") %>% mutate(model = "compliance")) %>%
    mutate(site = site, .before = 1)
  write_out(bench, "benchmark")
  p5 <- mort %>% filter(!is.na(gamma)) %>%
    mutate(alt = factor(size_label(alt), levels = size_label(alts)), adjustment = factor(adjustment, levels = rev(adjs)),
           or01 = exp(0.1 * gamma), lo = exp(0.1 * (gamma - 1.96 * se_gamma)), hi = exp(0.1 * (gamma + 1.96 * se_gamma)),
           lab = sprintf("E=%.2f (CI %.2f)", e_01, e_01_ci), identifiable = lambda_resid_sd >= IDENTIFIABLE_SD) %>%
    ggplot(aes(x = or01, y = adjustment, xmin = lo, xmax = hi, alpha = identifiable)) +
    geom_vline(xintercept = 1, colour = "grey50") + geom_pointrange(size = 0.25) +
    geom_text(aes(label = lab), vjust = -0.8, size = 2.3) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    facet_grid(model ~ alt) + scale_x_log10() +
    labs(x = "odds ratio of death per 0.1 log units of lambda at a fixed PBW (95% CI); E-value for RR ~ sqrt(OR)", y = "adjustment",
         title = "Mortality: does PBW's error against each size predict death?") + theme_bw(base_size = 9)
  save_fig(p5, "fig7_mortality", 14, 7)
}

# ---- T7c head-to-head between the alternatives (amendment 1) ------------------------
if ("headtohead" %in% blocks) {
  vm2 <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs))
  vp2 <- vent %>% filter(!is.na(psv_vt), psv_vt > 0) %>% mutate(log_psv = log(psv_vt))
  specs <- list(
    list(model = "compliance (given log VT)", d = vm2, y = "log_crs", base = "log_vt + peep_set + zlsf + ns(bmi, 3)", fam = "gaussian"),
    list(model = "pressure-support VT", d = vp2, y = "log_psv", base = "psv_ps + psv_peep", fam = "gaussian"),
    list(model = "mortality, ventilated", d = vent, y = "deceased", base = "log_vt + zlsf", fam = "binomial"))
  h2h <- purrr::map_dfr(specs, function(sp) purrr::map_dfr(alt_pairs(), function(pr) purrr::map_dfr(c("none", "age"), function(j)
    fit_head_to_head(sp$d, sp$y, pr[1], pr[2], j, sp$base, sp$fam) %>% mutate(model = sp$model, .before = 1)))) %>%
    mutate(site = site, .before = 1)
  write_out(h2h, "headtohead")
}

# ---- T8-T10 other triangulation ---------------------------------------------------
if ("other" %in% blocks) {
  nc <- bind_rows(
    grid_fit(vent %>% filter(creatinine > 0) %>% mutate(y = log(creatinine)), "y", "zlsf", adj_set = c("none", "age"), label = "log creatinine (index)"),
    grid_fit(vent %>% filter(platelet_count > 0) %>% mutate(y = log(platelet_count)), "y", "zlsf", adj_set = c("none", "age"), label = "log platelets (index)")) %>%
    mutate(site = site, .before = 1)
  write_out(nc, "negative_control")
  dosing <- purrr::map_dfr(c("pbw", alts), function(s) {
    fit <- stats::lm(stats::as.formula(paste0("log_vt ~ log(", s, ")")), data = vent)
    tibble(site = site, size = s, slope = stats::coef(fit)[[2]], se = sqrt(stats::vcov(fit)[2, 2]), r2 = summary(fit)$r.squared,
           sd_vt_ml = sd(vent$tidal_volume_set), sd_vtpbw = sd(vent$tidal_volume_set / vent$pbw), n = stats::nobs(fit))
  })
  write_out(dosing, "dosing")
  co2 <- grid_fit(vent %>% filter(!is.na(minute_vent), !is.na(paco2)) %>% mutate(y = log(minute_vent * paco2)), "y", "zlsf",
                  adj_set = c("none", "age"), label = "log(VE x PaCO2), exploratory") %>% mutate(site = site, .before = 1)
  write_out(co2, "co2")
}
message("surrogate_analysis [", site, "]: done -> ", out_dir)
