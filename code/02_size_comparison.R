# =============================================================================
# 02 Size comparison: how far is PBW from predicted FVC, and for whom?
# =============================================================================
# Reads analysis_surrogate.parquet (01_build_cohorts.R). No outcome is used here.
#
# Outputs (final/surrogate/, masked):
#   surrogate_cohort_<site>.csv             T1 the cohorts
#   surrogate_distribution_<site>.csv       T2 lambda = log(PBW/PFVC) and % of predicted volume at 6 mL/kg PBW, by subgroup
#   surrogate_identifiability_<site>.csv    T3 what is left of lambda after each adjustment
#   surrogate_fig1_*, surrogate_fig2_*      the two figures
#   surrogate_dosing_<site>.csv             T9 the site's tidal-volume dosing rule (supplement: PBWPFVC_SUPPLEMENT=1)
#   surrogate_ratio_dist_{hist,moments,fits}_<site>.csv   PBW:PFVC (kg/L) by sex, race, age and height
#                                           band, aggregate only (pooled Figure 2; lib/distribution_figure.R)
# =============================================================================

SCRIPT <- "02_size_comparison"
source(file.path("code", "lib", "surrogate_setup.R"))

# ---- T1 cohort -------------------------------------------------------------------
cohort_tab <- d_all %>% group_by(cohort) %>% summarise(
  n = n(), age_mean = mean(age), female_n = sum(female == 1), black_n = sum(race3 == "Black"), other_race_n = sum(race3 == "Other"),
  height_mean = mean(height_cm), pbw_mean = mean(pbw), pfvc_mean = mean(pfvc), pfvc_age25_mean = mean(pfvc_age25),
  pva_mean = mean(pva, na.rm = TRUE), ptlc_mean = mean(ptlc, na.rm = TRUE),
  age_over_80_n = sum(age > 80), with_tlc_n = sum(!is.na(ptlc)),
  vt_mean = mean(tidal_volume_set, na.rm = TRUE), vtpbw_mean = mean(tidal_volume_set / pbw, na.rm = TRUE),
  with_compliance_n = sum(!is.na(crs)), with_psv_n = sum(!is.na(psv_vt)), deaths_n = sum(deceased == 1, na.rm = TRUE),
  .groups = "drop") %>% mutate(site = site, .before = 1)
write_out(cohort_tab, "cohort")

# ---- Figure 2 tables: PBW:PFVC (kg of PBW per litre of predicted FVC), ventilated cohort --
source(file.path("code", "lib", "distribution_figure.R"))
ratio_tabs <- distribution_tables(vent$pbw / vent$pfvc, if_else(vent$female == 1, "Female", "Male"), vent$race3,
                                  vent$age, vent$height_cm, bin_edges = seq(8, 40, by = 0.25), site = site)
write_out(ratio_tabs$hist, "ratio_dist_hist")
write_out(ratio_tabs$moments, "ratio_dist_moments", group_estimates = dist_group_estimates)
write_out(ratio_tabs$fits, "ratio_dist_fits", group_estimates = dist_group_estimates)

# ---- T2/T3 distribution and identifiability (no outcome) -------------------------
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

# ---- T9 dosing rule (supplement) ----------------------------------------------------
if (identical(Sys.getenv("PBWPFVC_SUPPLEMENT"), "1")) {
  dosing <- purrr::map_dfr(c("pbw", alts), function(s) {
    fit <- stats::lm(stats::as.formula(paste0("log_vt ~ log(", s, ")")), data = vent)
    tibble(site = site, size = s, slope = stats::coef(fit)[[2]], se = sqrt(stats::vcov(fit)[2, 2]), r2 = summary(fit)$r.squared,
           sd_vt_ml = sd(vent$tidal_volume_set), sd_vtpbw = sd(vent$tidal_volume_set / vent$pbw), n = stats::nobs(fit))
  })
  write_out(dosing, "dosing")
}
message(SCRIPT, " [", site, "]: done -> ", out_dir)
