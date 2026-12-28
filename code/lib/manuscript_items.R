# =============================================================================
# The pooled manuscript set: one numbered name, title and legend per item
# =============================================================================
# Every figure and table the pooling writes for the paper is named here, once, so the
# scripts that draw them, the step that formats the tables (pooling/manuscript_set.R)
# and the index (All sites/INDEX.md) agree. To renumber or reorder, change `id` and
# `file` here and rerun the pooling; nothing else names these files.
#
# Layout of <root>/All sites/:
#   the numbered items (Figure_1_*.pdf, Table_1_*.csv, ...) and INDEX.md, at the top;
#   estimates/   the machine-readable pooled estimates the items are drawn from
#                (one CSV per pooled family, every site's estimate beside the pool);
#   surrogate/   the surrogate pooling and its review report (surrogate_pool.R,
#                surrogate_report.R).
#
# Usage: source(file.path("code", "lib", "manuscript_items.R"))
#        ms_path(out_dir, "Figure 1")          # <out_dir>/Figure_1_....pdf
#        estimates_dir(out_dir, "biotrauma")   # <out_dir>/estimates/biotrauma (created)
# =============================================================================

ESTIMATES_FOLDER <- "estimates"

MANUSCRIPT_ITEMS <- tibble::tribble(
  ~id, ~section, ~file, ~made_by, ~title, ~legend,

  # ---- main --------------------------------------------------------------
  "Table 1", "Main", "Table_1_cohort.csv", "pooling/manuscript_set.R (from each site's cross_sectional/table1_)",
  "Characteristics of the ventilated cohort, by site and pooled",
  paste("Patients ventilated with VT in the 6-8 mL/kg PBW band at each site (the gated cohort of script 03).",
        "Continuous variables: median [IQR] at each site; the pooled column gives the range of the site medians, since",
        "individual values do not leave the sites. Categorical variables: n (%); pooled counts are summed over sites.",
        "Counts from 1 to 9 read \"<10\"; a pooled count that includes a masked cell is a lower bound (marked \u2265).",
        "PBW, predicted body weight (Devine); PFVC, predicted FVC (GLI-2012, race-specific); VFDs, ventilator-free days."),

  "Figure 1", "Main", "Figure_1_strain_at_6_mL_per_kg_PBW.pdf", "pooling/pooled_displays.R",
  "The strain 6 mL/kg PBW delivers, by age, sex, race and height",
  paste("VT/PFVC (% of predicted FVC) delivered by 6 mL/kg PBW, computed from the formulas alone (no patient data):",
        "Devine PBW and race-specific GLI-2012 FVC, ages 40-90 years (colour), heights 150-200 cm, by sex (columns) and",
        "race (rows). Dashed line: 11% of predicted FVC, about the 75th percentile of VT/PFVC in the ARMA low tidal",
        "volume arm."),

  "Table 2", "Main", "Table_2_PBW_error_by_subgroup.csv", "pooling/manuscript_set.R (from each site's surrogate/surrogate_distribution_)",
  "PBW's error relative to predicted FVC, by subgroup",
  paste("lambda = log(PBW/PFVC). PBW's error: lambda relative to the cohort average, in percent (positive = PBW",
        "larger than the lung it stands for, so more strain per mL/kg). 6 mL/kg PBW as % of predicted FVC: the strain",
        "the same PBW-scaled dose delivers. Pooled by the simple average of the site means, with the range of the site",
        "means; n summed over sites (\u2265 where a site's count is masked). Ventilated cohort."),

  "Figure 2", "Main", "Figure_2_PBW_to_PFVC_by_sex_race_age_height.pdf", "pooling/pooled_displays.R (lib/distribution_figure.R)",
  "PBW per litre of predicted FVC, by sex, race, age and height",
  paste("PBW:PFVC (kg of predicted body weight per litre of predicted FVC) in the ventilated cohort, pooled across",
        "sites. Top: the distribution by sex and by race (violins), with the median and IQR (cross); above each",
        "group, its mean difference from the reference group (male; White) in kg/L, with a two-sided p-value.",
        "Bottom: the median (points) and IQR (band) in each age band and 5-cm height band, plotted at the band's mean",
        "age or height, with the R\u00b2 and p-value of a pooled least-squares fit, quadratic in age and linear in",
        "height. Medians and IQRs are read off the summed site histograms (0.25 kg/L bins; a bin of 1 to 9 patients",
        "at a site counts as 0); means, differences and fits are exact from the sites' moments. A larger PBW:PFVC",
        "means more tidal volume per litre of predicted lung at the same mL/kg PBW."),

  "Table 3", "Main", "Table_3_VT_PFVC_and_VT_PBW_outcomes.csv", "pooling/manuscript_set.R (from each site's cross_sectional/regression_results_long_)",
  "VT/PFVC and VT/PBW with in-hospital mortality and 28-day ventilator-free days",
  paste("Each site's models from script 03, one exposure at a time and both together. Mortality: odds ratio per",
        "1 percentage point of VT/PFVC or per 1 mL/kg of VT/PBW; ventilator-free days: Fine-Gray",
        "subdistribution hazard ratio of liberation by day 28, death as the competing event (above 1 = sooner off the",
        "ventilator).",
        "Adjusted: the site's full covariate set; SOFA + S/F only: severity alone. Pooled:",
        "random effects (REML, Hartung-Knapp) from three datasets up; with two, their average (the Pooling column",
        "says which). Ratios are pooled on the log scale; with I2 (I-squared), the 95% prediction interval and the",
        "common-effect sensitivity. 95% CIs."),

  "Table 4", "Main", "Table_4_PBW_error_outcomes_and_mechanics.csv", "pooling/manuscript_set.R (from surrogate/all/surrogate_pooled_all.csv)",
  "PBW's error and mortality, respiratory system compliance and spontaneous tidal volume",
  paste("Each outcome regressed on log PBW and log PFVC together; gamma = -b2 is the association of PBW's error,",
        "lambda = log(PBW/PFVC), with the outcome at a fixed PBW. Shown per 0.1 log units of lambda (about 10% more",
        "PBW per unit of predicted lung): mortality as an odds ratio; compliance (given log VT) and tidal volume on",
        "minimal pressure support as % change. If PBW sized the lung correctly, gamma would be 0 for every outcome.",
        "Unadjusted and adjusted for one of age, sex, height or race at a time. Pooled:",
        "random effects (REML, Hartung-Knapp) from three datasets up; with two, their average;",
        "k, number of datasets."),

  "Figure 3", "Main", "Figure_3_PBW_error_outcomes_and_mechanics.pdf", "pooling/manuscript_set.R (from each site's surrogate/ tables and surrogate_pooled_all.csv)",
  "PBW's error and mortality and mechanics, by site and pooled",
  paste("The unadjusted rows of Table 4 by site: association of PBW's error (per 0.1 log units of",
        "lambda = log(PBW/PFVC), at a fixed PBW) with in-hospital mortality (odds ratio), respiratory system compliance",
        "given log VT (% change) and tidal volume on minimal pressure support (% change). Points: site estimates;",
        "diamond: pooled estimate (as Table 4); 95% CIs; dashed line: no association."),

  "Figure 4", "Main", "Figure_4_day_by_day_around_intubation.pdf", "pooling/pooled_injury.R",
  "Lead injury result: the lung-size gap around intubation, and against HFNC or NIV without intubation",
  paste("Script 09. Page 1: how much further apart patients with smaller and larger predicted lungs are on each day than",
        "in the last 24 h before intubation (day -1, zero), within patient, per 10% smaller predicted lung, toward",
        "injury, in percent; severity only. Strain predicts a flat line before intubation and a rise after it. Every",
        "ventilated patient with a measurement before and after intubation is read (one of each is enough).",
        "Page 2, the lead estimate: the mean gap over days 0 to 6 after intubation, minus the same gap after starting",
        "high-flow oxygen or non-invasive ventilation in hypoxemic patients who were never intubated. Circles: each",
        "group, pooled; coloured points: the difference in each dataset; diamond: the pooled difference. An illness",
        "that worsens faster in patients with small lungs would open a gap in both groups; strain from a set tidal",
        "volume only in the ventilated. This assumes that, without the ventilator, the gap would have widened equally",
        "in both groups. Both adjusted for S/F. Pooled: random effects (REML, Hartung-Knapp) from three datasets up;",
        "with two, their average; 95% CIs."),

  "Table 5", "Main", "Table_5_intubation_against_comparison_event.csv", "pooling/manuscript_set.R (from estimates/injury/pooled_prepost_comparison.csv)",
  "Lead injury result: the lung-size gap after intubation minus the gap after HFNC or NIV without intubation",
  paste("The estimates of Figure 4, page 2, per 10% smaller predicted lung, x100 (about a % difference), toward injury,",
        "averaged over days 0 to 6 against the last 24 h before the event: after intubation, after HFNC or NIV in",
        "never-intubated hypoxemic patients, and the difference (the lead estimate), which is also given for each",
        "dataset. The lead test is PBW/PFVC at a fixed PBW, S/F only, for the two primary markers, platelets and",
        "creatinine; their p values share one 5% error rate by Holm's correction. Every other row is secondary and",
        "its p value is not corrected. The 95% CIs are not corrected for multiple markers. Adjusted for S/F, then for one of age, sex or race (and height for PFVC alone). The",
        "smallest true difference it would find with 80% power is beside it (at an uncorrected 5%; at Holm's first step,",
        "2.5%, it is at least 10% larger): an interval that includes 0 does not rule out anything smaller. Not estimable: the model did not converge at any dataset. Pooled as Figure 4. Patients summed over datasets. Day by day: Table S9."),

  "Figure 5", "Main", "Figure_5_injury_biomarkers_joint_model.pdf", "pooling/pooled_biotrauma.R",
  "Injury biomarkers by predicted lung size, joint models, by site and pooled",
  paste("The course on the ventilator, second to Figure 4. Joint models of each injury marker (platelets, creatinine with dialysis as a competing cause, vasopressor",
        "dose and OSI) with death and extubation, fitted at each site over the first 7 days of ventilation; full",
        "ventilated cohort. The marker difference averaged over days 1 to 7 (x100, about a % difference), toward",
        "injury; one column per adjustment. Every fit holds VT/PBW at the same value.",
        "Two exposures, one page each: page 1, lambda = log(PBW/PFVC) at a fixed PBW (log PBW in the model), per 0.1",
        "log units more lambda (a 10% smaller predicted lung at the same PBW); page 2, log PFVC alone at the same",
        "VT/PBW (no PBW term, so PBW moves with PFVC), per 0.1 log units lower PFVC (a 10% smaller predicted lung).",
        "Severity only: non-respiratory SOFA less the marker's own component (coagulation for platelets, renal for",
        "creatinine, cardiovascular for vasopressor dose) and day-0 S/F (not for OSI, which is built from S/F), as in",
        "the mortality model; then that model with one of age (spline), sex or race at a time, and, for PFVC alone,",
        "height (spline), which tests that model's assumption that height has no effect of its own (height is left out",
        "of the PBW/PFVC model, whose log PBW is height and sex).",
        "Points: sites; diamond: pooled estimate (random effects from three datasets up; with two, their average); 95% CIs. A fit whose lung-size terms did not",
        "converge (R-hat > 1.1) is rerun with chains four times longer; one that still fails, and sites that returned",
        "no mean difference, are left out and named. The",
        "any-vasopressor sensitivity analysis and the difference on each day are in Table S4.",
        "The estimate is the change in the difference since day 0 (the first 24 h after intubation): day 0 is modelled as",
        "the trajectory's first point, with its own difference by lung size, so a gap already present at intubation is not",
        "counted as injury; a patient with no day-0 value leaves that fit."),

  "Table 6", "Main", "Table_6_injury_biomarkers_joint_model.csv", "pooling/manuscript_set.R (from estimates/biotrauma/pooled_biotrauma_mean_gap.csv)",
  "Injury biomarkers by predicted lung size: joint-model gap, pooled",
  paste("The difference in each marker per 10% smaller predicted lung at the same VT/PBW, from the joint models",
        "(death and extubation modelled), for two exposures (the Exposure column): PBW/PFVC at a fixed PBW, per 0.1",
        "log units more lambda = log(PBW/PFVC) with log PBW in the model; and PFVC alone, per 0.1 log units lower",
        "PFVC with no PBW term. Averaged over days 1 to 7 (the injury summary; the difference on each day is in Table S4);",
        "full ventilated cohort, main model, x100 (for a log marker, about a % difference; any vasopressor: log-odds). Lower platelets and",
        "higher creatinine, vasopressor dose and OSI mean more injury. Pooled: random effects from three datasets up; with",
        "two, their average (converged fits only); k, datasets pooled. Any vasopressor is in Table S4. One row per exposure, marker and adjustment.",
        "Severity only: non-respiratory SOFA less the marker's own component (coagulation for platelets, renal for",
        "creatinine, cardiovascular for vasopressor dose) and day-0 S/F (not for OSI, which is built from S/F), as in",
        "the mortality model; then that model with one of age (spline), sex or race at a time, and, for PFVC alone,",
        "height (spline).",
        "The estimate is the change in the difference since day 0 (the first 24 h after intubation): day 0 is modelled as",
        "the trajectory's first point, with its own difference by lung size, so a gap already present at intubation is not",
        "counted as injury; a patient with no day-0 value leaves that fit."),

  # ---- supplement --------------------------------------------------------
  "Table S1", "Supplement", "Table_S1_cohort_ungated.csv", "pooling/manuscript_set.R (from each site's ungated/cross_sectional/table1_)",
  "Characteristics of the ungated ventilated cohort, by site and pooled",
  "As Table 1, for every ventilated patient whatever the delivered VT/PBW (the cohort before the 6-8 mL/kg band).",

  "Table S2", "Supplement", "Table_S2_lambda_left_after_adjustment.csv", "pooling/manuscript_set.R (from each site's surrogate/surrogate_identifiability_)",
  "How much of PBW's error is left after each adjustment",
  paste("SD of lambda = log(PBW/PFVC) left after log PBW and the named adjustment (log units), with its share of",
        "the unadjusted SD, at each site. lambda is an exact function of age, sex, height and race, so adjusting for",
        "one of them removes the part of PBW's error it carries; Table 4's adjusted rows rest on what is left."),

  "Table S3", "Supplement", "Table_S3_E_values.csv", "pooling/manuscript_set.R (from each site's cross_sectional/evalues_)",
  "E-values for the VT/PFVC and VT/PBW mortality associations, by site",
  paste("Odds ratios per exposure SD with age entered linearly and as a spline, and the E-values for the point",
        "estimate and the CI limit nearer the null, from script 03. Site estimates; not pooled."),

  "Figure S1", "Supplement", "Figure_S1_delivered_strain_by_sex_race_age_height.pdf", "pooling/pooled_displays.R (lib/distribution_figure.R)",
  "Delivered strain inside the 6-8 mL/kg PBW band, by sex, race, age and height",
  paste("As Figure 2, for the delivered VT/PFVC (tidal volume as % of predicted FVC) of patients ventilated at",
        "6-8 mL/kg PBW (the gated cohort of script 03); 0.5-point bins. Page 2: the variance of log VT/PFVC split",
        "into the clinician's dose (log VT/PBW), the label's mis-sizing (log PBW/PFVC) and twice their covariance,",
        "at each site and pooled exactly from the sites' moments."),

  "Figure S2", "Supplement", "Figure_S2_divergence_check_longitudinal_only.pdf", "pooling/pooled_biotrauma.R",
  "Check: divergence by predicted lung size from the longitudinal submodel alone",
  paste("PBW/PFVC at a fixed PBW first, then PFVC alone, as in Figure 5; within each, one page per adjustment:",
        "severity only, then + age, + sex, + race (and + height for PFVC alone).",
        "Each site's marker model fitted without the death and extubation parts",
        "of its joint model (no death correction): the marker difference averaged over days 1 to 7, in percent, per",
        "10% smaller predicted lung, toward injury; diamond: pooled estimate (as Figure 5). A check on Figure 5, not",
        "a primary result."),

  "Table S4", "Supplement", "Table_S4_joint_model_estimates.csv", "pooling/manuscript_set.R (from estimates/biotrauma/)",
  "Joint-model estimates, pooled: every marker, horizon and term",
  paste("All pooled joint-model rows for the main model, both exposures (as Table 6), daily grid: the mean gap over days 1 to 7 and the level contrast by day (as Table 6,",
        "including any vasopressor, a sensitivity analysis behind vasopressor dose, and creatinine without and with",
        "dialysis as a competing cause) and the longitudinal lung-size terms. Per 10% smaller predicted lung, x100:",
        "per 0.1 log units more PBW/PFVC at a fixed PBW, or per 0.1 log units lower PFVC alone at the same VT/PBW,",
        "for each adjustment of Figure 5 (severity only; + age, + sex, + race, or + height for PFVC alone).",
        "Pooled: random effects from three datasets up, with the common effect beside it; with two, their average;",
        "95% CI, k, I2 (I-squared). Mean gaps and level contrasts are changes since day 0, as in Figure 5."),

  "Figure S3", "Supplement", "Figure_S3_injury_slopes.pdf", "pooling/pooled_injury.R",
  "Injury slopes by PBW's error, with the no-support control as a negative control",
  paste("Change in each marker's daily slope per 0.1 log units of lambda = log(PBW/PFVC) at a fixed PBW, toward",
        "injury (script 06, unadjusted): the ventilated cohort, and the ventilated minus hypoxemic never-intubated",
        "patients on the same ICU-admission clock (control index within the stated window). Points: sites; diamond:",
        "pooled estimate (random effects from three datasets up; with two, their average). Log markers and vasopressor dose: log units per day; any vasopressor",
        "(sensitivity): probability per day."),

  "Table S5", "Supplement", "Table_S5_injury_slopes.csv", "pooling/manuscript_set.R (from estimates/injury/)",
  "Injury slopes by PBW's error, pooled, with the negative control",
  paste("Figure S3's estimates for every adjustment (none, or one of age, sex, height, race), per 0.1 log units of",
        "lambda at a fixed PBW, toward injury: the ventilated cohort, each ICU-clock arm, and the ventilated minus",
        "control contrast. Any vasopressor is a sensitivity analysis behind vasopressor dose. Pooled",
        "estimate (random effects from three datasets up; with two, their average; 95% CI), k, I2 (I-squared); n summed over sites."),

  "Table S6", "Supplement", "Table_S6_day_by_day_changes.csv", "pooling/manuscript_set.R (from estimates/injury/pooled_injury_lag.csv)",
  "Day-by-day change in each marker by PBW's error, pooled",
  paste("Script 07: each marker's change from one day to the next (lag 1-3 days) regressed on the starting VT",
        "(s), lambda and their product, main model and without VT/PBW. Pooled estimate (as Table S5; 95% CI), k, I2 (I-squared)."),

  "Table S7", "Supplement", "Table_S7_PBW_error_sensitivity_models.csv", "pooling/manuscript_set.R (from surrogate/all/surrogate_pooled_all.csv)",
  "PBW's error and the mechanics outcomes: sensitivity models",
  paste("As Table 4, for the other models each site fits: compliance without conditioning on log VT (coupled),",
        "and tidal volume restricted to pressure support of 5 cm H2O or less, and any other model returned."),

  "Figure S4", "Supplement", "Figure_S4_slopes_before_and_after_intubation.pdf", "pooling/pooled_injury.R",
  "Negative control: marker slopes before intubation and on the ventilator, by predicted lung size",
  paste("Script 09. Strain can act only once the ventilator is on, so lung size should not predict how a marker",
        "moves before intubation. In each ventilated patient with measurements in both periods (two at least 6 h",
        "apart in each), the slope of the log marker (vasopressor dose: of its log mean, zeros kept) is read in the",
        "72 h before the first invasive-ventilation record and in the 72 h after it (black; primary: windows of the",
        "same length), or, as a sensitivity analysis, from it to day 7 (grey), each ending at extubation if earlier.",
        "A 7-day slope averages the steep first days with a later plateau or recovery. Points: the",
        "lung-size gradient before intubation and on the ventilator; diamond: its change at intubation; each per",
        "10% smaller predicted lung (0.1 log units), toward injury, in percent per day, pooled",
        "estimate (as Table S5), 95% CI. Page 1: PBW/PFVC at a fixed PBW (log PBW in the model); page 2: PFVC alone (no PBW term).",
        "Columns: severity only (index SOFA and S/F), then that with one of age, sex or race, and height for PFVC",
        "alone, each allowed its own slope in each period. A flat gradient before intubation with a change at",
        "intubation argues against confounding by age or frailty; a gradient before intubation as large as the one",
        "after argues for it. Patients intubated soon after arrival (emergency department, operating room) have no",
        "period before and are not in this analysis; Table S8 gives the numbers."),

  "Table S8", "Supplement", "Table_S8_slopes_before_and_after_intubation.csv", "pooling/manuscript_set.R (from estimates/injury/pooled_prepost.csv)",
  "Negative control: marker slopes before intubation and on the ventilator, pooled, with coverage",
  paste("Figure S4's estimates for each window after intubation (72 h, primary; to day 7, sensitivity), marker,",
        "exposure, adjustment and period, per 10% smaller predicted lung",
        "(0.1 log units) x100, toward injury: pooled estimate (as Table S5; 95% CI), the smallest true effect the",
        "estimate would find with 80% power (a flat gradient before intubation rules out only larger ones), k, I2, patients",
        "summed over sites. Coverage: ventilated patients, those with measurements before intubation, and those with",
        "both periods (vasopressor dose: and any dose before intubation, the only patients its conditional model",
        "reads), summed over the sites that released them, for each window."),

  "Table S9", "Supplement", "Table_S9_day_by_day_around_intubation.csv", "pooling/manuscript_set.R (from estimates/injury/pooled_prepost_profile.csv and _comparison.csv)",
  "The lung-size gap day by day around intubation, and the comparison event, pooled",
  paste("Figure 4's estimates for every marker, exposure and adjustment, day by day, with the slope version of the comparison (to day 7), the",
        "smallest true effect each would find with 80% power, patients summed over sites, and each site's test that",
        "the days before intubation are flat."),

  "Table S10", "Supplement", "Table_S10_before_after_by_site.csv", "pooling/manuscript_set.R (from each site's surrogate/prepost_comparison_ and estimates/injury/pooled_prepost_comparison.csv)",
  "The gap after intubation and after HFNC or NIV, at each site and pooled",
  paste("Table 5's three estimates (the gap after intubation, the gap after HFNC or NIV in the never intubated, and their",
        "difference; mean over days 0 to 6 against the last 24 h before the event) for each dataset and pooled, every marker,",
        "exposure and adjustment, per 10% smaller predicted lung x100, toward injury, 95% CI. Patients as each dataset released them."),

  "Figure S5", "Supplement", "Figure_S5_before_after_by_site.pdf", "pooling/manuscript_set.R",
  "The before/after comparison at each site",
  paste("One page per marker and exposure: Table S10's three estimates for each dataset (colour) and pooled (black diamond), one panel per",
        "adjustment. Then the gap on each day around the event at each dataset, S/F only and + age, with one y scale per",
        "marker on the two pages of each group and the patients with a value that day under the points: the ventilated (adjusted for SOFA and",
        "S/F at intubation, as 09's profile) and, from sites run since December 28, 2026, the never intubated (S/F only as severity).")
)

# The numbered item's path in the pooled folder; ext overrides the registered one.
ms_path <- function(out_dir, id, ext = NULL) {
  f <- MANUSCRIPT_ITEMS$file[MANUSCRIPT_ITEMS$id == id]
  if (length(f) != 1) stop("no manuscript item ", id)
  if (!is.null(ext)) f <- sub("\\.[a-z]+$", paste0(".", ext), f)
  file.path(out_dir, f)
}

# The folder for one step's machine-readable pooled estimates (created).
estimates_dir <- function(out_dir, step) {
  d <- file.path(out_dir, ESTIMATES_FOLDER, step)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# Write several ggplots to one PDF, one per page (adjusted, then unadjusted, ...).
save_pages <- function(path, plots, width, height) {
  plots <- Filter(Negate(is.null), plots)
  if (!length(plots)) return(invisible(NULL))
  grDevices::pdf(path, width = width, height = height, onefile = TRUE)
  on.exit(grDevices::dev.off())
  for (p in plots) print(p)
  invisible(path)
}

# Files earlier pooling runs wrote at the top of All sites/, which no step writes now.
# The manuscript step lists any it finds, for the coordinator to delete by hand.
RETIRED_POOLED_FILES <- c(
  "figure1c_dosing_grid.csv", "figure1c_dosing_grid.pdf", "claim2_height_channel.csv", "claim2_height_channel.pdf",
  "figure2a_vtpfvc_by_group.csv", "figure2b_variance_decomposition.csv", "figure2_delivered_strain.pdf",
  "pooled_biotrauma_level_contrast.csv", "pooled_biotrauma_association.csv", "pooled_biotrauma_longitudinal_terms.csv",
  "pooled_biotrauma_divergence_lme.csv", "pooled_biotrauma_mean_gap.csv", "pooled_biotrauma_divergence_check.pdf",
  "pooled_biotrauma_divergence_check_unadjusted.pdf", "pooled_biotrauma_level_contrast.pdf",
  "pooled_biotrauma_level_contrast_unadjusted.pdf", "pooled_biotrauma_jm_figure.pdf",
  "pooled_biotrauma_figure4.pdf", "pooled_biotrauma_figure4_unadjusted.pdf", "abstract_figure.pdf", "abstract_figure.png",
  "injury", "Figure_4_injury_biomarkers_joint_model.pdf", "Table_5_injury_biomarkers_joint_model.csv",
  "Figure_S5_day_by_day_around_intubation.pdf", "Figure_2_delivered_strain.pdf", "Figure_S1_joint_model_contrast_by_horizon.pdf")
