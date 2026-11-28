# =============================================================================
# Surrogate analysis: assemble the review report (markdown + self-contained HTML)
# =============================================================================
# Reads only aggregate CSVs and PNGs: each site's final/surrogate/, the pooled
# folders of surrogate_pool.R and, if present, surrogate_recovery.R's summary. Small
# counts (1-9) are masked in every table it displays.
#
# Usage: PBWPFVC_RESULTS_ROOT=<root> PBWPFVC_REPORT_SITES=synth_A,synth_B,synth_C \
#        PBWPFVC_REPORT_NATIVE=synth_A_native,synth_B_native,synth_C_native \
#        PBWPFVC_REPORT_POOLS=planted,native uvr run code/supplement/surrogate_report.R
# (for real sites set PBWPFVC_REPORT_SITES to the sites, leave NATIVE empty and
#  PBWPFVC_REPORT_POOLS to the pooled label). Output: <root>/All sites/surrogate/report/.
# A file named by PBWPFVC_REPORT_READING (markdown) is inserted as the "Reading" section.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(readr) })
source(file.path("code", "supplement", "surrogate_common.R"))
root <- Sys.getenv("PBWPFVC_RESULTS_ROOT", "results")
sp <- function(v, default) { x <- Sys.getenv(v, default); if (nzchar(x)) strsplit(x, ",")[[1]] else character() }
sites <- sp("PBWPFVC_REPORT_SITES", "synth_A,synth_B,synth_C")
natives <- sp("PBWPFVC_REPORT_NATIVE", "")
pools <- sp("PBWPFVC_REPORT_POOLS", "")
reading <- Sys.getenv("PBWPFVC_REPORT_READING", "")
out_dir <- file.path(root, "All sites", "surrogate", "report"); dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

rd <- function(s, block) { f <- file.path(root, s, "surrogate", paste0("surrogate_", block, "_", s, ".csv"))
  if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE) %>% mutate(site = s) else NULL }
rds <- function(ss, block) bind_rows(lapply(ss, rd, block = block))
fig <- function(s, name) {
  src <- file.path(root, s, "surrogate", paste0("surrogate_", name, "_", s, ".png"))
  if (!file.exists(src)) return(NULL)
  dst <- file.path(out_dir, "figures", basename(src)); file.copy(src, dst, overwrite = TRUE); file.path("figures", basename(src))
}
lab <- c(pbw = "PBW", SURROGATE_SIZES)
f3 <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 3))
f2 <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 2))
ci <- function(e, se) ifelse(is.na(e), "", sprintf("%.2f (%.2f, %.2f)", e, e - 1.96 * se, e + 1.96 * se))
kable <- function(x) paste(knitr::kable(x, format = "pipe"), collapse = "\n")
mask_counts <- function(x) x %>% mutate(across(matches("(^n$|_n$|^n_)"), ~ mask_small(.x)))

md <- c("# Is PBW a biased surrogate for lung size?", "",
        sprintf("Report generated %s from aggregate files only. Sites: %s%s.", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"),
                paste(sites, collapse = ", "), if (length(natives)) paste0("; native worlds: ", paste(natives, collapse = ", ")) else ""),
        "", "Plan: `code/supplement/SURROGATE_PLAN.md`. Counts of 1-9 are shown as <10.", "",
        "Every model has the form **Y = b1 log PBW + b2 log alt + covariates**. If the alternative (alt) is the size Y scales with, b1 = 0 and b2 = the scaling exponent (1 for compliance and spontaneous tidal volume). gamma = -b2 is the association of PBW's error, lambda = log(PBW/alt), with Y at a fixed PBW.", "")
if (nzchar(reading) && file.exists(reading)) md <- c(md, "## Reading", "", readLines(reading, encoding = "UTF-8"), "")

# ---- 1 cohorts ----
coh <- rds(c(sites, natives), "cohort")
if (!is.null(coh)) md <- c(md, "## 1. Cohorts (common sample: every size defined, age 18-80)", "",
  kable(coh %>% transmute(site, cohort, n = mask_small(n), age = f2(age_mean), female = mask_small(female_n), Black = mask_small(black_n),
                          height = f2(height_cm <- height_mean), PBW = f2(pbw_mean), PFVC = f2(pfvc_mean), TLC = f2(ptlc_mean),
                          `VT/PBW` = f2(vtpbw_mean), `with Crs` = mask_small(with_compliance_n), `with PS VT` = mask_small(with_psv_n),
                          deaths = mask_small(deaths_n))), "")

# ---- 2 distribution, identifiability ----
md <- c(md, "## 2. The error by subgroup (descriptive; true by construction of the formulas)", "")
for (s in sites) { f <- fig(s, "fig1_lambda_by_subgroup"); if (!is.null(f)) md <- c(md, sprintf("**%s.** ![lambda by subgroup, %s](%s)", s, s, f), "") }
f <- fig(sites[1], "fig2_dose_by_subgroup"); if (!is.null(f)) md <- c(md, sprintf("![dose by subgroup](%s)", f), "")
dist <- rds(sites, "distribution")
if (!is.null(dist)) md <- c(md, "**Table 2.** PBW's error relative to the cohort average (%, mean) and 6 mL/kg PBW as % of predicted volume, by subgroup (pooled over sites by simple average of site means).", "",
  kable(dist %>% filter(grouping != "all") %>% group_by(grouping, subgroup, alt) %>%
          summarise(err = mean(lambda_centred_pct), pct = mean(pct_predicted_at_6), n = sum(n), .groups = "drop") %>%
          mutate(cell = sprintf("%+.1f%% / %.1f%%", err, pct), alt = lab[alt]) %>% select(grouping, subgroup, alt, cell) %>%
          pivot_wider(names_from = alt, values_from = cell)), "")
idf <- rds(sites, "identifiability")
if (!is.null(idf)) md <- c(md, "**Table 3.** Identifiability: SD of lambda left after each adjustment (log units; averaged over sites). Below 0.02 a row is not interpreted.", "",
  kable(idf %>% group_by(alt, adjustment) %>% summarise(sd = mean(sd_lambda), share = mean(share_lambda_left), .groups = "drop") %>%
          mutate(cell = sprintf("%.3f (%.0f%%)%s", sd, 100 * share, ifelse(sd < IDENTIFIABLE_SD, " *", "")), alt = lab[alt]) %>%
          select(alt, adjustment, cell) %>% pivot_wider(names_from = adjustment, values_from = cell)), "")

coef_table <- function(tab, models, adj_keep = names(SURROGATE_ADJUSTMENTS)) tab %>%
  filter(model %in% models, adjustment %in% adj_keep) %>%
  transmute(site, model, alt = lab[alt], adjustment, n = mask_small(n), b1 = ci(b1, se_b1), b2 = ci(b2, se_b2),
            `p(b1=0)` = f3(p_b1_zero), `p(b2=1)` = f3(p_b2_expected), `SD lambda` = f3(lambda_resid_sd))
ev_table <- function(tab, models, adj_keep = c("none", "age", "sex", "height")) tab %>%
  filter(model %in% models, adjustment %in% adj_keep, !is.na(gamma)) %>%
  transmute(site, model, alt = lab[alt], adjustment,
            `gamma (95% CI)` = ci(gamma, se_gamma),
            `E per 0.1 lambda (CI)` = sprintf("%.2f (%.2f)", e_01, e_01_ci),
            `E per SD lambda (CI)` = sprintf("%.2f (%.2f)", e_sd, e_sd_ci), `SD lambda` = f3(lambda_resid_sd))
pooled_table <- function(label, channel_, models, adj_keep = c("none", "age", "sex", "height", "race", "age_race")) {
  f <- file.path(root, "All sites", "surrogate", label, paste0("surrogate_pooled_", label, ".csv"))
  if (!file.exists(f)) return(NULL)
  readr::read_csv(f, show_col_types = FALSE) %>% filter(channel == channel_, model %in% models, adjustment %in% adj_keep,
                                                       term != "gamma (lambda at fixed PBW)") %>%
    transmute(model, alt = lab[alt], adjustment, term = sub(" .*", "", term),
              cell = sprintf("%.2f (%.2f, %.2f)%s", ce, ce_lo, ce_hi, ifelse(!is.na(I2) & I2 > 50, sprintf(" I2=%.0f%%", I2), ""))) %>%
    pivot_wider(names_from = term, values_from = cell) %>% arrange(model, factor(alt, levels = lab), adjustment)
}
pool_fig <- function(label) {
  src <- file.path(root, "All sites", "surrogate", label, paste0("surrogate_pooled_forest_", label, ".png"))
  if (!file.exists(src)) return(NULL); dst <- file.path(out_dir, "figures", basename(src)); file.copy(src, dst, overwrite = TRUE)
  file.path("figures", basename(src))
}

# ---- 3 compliance ----
md <- c(md, "## 3. Compliance (primary mechanics channel)", "",
        "log Crs on log PBW and log alt, conditioned on log VT (Crs = VT/dP, so without log VT the fit is coupled to the dosing rule), PEEP, severity (z log S/F) and a BMI spline. Expected if alt is lung size: b1 = 0, b2 = 1.", "")
for (p in pools) { t <- pooled_table(p, "compliance", "primary (given log VT)")
  if (!is.null(t)) md <- c(md, sprintf("**Table 4 (%s, pooled common effect, 95%% CI; I2 shown when > 50%%).**", p), "", kable(t), "") }
for (p in pools) { t <- pooled_table(p, "compliance", c("naive (coupled)", "healthier lungs (PEEP<=8, SF top third)"), c("none", "age"))
  if (!is.null(t)) md <- c(md, sprintf("**Table 4b (%s, pooled).** The naive model without log VT, and the healthier-lung stratum.", p), "", kable(t), "") }
for (s in sites[1]) for (nm in c("fig3_compliance", "fig4_compliance_calibration")) { f <- fig(s, nm); if (!is.null(f)) md <- c(md, sprintf("![%s %s](%s)", nm, s, f), "") }
comp <- rds(sites, "compliance")
if (!is.null(comp)) md <- c(md, "**Table 4c. PBW's error and compliance, with E-values** (per site; primary model; gamma = -b2 is the change in log Crs per log unit of lambda at a fixed PBW; E-values for RR ~ exp(0.91 d), VanderWeele 2017). Compare with the demographic benchmarks for compliance in Table 6b.", "",
  kable(ev_table(comp, "primary (given log VT)")), "")
cp <- rds(c(sites, natives), "coupling")
if (!is.null(cp)) md <- c(md, "**Table 4d. Coupling diagnostic**: the coefficient on log VT in log Crs (0 = driving pressure follows VT; 1 = it does not, so compliance and Ers x PBW are coupled to the dosing rule by arithmetic). Both synthetic worlds set dP = VT/Crs, so this is 0 by construction here; a real site's value says how far the naive and normalised-elastance readings can be trusted.", "",
  kable(cp %>% transmute(site, `log VT coefficient` = sprintf("%.3f (SE %.3f)", log_vt_coef, se), n = mask_small(n))), "")
for (s in natives[1]) { f <- fig(s, "fig4_compliance_calibration"); if (!is.null(f)) md <- c(md, sprintf("Native world (nothing planted), %s: ![calibration native](%s)", s, f), "") }

# ---- 4 elastance ----
el <- rds(c(sites, natives), "elastance")
if (!is.null(el)) md <- c(md, "## 4. Normalised elastance", "",
  "Gradient (t) of log(Ers x size) on each input alone; the right size leaves the smallest gradients. Last column: sum of squared t over the four inputs.", "",
  kable(el %>% group_by(site, size) %>% summarise(age = f2(t[demographic == "age"]), height = f2(t[demographic == "height"]),
                                                  female = f2(t[demographic == "female"]), black = f2(t[demographic == "black"]),
                                                  `sum t^2` = f2(sum(t^2)), `SD log(Ers x size)` = f3(sd_log_norm_ers[1]), .groups = "drop") %>%
          mutate(size = lab[size])), "")
f <- fig(sites[1], "fig6_elastance_gradients"); if (!is.null(f)) md <- c(md, sprintf("![elastance](%s)", f), "")

# ---- 5 pressure support ----
md <- c(md, "## 5. Spontaneous tidal volume on minimal pressure support", "",
        "log observed VT on log PBW and log alt, with PS level and PEEP; rows at PS <= 8 and PEEP <= 8. Expected if alt is lung size: b1 = 0, b2 = 1. If clinicians titrate PS to a mL/kg PBW target, b1 moves towards the titration share.", "")
for (p in pools) { t <- pooled_table(p, "psv", c("all minimal support", "PS <= 5", "PS 6-8"), c("none", "age"))
  if (!is.null(t)) md <- c(md, sprintf("**Table 5 (%s, pooled).**", p), "", kable(t), "") }
psv <- rds(sites, "psv")
if (!is.null(psv)) md <- c(md, "**Table 5b.** Per site, PFVC, no adjustment (site C plants titration of PS towards 7 mL/kg PBW).", "",
  kable(coef_table(psv %>% filter(alt == "pfvc"), c("all minimal support", "PS <= 5", "PS 6-8"), "none")), "")
if (!is.null(psv)) md <- c(md, "**Table 5c. PBW's error and spontaneous tidal volume, with E-values** (all minimal support).", "",
  kable(ev_table(psv, "all minimal support")), "")
f <- fig(sites[length(sites)], "fig5_psv"); if (!is.null(f)) md <- c(md, sprintf("![psv %s](%s)", sites[length(sites)], f), "")

# ---- 6 mortality ----
mort <- rds(sites, "mortality")
md <- c(md, "## 6. Mortality (triangulation; confounded by age)", "",
        "Ventilated only: logistic death on log PBW and log alt, log VT and severity. Ventilated vs control: the ventilation-specific terms against the no-support cohort. gamma = -b2 is the error's log-odds per log unit at a fixed PBW; OR per 0.1 log units of lambda; E-values use RR ~ sqrt(OR). Beside them, the observed RR of each demographic (Table 6b): an unmeasured confounder needs only an association of that order with death, because lambda is an exact function of the demographics.", "")
if (!is.null(mort)) md <- c(md, "**Table 6.** Per site: unadjusted, and adjusted for age, sex or height one at a time (race and age + race are pooled in Table 6c).", "",
  kable(mort %>% filter(adjustment %in% c("none", "age", "sex", "height")) %>%
          transmute(site, model, alt = lab[alt], adjustment, deaths = mask_small(n_events),
                    `OR per 0.1 lambda` = ifelse(is.na(gamma), "", sprintf("%.2f (%.2f, %.2f)", exp(0.1 * gamma), exp(0.1 * (gamma - 1.96 * se_gamma)), exp(0.1 * (gamma + 1.96 * se_gamma)))),
                    `E-value (CI)` = ifelse(is.na(e_01), "", sprintf("%.2f (%.2f)", e_01, e_01_ci)),
                    `E per SD (CI)` = ifelse(is.na(e_sd), "", sprintf("%.2f (%.2f)", e_sd, e_sd_ci)), `SD lambda` = f3(lambda_resid_sd))), "")
bench <- rds(c(sites, natives), "benchmark")
if (!is.null(bench)) md <- c(md, "**Table 6b.** Observed benchmark RR per SD (age, height) or per group (female, Black).", "",
  kable(bench %>% mutate(rr = f2(rr)) %>% pivot_wider(names_from = demographic, values_from = rr)), "")
for (p in pools) { t <- pooled_table(p, "mortality", c("ventilated only", "ventilated vs control"), c("none", "age", "sex", "height", "race", "age_race"))
  if (!is.null(t)) md <- c(md, sprintf("**Table 6c (%s, pooled; b2 = -gamma).**", p), "", kable(t), "") }
f <- fig(sites[1], "fig7_mortality"); if (!is.null(f)) md <- c(md, sprintf("![mortality](%s)", f), "")

# ---- 7 other ----
md <- c(md, "## 7. Other triangulation", "")
nc <- rds(sites, "negative_control")
if (!is.null(nc)) md <- c(md, "**Table 7a. Negative-control outcomes** (index creatinine and platelets; sizes should carry no exponent).", "",
  kable(coef_table(nc, unique(nc$model), "none") %>% select(-`p(b2=1)`)), "")
dz <- rds(c(sites), "dosing")
if (!is.null(dz)) md <- c(md, "**Table 7b. Dosing rule**: slope of log set VT on log size (1 = per-kg dosing by that size; 0 = fixed volume).", "",
  kable(dz %>% transmute(site, size = lab[size], slope = f3(slope), se = f3(se), r2 = f3(r2), `SD VT (mL)` = f2(sd_vt_ml), `SD VT/PBW` = f2(sd_vtpbw))), "")
co2 <- rds(sites, "co2")
if (!is.null(co2)) md <- c(md, "**Table 7c. CO2 clearance, log(VE x PaCO2) (exploratory, not planted).**", "",
  kable(coef_table(co2, unique(co2$model), "none") %>% select(-`p(b2=1)`)), "")

# ---- 8 pooled forests, recovery ----
md <- c(md, "## 8. Pooled across sites", "")
for (p in pools) { f <- pool_fig(p); if (!is.null(f)) md <- c(md, sprintf("**%s** ![pooled %s](%s)", p, p, f), "") }
rec <- file.path(root, "All sites", "surrogate", "recovery", "surrogate_recovery_summary.csv")
if (file.exists(rec)) {
  r <- readr::read_csv(rec, show_col_types = FALSE)
  file.copy(file.path(dirname(rec), "surrogate_recovery_fig.png"), file.path(out_dir, "figures", "surrogate_recovery_fig.png"), overwrite = TRUE)
  md <- c(md, "## 9. Recovery of planted truths (synthetic only)", "",
          sprintf("Each truth planted %d times per site. Cells where the analysis alternative is the truth (or the truth is PBW): mean estimate, coverage of the true value, and rejection of b1 = 0 / b2 = 0.", max(r$reps)), "",
          kable(r %>% filter(!is.na(exp_b2)) %>%
                  transmute(site, truth = lab[truth], model, adjustment, `analysed on` = lab[alt],
                            `b1 (true)` = sprintf("%.2f (%.1f)", mean_b1, exp_b1), `b2 (true)` = sprintf("%.2f (%.1f)", mean_b2, exp_b2),
                            `cover b1` = f2(cover_b1), `cover b2` = f2(cover_b2), `reject b1=0` = f2(reject_b1_zero), `reject b2=0` = f2(reject_b2_zero))), "",
          "![recovery](figures/surrogate_recovery_fig.png)", "")
}
md_path <- file.path(out_dir, "surrogate_report.md")
writeLines(enc2utf8(md), md_path, useBytes = TRUE)
html_path <- file.path(out_dir, "surrogate_report.html")
old <- setwd(out_dir); on.exit(setwd(old), add = TRUE)
markdown::mark_html("surrogate_report.md", output = "surrogate_report.html", options = "+embed_resources")
setwd(old)
message("surrogate_report: ", md_path, " and ", html_path)
