# =============================================================================
# Surrogate analysis: assemble the review report (markdown + self-contained HTML)
# =============================================================================
# Reads only aggregate CSVs and PNGs: each site's final/surrogate/, the pooled
# folders of surrogate_pool.R and, if present, surrogate_recovery.R's summary. Small
# counts (1-9) are masked in every table it displays.
#
# Usage (real sites): uvr run code/pooling/run_pooling.R runs this after surrogate_pool.R.
#        Alone: PBWPFVC_RESULTS_ROOT=<root> uvr run code/pooling/surrogate_report.R
# The sites are every folder under the root, except All sites/, whose surrogate/ holds a
# surrogate_cohort_ table (lib/pooling_sites.R), and the pooled labels every folder under
# All sites/surrogate/ with a surrogate_pooled_<label>.csv. Both lists can be overridden:
# PBWPFVC_REPORT_SITES (else PBWPFVC_POOL_SITES) and PBWPFVC_REPORT_POOLS (none: no pooled
# tables). A block no site returned (the supplement's dosing rule, say) is left out.
# Usage (synthetic): PBWPFVC_RESULTS_ROOT=<root> PBWPFVC_REPORT_SITES=synth_A_pfvc,synth_B_pfvc,synth_C_pfvc \
#        PBWPFVC_REPORT_NATIVE=synth_A_native,synth_B_native,synth_C_native PBWPFVC_REPORT_POOLS=pfvc,native \
#        PBWPFVC_REPORT_TRUTHS=pfvc,pfvc_age25,pva,ptlc uvr run code/pooling/surrogate_report.R
# PBWPFVC_REPORT_TRUTHS names the pooled labels of the planted worlds (one per truth) for the
# truth-by-truth section; leave NATIVE and TRUTHS empty for real sites. Output:
# <root>/All sites/surrogate/report/.
# A file named by PBWPFVC_REPORT_READING (markdown) is inserted as the "Reading" section.
# =============================================================================

# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(readr) })
source(file.path("code", "lib", "surrogate_common.R"))
source(file.path("code", "lib", "pooling_sites.R"))
root <- pooling_results_root()
sp <- pooling_env_list
site_override <- if (length(sp("PBWPFVC_REPORT_SITES"))) sp("PBWPFVC_REPORT_SITES") else sp("PBWPFVC_POOL_SITES")
found <- pooling_report_sites(pooling_sites(root, "surrogate", site_override), "surrogate_report")
sites <- found$folder
if (!length(sites)) stop("surrogate_report: no site folder under ", root, " holds surrogate/surrogate_cohort_<site>.csv")
natives <- sp("PBWPFVC_REPORT_NATIVE")
file_site <- setNames(found$site, found$folder)   # the site name in each folder's file names
if (length(natives)) { nf <- pooling_sites(root, "surrogate", natives); file_site <- c(file_site, setNames(nf$site, nf$folder)) }
site_of <- function(s) if (!is.na(s) && s %in% names(file_site)) file_site[[s]] else s
truths <- sp("PBWPFVC_REPORT_TRUTHS")
pool_root <- file.path(root, "All sites", "surrogate")
pools <- sp("PBWPFVC_REPORT_POOLS")
if (identical(pools, "none")) pools <- character() else if (!length(pools)) {
  pools <- list.dirs(pool_root, recursive = FALSE, full.names = FALSE)
  pools <- setdiff(pools[file.exists(file.path(pool_root, pools, paste0("surrogate_pooled_", pools, ".csv")))], truths)
}
absent <- pools[!file.exists(file.path(pool_root, pools, paste0("surrogate_pooled_", pools, ".csv")))]
if (length(absent)) message("surrogate_report: no pooled tables for ", paste(absent, collapse = ", "), " under ", pool_root, " (run surrogate_pool.R first); left out")
pools <- setdiff(pools, absent)
message("surrogate_report: pooled label(s): ", if (length(pools)) paste(pools, collapse = ", ") else "none (no pooled tables)")
reading <- Sys.getenv("PBWPFVC_REPORT_READING", "")
out_dir <- file.path(root, "All sites", "surrogate", "report"); dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

rd <- function(s, block) { f <- file.path(root, s, "surrogate", paste0("surrogate_", block, "_", site_of(s), ".csv"))
  if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE) %>% mutate(site = s, across(matches(COUNT_COLUMNS), as.character)) else NULL }
# NULL when no site returned the block (an optional table, such as the supplement's dosing
# rule), so its section is left out rather than built from an empty table with no columns
rds <- function(ss, block) { x <- bind_rows(lapply(ss, rd, block = block)); if (nrow(x)) x else NULL }
fig <- function(s, name) {
  src <- file.path(root, s, "surrogate", paste0("surrogate_", name, "_", site_of(s), ".png"))
  if (!file.exists(src)) return(NULL)
  dst <- file.path(out_dir, "figures", basename(src)); file.copy(src, dst, overwrite = TRUE); file.path("figures", basename(src))
}
lab <- c(pbw = "PBW", ALL_SURROGATE_SIZES)
f3 <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 3))
f2 <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 2))
ci <- function(e, se) ifelse(is.na(e), "", sprintf("%.2f (%.2f, %.2f)", e, e - 1.96 * se, e + 1.96 * se))
kable <- function(x) paste(knitr::kable(x, format = "pipe"), collapse = "\n")
mask_counts <- function(x) x %>% mutate(across(matches("(^n$|_n$|^n_)"), ~ mask_small(.x)))

md <- c("# Is PBW a biased surrogate for lung size?", "",
        sprintf("Report generated %s from aggregate files only. Sites: %s%s.", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"),
                paste(sites, collapse = ", "), if (length(natives)) paste0("; native worlds: ", paste(natives, collapse = ", ")) else ""),
        "", "Plan: `code/supplement/SURROGATE_PLAN.md` (with amendment 1). Every site file is masked for export (counts of 1-9 shown as <10; subgroups under 10 blanked). Each analysis uses the patients for whom its sizes are valid: PFVC and PFVC at 25 ages 18-89, alveolar volume to 90, TLC and FRC to 80; a comparison of two sizes uses both ranges.", "",
        "Every model has the form **Y = b1 log PBW + b2 log alt + covariates**. If the alternative (alt) is the size Y scales with, b1 = 0 and b2 = the scaling exponent (1 for compliance and spontaneous tidal volume). gamma = -b2 is the association of PBW's error, lambda = log(PBW/alt), with Y at a fixed PBW.", "")
if (nzchar(reading) && file.exists(reading)) md <- c(md, "## Reading", "", readLines(reading, encoding = "UTF-8"), "")

# ---- 1 cohorts ----
coh <- rds(c(sites, natives), "cohort")
if (!is.null(coh)) md <- c(md, "## 1. Cohorts (PBW and PFVC defined, ages 18-89)", "",
  kable(coh %>% transmute(site, cohort, n = mask_small(n), age = f2(age_mean), female = mask_small(female_n), Black = mask_small(black_n),
                          height = f2(height_cm <- height_mean), PBW = f2(pbw_mean), PFVC = f2(pfvc_mean), TLC = f2(ptlc_mean),
                          `VT/PBW` = f2(vtpbw_mean), `over 80` = mask_small(age_over_80_n), `with TLC` = mask_small(with_tlc_n), `with Crs` = mask_small(with_compliance_n), `with PS VT` = mask_small(with_psv_n),
                          deaths = mask_small(deaths_n))), "")

# ---- 2 distribution, identifiability ----
md <- c(md, "## 2. The error by subgroup (descriptive; true by construction of the formulas)", "")
for (s in sites) { f <- fig(s, "fig1_lambda_by_subgroup"); if (!is.null(f)) md <- c(md, sprintf("**%s.** ![lambda by subgroup, %s](%s)", s, s, f), "") }
f <- fig(sites[1], "fig2_dose_by_subgroup"); if (!is.null(f)) md <- c(md, sprintf("![dose by subgroup](%s)", f), "")
dist <- rds(sites, "distribution")
if (!is.null(dist)) md <- c(md, "**Table 2.** PBW's error relative to the cohort average (%, mean) and 6 mL/kg PBW as % of predicted volume, by subgroup (pooled over sites by simple average of site means).", "",
  kable(dist %>% filter(grouping != "all") %>% group_by(grouping, subgroup, alt) %>%
          summarise(err = mean(lambda_centred_pct, na.rm = TRUE), pct = mean(pct_predicted_at_6, na.rm = TRUE), .groups = "drop") %>%
          mutate(cell = ifelse(is.nan(err), "", sprintf("%+.1f%% / %.1f%%", err, pct)), alt = lab[alt]) %>% select(grouping, subgroup, alt, cell) %>%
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
# lambda left: the residual SD of lambda after log PBW and the adjustment, and the share of
# its unadjusted SD (no E-values: lambda is a fixed function of measured inputs)
lambda_left_cell <- function(sd, share) ifelse(is.na(sd), "", sprintf("%.3f (%.0f%%)%s", sd, 100 * share, ifelse(sd < IDENTIFIABLE_SD, " *", "")))
gamma_table <- function(tab, models, adj_keep = c("none", "age", "sex", "height")) tab %>%
  filter(model %in% models, adjustment %in% adj_keep, !is.na(gamma)) %>%
  transmute(site, model, alt = lab[alt], adjustment,
            `gamma (95% CI)` = ci(gamma, se_gamma),
            `SD lambda left (share)` = lambda_left_cell(lambda_resid_sd, share_lambda_left))
pooled_table <- function(label, channel_, models, adj_keep = c("none", "age", "sex", "height", "race")) {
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
if (!is.null(comp)) md <- c(md, "**Table 4c. PBW's error and compliance, with the lambda left after each adjustment** (per site; primary model; gamma = -b2 is the change in log Crs per log unit of lambda at a fixed PBW; SD of lambda left after log PBW and the adjustment, log units, with the share of its unadjusted SD; * below 0.02, not interpreted). Compare with the demographic benchmarks for compliance in Table 6b.", "",
  kable(gamma_table(comp, "primary (given log VT)")), "")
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
if (!is.null(psv)) md <- c(md, "**Table 5c. PBW's error and spontaneous tidal volume, with the lambda left after each adjustment** (all minimal support).", "",
  kable(gamma_table(psv, "all minimal support")), "")
f <- fig(sites[length(sites)], "fig5_psv"); if (!is.null(f)) md <- c(md, sprintf("![psv %s](%s)", sites[length(sites)], f), "")

# ---- 6 mortality ----
mort <- rds(sites, "mortality")
md <- c(md, "## 6. Mortality (supporting; ventilated only; confounded by age)", "",
        "Ventilated only: logistic death on log PBW and log alt, log VT and severity (z log S/F on the scale shared with the control). The ventilated vs control difference-in-differences death model was dropped (2026-12-12). gamma = -b2 is the error's log-odds per log unit at a fixed PBW; OR per 0.1 log units of lambda. Lambda is an exact function of age, sex, height and race, all measured, so there is no unmeasured confounder for an E-value to bound; beside each row is the SD of lambda left after log PBW and that adjustment, with the share of its unadjusted SD. Table 6b gives the observed RR of each demographic on death, for scale.", "")
if (!is.null(mort)) md <- c(md, "**Table 6.** Per site: unadjusted, and adjusted for age, sex or height one at a time (race is pooled in Table 6c).", "",
  kable(mort %>% filter(adjustment %in% c("none", "age", "sex", "height")) %>%
          transmute(site, model, alt = lab[alt], adjustment, deaths = mask_small(n_events),
                    `OR per 0.1 lambda` = ifelse(is.na(gamma), "", sprintf("%.2f (%.2f, %.2f)", exp(0.1 * gamma), exp(0.1 * (gamma - 1.96 * se_gamma)), exp(0.1 * (gamma + 1.96 * se_gamma)))),
                    `SD lambda left (share)` = lambda_left_cell(lambda_resid_sd, share_lambda_left))), "")
bench <- rds(c(sites, natives), "benchmark")
if (!is.null(bench)) md <- c(md, "**Table 6b.** Observed benchmark RR per SD (age, height) or per group (female, Black).", "",
  kable(bench %>% mutate(rr = f2(rr)) %>% pivot_wider(names_from = demographic, values_from = rr)), "")
for (p in pools) { t <- pooled_table(p, "mortality", "ventilated only", c("none", "age", "sex", "height", "race"))
  if (!is.null(t)) md <- c(md, sprintf("**Table 6c (%s, pooled; b2 = -gamma).**", p), "", kable(t), "") }
f <- fig(sites[1], "fig7_mortality"); if (!is.null(f)) md <- c(md, sprintf("![mortality](%s)", f), "")

# ---- 7 other ----
# ---- 7 head-to-head ----
h2h_short <- function(v, i, j) dplyr::case_when(v == "i preferred" ~ paste(lab[i], "preferred"), v == "j preferred" ~ paste(lab[j], "preferred"),
                                                TRUE ~ v)
md <- c(md, "## 7. Direct comparison of the alternatives (amendment 1)", "",
        "Every pair of alternatives in one model, Y = b0 log PBW + bi log alt_i + bj log alt_j + covariates, on the patients for whom both are valid. If alt_i is the size Y scales with, bi is the exponent and bj = 0. Verdict: one is preferred when it adds to the other and the other does not; 'not separable' when neither adds; 'both add' when both do. Pooled term by term (common effect); the site verdicts are listed beside.", "")
for (p in pools) {
  f <- file.path(root, "All sites", "surrogate", p, paste0("surrogate_pooled_h2h_", p, ".csv"))
  if (!file.exists(f)) next
  h <- readr::read_csv(f, show_col_types = FALSE)
  md <- c(md, sprintf("**Table 7 (%s, pooled).**", p), "",
          kable(h %>% transmute(model, adjustment, pair = paste(lab[alt_i], "vs", lab[alt_j]),
                                `b_i (95% CI)` = ci(b_i, se_i), `b_j (95% CI)` = ci(b_j, se_j),
                                `p(i adds)` = f3(p_i_adds), `p(j adds)` = f3(p_j_adds), verdict = h2h_short(verdict, alt_i, alt_j),
                                `sum AIC_i - AIC_j` = f2(delta_aic_sum)) %>% arrange(model, adjustment)), "")
}

md <- c(md, "## 8. Other triangulation", "")
nc <- rds(sites, "negative_control")
if (!is.null(nc)) md <- c(md, "**Table 7a. Negative-control outcomes** (index creatinine and platelets, in the ventilated cohort and in the never-ventilated, hypoxemic no-support control; sizes should carry no exponent). The platelet and creatinine slopes in the control are in injury_quick.", "",
  kable(coef_table(nc, unique(nc$model), "none") %>% select(-`p(b2=1)`)), "")
dz <- rds(c(sites), "dosing")
if (!is.null(dz)) md <- c(md, "**Table 7b. Dosing rule**: slope of log set VT on log size (1 = per-kg dosing by that size; 0 = fixed volume).", "",
  kable(dz %>% transmute(site, size = lab[size], slope = f3(slope), se = f3(se), r2 = f3(r2), `SD VT (mL)` = f2(sd_vt_ml), `SD VT/PBW` = f2(sd_vtpbw))), "")
co2 <- rds(sites, "co2")
if (!is.null(co2)) md <- c(md, "**Table 7c. CO2 clearance, log(VE x PaCO2) (exploratory, not planted).**", "",
  kable(coef_table(co2, unique(co2$model), "none") %>% select(-`p(b2=1)`)), "")

# ---- 8 pooled forests, recovery ----
md <- c(md, "## 9. Pooled across sites", "")
for (p in pools) { f <- pool_fig(p); if (!is.null(f)) md <- c(md, sprintf("**%s** ![pooled %s](%s)", p, p, f), "") }
# ---- 10 different planted truths ----
if (length(truths)) {
  pt <- bind_rows(lapply(truths, function(t) {
    f <- file.path(root, "All sites", "surrogate", t, paste0("surrogate_pooled_", t, ".csv"))
    if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE) %>% mutate(truth = t) else NULL }))
  ph <- bind_rows(lapply(truths, function(t) {
    f <- file.path(root, "All sites", "surrogate", t, paste0("surrogate_pooled_h2h_", t, ".csv"))
    if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE) %>% mutate(truth = t) else NULL }))
  md <- c(md, "## 10. Different planted truths (synthetic only)", "",
          "The same three sites, each built once per planted truth (true lung size = that size x lognormal noise). Pooled (common effect), no adjustment. Each cell: b1 (log PBW) / b2 (log alternative). PBW is the biased surrogate in every world and is never the truth. The analysis alternative that is the truth should read 0 / 1 (mechanics); a different alternative shows how far it misses.", "")
  if (nrow(pt)) md <- c(md, "**Table 10a.**", "",
    kable(pt %>% filter(adjustment == "none", model %in% c("primary (given log VT)", "all minimal support"),
                        term %in% c("b1 (log PBW)", "b2 (log alternative)")) %>%
            mutate(term = ifelse(grepl("^b1", term), "b1", "b2")) %>% select(truth, model, alt, term, ce) %>%
            pivot_wider(names_from = term, values_from = ce) %>%
            mutate(cell = sprintf("%.2f / %.2f", b1, b2), alt = lab[alt], truth = lab[truth]) %>% select(truth, model, alt, cell) %>%
            pivot_wider(names_from = alt, values_from = cell) %>% select(truth, model, any_of(unname(lab))) %>%
            arrange(model, match(truth, lab))), "")
  pair_order <- vapply(alt_pairs(), function(pr) paste(lab[pr[1]], "vs", lab[pr[2]]), "")
  if (nrow(ph)) md <- c(md, "**Table 10b. Direct comparison by planted truth** (pooled; mechanics unadjusted, mortality age-adjusted, since death is planted on age; the preferred size, or the verdict).", "",
    kable(ph %>% filter((model != "mortality, ventilated" & adjustment == "none") | (model == "mortality, ventilated" & adjustment == "age")) %>%
            mutate(pair = paste(lab[alt_i], "vs", lab[alt_j]),
                   v = dplyr::case_when(verdict == "i preferred" ~ lab[alt_i], verdict == "j preferred" ~ lab[alt_j], TRUE ~ verdict),
                   truth = lab[truth]) %>%
            select(model, truth, pair, v) %>% pivot_wider(names_from = pair, values_from = v) %>%
            select(model, truth, any_of(pair_order)) %>% arrange(model, match(truth, lab))), "")
}

rec <- file.path(root, "All sites", "surrogate", "recovery", "surrogate_recovery_summary.csv")
if (file.exists(rec)) {
  r <- readr::read_csv(rec, show_col_types = FALSE)
  file.copy(file.path(dirname(rec), "surrogate_recovery_fig.png"), file.path(out_dir, "figures", "surrogate_recovery_fig.png"), overwrite = TRUE)
  md <- c(md, "## 11. Recovery of planted truths (synthetic only)", "",
          sprintf("Each truth planted %d times per site. PBW is never the truth. Cells where the analysis alternative is the planted truth: mean estimate, coverage of the true value, and rejection of b1 = 0 / b2 = 0.", max(r$reps)), "",
          kable(r %>% filter(!is.na(exp_b2)) %>%
                  transmute(site, truth = lab[truth], model, adjustment, `analysed on` = lab[alt],
                            `b1 (true)` = sprintf("%.2f (%.1f)", mean_b1, exp_b1), `b2 (true)` = sprintf("%.2f (%.1f)", mean_b2, exp_b2),
                            `cover b1` = f2(cover_b1), `cover b2` = f2(cover_b2), `reject b1=0` = f2(reject_b1_zero), `reject b2=0` = f2(reject_b2_zero))), "",
          "![recovery](figures/surrogate_recovery_fig.png)", "")
  rh <- file.path(dirname(rec), "surrogate_recovery_h2h.csv")
  if (file.exists(rh)) {
    h <- readr::read_csv(rh, show_col_types = FALSE)
    md <- c(md, "**Table 11b. Direct comparison in the recovery grid.** For each planted truth and each other alternative: the share of replicates (averaged over sites) in which the truth is preferred / the other is preferred / they are not separable or not identifiable.", "",
            kable(h %>% filter(truth_in_pair) %>% mutate(other = ifelse(truth == alt_i, alt_j, alt_i)) %>%
              group_by(model, truth, other) %>%
              summarise(cell = sprintf("%.2f / %.2f / %.2f", mean(truth_preferred), mean(other_preferred), mean(not_separable | not_identifiable)), .groups = "drop") %>%
              mutate(truth = lab[truth], other = lab[other]) %>%
              pivot_wider(names_from = other, values_from = cell) %>% arrange(model, match(truth, lab))), "")
  }
}
md_path <- file.path(out_dir, "surrogate_report.md")
writeLines(enc2utf8(md), md_path, useBytes = TRUE)
html_path <- file.path(out_dir, "surrogate_report.html")
old <- setwd(out_dir); on.exit(setwd(old), add = TRUE)
markdown::mark_html("surrogate_report.md", output = "surrogate_report.html", options = "+embed_resources")
setwd(old)
message("surrogate_report: ", md_path, " and ", html_path)
