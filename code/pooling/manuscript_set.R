# =============================================================================
# The pooled manuscript set: numbered tables, Figure 3 and the index
# =============================================================================
# The last pooling step. It refits nothing and pools only what the sites returned:
# it formats the tables the earlier steps pooled (estimates/, surrogate/) and the
# sites' own aggregate tables into the numbered tables of lib/manuscript_items.R,
# draws Figure 3 from the surrogate estimates, and writes All sites/INDEX.md, which
# maps every numbered item to what it shows, its legend and the script that makes it,
# and says which items this run could not make and why.
#
#   Table 1, S1  cohort characteristics (03 table1_, gated and ungated)
#   Table 2      PBW's error by subgroup (02 surrogate_distribution_)
#   Table 3      VT/PFVC and VT/PBW with mortality and VFDs (03 regression_results_long_,
#                each site's estimates and their pool)
#   Table 4, S7  PBW's error with mortality, compliance and PSV (surrogate_pooled_<label>.csv)
#   Figure 3     the same, by site and pooled (04, 05 surrogate_ tables)
#   Table 5      the lead injury result: after intubation minus after HFNC or NIV (09)
#   Table 6, S4  the joint models (estimates/biotrauma/)
#   Table S2     lambda left after each adjustment (02 surrogate_identifiability_)
#   Table S3     E-values (03 evalues_)
#   Table S5, S6 the injury slopes and day-by-day changes (estimates/injury/)
#   Table S8     slopes before and after intubation, with coverage (estimates/injury/)
#   Table S9     the day-by-day gap around intubation and the comparison event
#
# Every table goes through write_masked_csv (lib/masking.R). Sites are anonymised as
# they are read ("Site A" = the largest cohort), and the script stops if a real site
# name reaches a table. Files earlier runs wrote at the top of All sites/ and no step
# writes now are listed in INDEX.md for deletion by hand; nothing is deleted here.
#
# Usage: uvr run code/pooling/run_pooling.R runs this last. Alone, after the other steps:
#        PBWPFVC_RESULTS_ROOT=/path/to/results uvr run code/pooling/manuscript_set.R
# =============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(here); library(metafor) })
source(here("code", "lib", "pooling_sites.R"))
source(here("code", "lib", "masking.R"))
source(here("code", "lib", "manuscript_items.R"))
source(here("code", "lib", "site_forest.R"))
source(here("code", "lib", "jm_main_figure.R"))   # JM_ARM_LEVELS / JM_ARM_SHORT: the joint-model arms shown
source(here("utils", "site_anonymization.R"))

root <- pooling_results_root()
if (!dir.exists(root)) stop("results root not found: ", root)
sites <- pooling_report_sites(pooling_sites(root, "attrition", pooling_env_list("PBWPFVC_POOL_SITES")), "manuscript_set")$folder
if (!length(sites)) stop("manuscript_set: no site folder under ", root, " holds cross_sectional/attrition_log_<site>.csv")
out_dir <- file.path(root, POOLED_FOLDER); dir.create(out_dir, showWarnings = FALSE)
est_root <- file.path(out_dir, ESTIMATES_FOLDER)
label <- Sys.getenv("PBWPFVC_POOL_LABEL", "all")

alias_tbl <- build_site_aliases(file.path(root, sites))
print_site_alias_key(alias_tbl)
anon <- function(x) anonymize_site(x, alias_tbl$aliases)
REAL_SITE_NAMES <- unique(c(alias_tbl$table$site, alias_tbl$table$folder))
SITE_LABELS <- sort(unique(anon(sites)))

made <- list()      # item id -> "made" or the reason it was not
note <- function(id, why) { made[[id]] <<- why; message(id, ": ", why) }

# --- reading -----------------------------------------------------------------------
# One family from every site (<site folder>/<sub>/<prefix><site name>.csv), counts as
# text (a masked count reads "<10"), the site anonymised. A site without it is named.
read_sites <- function(sub, prefix) {
  got <- map(sites, function(s) {
    site_name <- alias_tbl$table$site[alias_tbl$table$folder == s]
    f <- file.path(root, s, sub, paste0(prefix, site_name, ".csv"))
    if (!file.exists(f)) return(NULL)
    hdr <- names(read_csv(f, n_max = 0, show_col_types = FALSE))
    as_text <- grep(COUNT_COLUMNS, hdr, value = TRUE)
    read_csv(f, show_col_types = FALSE, guess_max = 1e5,
             col_types = do.call(cols, c(setNames(as.list(rep("c", length(as_text))), as_text),
                                         list(.default = col_guess())))) %>%
      mutate(site = anon(s))
  })
  missing <- sites[map_lgl(got, is.null)]
  if (length(missing)) message("  ", sub, "/", prefix, "<site>.csv not returned by: ", paste(anon(missing), collapse = ", "))
  bind_rows(got)
}
read_pooled <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) return(NULL)
  d <- read_csv(f, show_col_types = FALSE, guess_max = 1e5)
  # a horizon panel reads as a number ("24") in one table and as text ("7d") in another
  if ("panel_h" %in% names(d)) d$panel_h <- as.character(d$panel_h)
  d
}

# --- formatting --------------------------------------------------------------------
num <- function(x, digits = NULL) {
  if (!is.null(digits)) return(ifelse(is.na(x), "", formatC(x, format = "f", digits = digits)))
  ifelse(is.na(x), "", ifelse(abs(x) >= 100, formatC(x, format = "f", digits = 0),
                              ifelse(abs(x) >= 10, formatC(x, format = "f", digits = 1), formatC(x, format = "f", digits = 2))))
}
ci_text <- function(est, lo, hi, digits = 2)
  ifelse(is.na(est), "", paste0(num(est, digits), " (", num(lo, digits), ", ", num(hi, digits), ")"))
i2_text <- function(x) ifelse(is.na(x), "", paste0(formatC(x, format = "f", digits = 0), "%"))
# A total of count columns across sites: the released counts summed, "\u2265" when a
# site masked its count, "masked" when every site did.
count_text <- function(x) {
  v <- masked_count(x); masked <- any(is.na(v) & !is.na(x) & nzchar(x))
  tot <- sum(v, na.rm = TRUE)
  if (masked && tot == 0) "masked" else paste0(if (masked) "\u2265" else "", tot)
}

# One pooling rule for every table (lib/pool_effects.R): random effects from three
# datasets up; with two, the average of those two. The column head says "Pooled", and the
# Pooling column says which it is.
source(file.path("code", "lib", "pool_effects.R"))
pooling_text <- function(k) case_when(is.na(k) | k == 0 ~ "", k >= MIN_K_RANDOM ~ "random effects", k == 2 ~ "average of 2 datasets", TRUE ~ "single dataset")
# a second interval only where it adds something
ci_if <- function(show, est, lo, hi, ...) if_else(show & is.finite(est), ci_text(est, lo, hi, ...), "")

# Write one numbered table through the masking rule, after checking no real site name.
write_item <- function(d, id) {
  hit <- intersect(unlist(lapply(d, function(col) if (is.character(col)) unique(unlist(strsplit(col, ";"))) else NULL)),
                   REAL_SITE_NAMES)
  hit <- c(hit, intersect(names(d), REAL_SITE_NAMES))
  if (length(hit)) stop(id, ": a real site name reached the table (", paste(hit, collapse = ", "), ")")
  write_masked_csv(d, ms_path(out_dir, id))
  note(id, "made")
}

# =============================================================================
# Tables 1 and S1: cohort characteristics, by site and pooled
# =============================================================================
cohort_table <- function(t1) {
  t1 <- t1 %>% mutate(level = coalesce(as.character(level), ""),
                      row = factor(paste(characteristic, level, sep = "\r"),
                                   levels = unique(paste(characteristic, level, sep = "\r"))))
  cont <- !is.na(t1$median)
  cell <- case_when(
    t1$characteristic == "Patients" ~ as.character(coalesce(t1$n_patients, t1$n)),
    cont ~ paste0(num(t1$median), " [", num(t1$q1), ", ", num(t1$q3), "]"),
    is.na(masked_count(t1$n_patients)) ~ coalesce(t1$n_patients, ""),
    TRUE ~ paste0(t1$n_patients, " (", num(t1$percent, 1), "%)"))
  wide <- t1 %>% mutate(cell = cell) %>% select(row, characteristic, level, site, cell) %>%
    pivot_wider(names_from = site, values_from = cell)
  pooled <- t1 %>% group_by(row) %>% group_modify(function(g, key) {
    if (g$characteristic[1] == "Patients") return(tibble(Pooled = count_text(coalesce(g$n_patients, g$n))))
    if (any(!is.na(g$median))) {
      m <- g$median[!is.na(g$median)]
      return(tibble(Pooled = if (length(m) > 1) paste0("site medians ", num(min(m)), " to ", num(max(m))) else num(m)))
    }
    tot <- count_text(g$n_patients); den <- sum(masked_count(g$n), na.rm = TRUE)
    tot_n <- suppressWarnings(as.numeric(sub("\u2265", "", tot)))
    tibble(Pooled = if (is.na(tot_n) || den == 0) tot else paste0(tot, " (", num(100 * tot_n / den, 1), "%)"))
  }) %>% ungroup()
  wide %>% left_join(pooled, by = "row") %>% arrange(row) %>%
    select(Characteristic = characteristic, Level = level, any_of(SITE_LABELS), Pooled)
}
t1 <- read_sites("cross_sectional", "table1_")
if (nrow(t1)) write_item(cohort_table(t1), "Table 1") else note("Table 1", "no site returned cross_sectional/table1_")
t1u <- read_sites(file.path("ungated", "cross_sectional"), "table1_")
if (nrow(t1u)) write_item(cohort_table(t1u), "Table S1") else note("Table S1", "no site returned ungated/cross_sectional/table1_")

# =============================================================================
# Table 2: PBW's error by subgroup (simple average of the site means, as the report)
# =============================================================================
dist <- read_sites("surrogate", "surrogate_distribution_")
if (nrow(dist)) {
  dist <- dist %>% filter(alt == "pfvc")
  GROUPING <- c(all = "All patients", sex_height = "Sex and height", age = "Age (years)", race = "Race")
  rng <- function(x) { x <- x[!is.na(x)]; if (length(x) > 1) paste0(" [", num(min(x), 1), " to ", num(max(x), 1), "]") else "" }
  t2 <- dist %>% mutate(grouping = factor(grouping, levels = unique(c(names(GROUPING), grouping))),
                        subgroup = factor(subgroup, levels = unique(subgroup))) %>%
    group_by(grouping, subgroup) %>%
    summarise(n = count_text(n),
              err = paste0(num(mean(lambda_centred_pct, na.rm = TRUE), 1), rng(lambda_centred_pct)),
              pct6 = paste0(num(mean(pct_predicted_at_6, na.rm = TRUE), 1), rng(pct_predicted_at_6)),
              k = sum(!is.na(lambda_centred_pct)), .groups = "drop") %>%
    arrange(grouping, subgroup) %>%
    transmute(Group = coalesce(GROUPING[as.character(grouping)], as.character(grouping)), Subgroup = as.character(subgroup), n,
              `PBW's error vs cohort average, % [site range]` = err,
              `6 mL/kg PBW as % of predicted FVC [site range]` = pct6, `Sites` = k)
  write_item(t2, "Table 2")
} else note("Table 2", "no site returned surrogate/surrogate_distribution_")

# =============================================================================
# Table 3: VT/PFVC and VT/PBW with mortality and VFDs, by site and pooled
# =============================================================================
reg <- read_sites("cross_sectional", "regression_results_long_")
if (nrow(reg)) {
  EXPOSURE <- c(vtpfvc = "VT/PFVC, per 1 percentage point", vtpbw = "VT/PBW, per 1 mL/kg")
  ADJ <- c(adjusted = "Full covariates", unadjusted = "SOFA + S/F only")
  reg <- reg %>% filter(term %in% names(EXPOSURE)) %>%
    mutate(ratio = estimate_type %in% c("OR", "HR", "RR") | grepl("odds|hazard|ratio", outcome_scale, ignore.case = TRUE),
           y = if_else(ratio, suppressWarnings(log(estimate)), estimate), se = std_error)
  key <- c("analysis", "model_spec", "adjustment", "term")
  site_cells <- reg %>% mutate(cell = if_else(ratio, ci_text(estimate, conf_low, conf_high), ci_text(estimate, conf_low, conf_high))) %>%
    select(all_of(key), site, cell) %>% pivot_wider(names_from = site, values_from = cell)
  pooled <- reg %>% group_by(across(all_of(key))) %>%
    group_modify(function(g, k) {
      p <- pool_effects(g$y, g$se); r <- g$ratio[1]; f <- if (r) exp else identity
      tibble(Pooled = ci_text(f(p$pooled), f(p$lo), f(p$hi)), Pooling = pooling_text(p$k),
             Prediction = ci_if(p$k >= MIN_K_RANDOM, f(p$pooled), f(p$pi_lo), f(p$pi_hi)),
             Common = ci_if(p$k >= MIN_K_RANDOM, f(p$ce_pooled), f(p$ce_lo), f(p$ce_hi)),
             k = p$k, `I2` = i2_text(p$i2), scale = if (r) paste(g$estimate_type[1], "per unit") else "difference per unit")
    }) %>% ungroup()
  spec_order <- c("VT/PFVC", "VT/PBW", "VT/PFVC + VT/PBW")
  t3 <- site_cells %>% left_join(pooled, by = key) %>%
    mutate(analysis = factor(analysis, unique(c("Mortality", "28-day VFDs", analysis))),
           model_spec = factor(model_spec, unique(c(spec_order, model_spec))),
           adjustment = factor(adjustment, unique(c("adjusted", "unadjusted", adjustment))),
           term = factor(term, names(EXPOSURE))) %>%
    arrange(analysis, adjustment, model_spec, term) %>%
    transmute(Outcome = as.character(analysis), Scale = scale, Adjustment = coalesce(ADJ[as.character(adjustment)], as.character(adjustment)),
              Model = as.character(model_spec), Exposure = EXPOSURE[as.character(term)],
              across(any_of(SITE_LABELS)), `Pooled (95% CI)` = Pooled, Pooling, k, `I2`,
              `Pooled (95% prediction interval)` = Prediction, `Sensitivity: common effect (95% CI)` = Common)
  write_item(t3, "Table 3")
} else note("Table 3", "no site returned cross_sectional/regression_results_long_")

# =============================================================================
# Tables 4 and S7, Figure 3: PBW's error and mortality, compliance and PSV
# =============================================================================
PRIMARY <- c(mortality = "ventilated only", compliance = "primary (given log VT)", psv = "all minimal support")
CHANNEL <- c(mortality = "In-hospital mortality, OR", compliance = "Respiratory system compliance, % change",
             psv = "Tidal volume on minimal pressure support, % change")
ADJ_ORDER <- c("none", "age", "sex", "height", "race")
# gamma per log unit of lambda -> the display scale per 0.1 log units
show_scale <- function(channel, x) if_else(channel == "mortality", exp(0.1 * x), 100 * (exp(0.1 * x) - 1))
sp <- read_pooled(root, POOLED_FOLDER, "surrogate", label, paste0("surrogate_pooled_", label, ".csv"))
if (!is.null(sp)) {
  g <- sp %>% filter(term == "gamma (lambda at fixed PBW)", alt == "pfvc") %>%
    mutate(est = show_scale(channel, pooled), lo = show_scale(channel, lo), hi = show_scale(channel, hi),
           ce_est = show_scale(channel, ce_pooled), ce_l = show_scale(channel, ce_lo), ce_h = show_scale(channel, ce_hi),
           pi_l = show_scale(channel, pi_lo), pi_h = show_scale(channel, pi_hi),
           primary = model == PRIMARY[channel],
           adjustment = factor(adjustment, unique(c(ADJ_ORDER, adjustment))),
           channel = factor(channel, unique(c(names(CHANNEL), channel))))
  surrogate_table <- function(d, with_model) d %>% arrange(channel, model, adjustment) %>%
    transmute(Outcome = coalesce(CHANNEL[as.character(channel)], as.character(channel)),
              Model = model, Adjustment = if_else(adjustment == "none", "Unadjusted", paste("Adjusted for", adjustment)),
              k, `Per 0.1 log units of lambda, pooled (95% CI)` = ci_text(est, lo, hi), Pooling = pooling_text(k),
              `I2` = i2_text(i2), `Pooled (95% prediction interval)` = ci_if(k >= MIN_K_RANDOM, est, pi_l, pi_h),
              `Sensitivity: common effect (95% CI)` = ci_if(k >= MIN_K_RANDOM, ce_est, ce_l, ce_h)) %>%
    { if (with_model) . else select(., -Model) }
  if (any(g$primary)) write_item(surrogate_table(filter(g, primary), FALSE), "Table 4") else note("Table 4", "no pooled primary model")
  if (any(!g$primary)) write_item(surrogate_table(filter(g, !primary), TRUE), "Table S7") else note("Table S7", "no sensitivity model pooled")

  site_g <- bind_rows(map(names(PRIMARY), function(ch) {
    read_sites("surrogate", paste0("surrogate_", ch, "_")) %>% mutate(channel = ch)
  })) %>% filter(alt == "pfvc", adjustment == "none", model == PRIMARY[channel], is.finite(gamma), is.finite(se_gamma)) %>%
    transmute(channel, who = site, est = show_scale(channel, gamma), lo = show_scale(channel, gamma - 1.96 * se_gamma),
              hi = show_scale(channel, gamma + 1.96 * se_gamma), pooled = FALSE)
  fd <- bind_rows(site_g, g %>% filter(primary, adjustment == "none") %>%
                    transmute(channel = as.character(channel), who = SITE_FOREST_POOLED, est, lo, hi, pooled = TRUE))
  if (nrow(fd)) {
    F3_TITLE <- c(mortality = "In-hospital mortality", compliance = "Respiratory system compliance",
                  psv = "Tidal volume on minimal\npressure support")
    F3_X <- c(mortality = "Odds ratio", compliance = "% change", psv = "% change")
    channels <- intersect(names(PRIMARY), unique(fd$channel))
    panels <- lapply(channels, function(ch)
      site_forest_panel(fd %>% filter(channel == ch) %>% transmute(site = as.character(who), estimate = est, lo, hi),
                        SITE_LABELS, F3_TITLE[[ch]], F3_X[[ch]], null = if (ch == "mortality") 1 else 0))
    p3 <- patchwork::wrap_plots(panels, nrow = 1) +
      patchwork::plot_annotation(caption = paste0("Per 0.1 log units of lambda = log(PBW/PFVC) at a fixed PBW, unadjusted; 95% CI\ndiamond: ", pool_caption(g$k[g$primary])))
    ggsave(ms_path(out_dir, "Figure 3"), p3, width = 3.6 * length(panels) + 0.6, height = site_forest_height(length(SITE_LABELS)) + 0.3)
    note("Figure 3", "made")
  } else note("Figure 3", "no site estimates for the primary models")
} else for (id in c("Table 4", "Table S7", "Figure 3"))
  note(id, paste0("no pooled surrogate table (surrogate/", label, "/); the surrogate_pool step needs two or more sites"))

# =============================================================================
# Tables 6 and S4: the joint models, pooled
# =============================================================================
MARKER <- c(platelets = "Platelets", creatinine = "Creatinine", pressor_dose = "Vasopressor dose", osi = "OSI",
            any_pressor = "Any vasopressor (sensitivity)")
bio_dir <- file.path(est_root, "biotrauma")
lc <- read_pooled(bio_dir, "pooled_biotrauma_level_contrast.csv")
lt <- read_pooled(bio_dir, "pooled_biotrauma_longitudinal_terms.csv")
mg <- read_pooled(bio_dir, "pooled_biotrauma_mean_gap.csv")   # the injury summary (from Dec 17 site runs)
panel_days <- function(p) suppressWarnings(as.numeric(gsub("[^0-9.]", "", as.character(p))))
# The two joint-model exposures (08_injury_joint_model.R), each shown per 10% smaller
# predicted lung, x100: log PBW/PFVC at a fixed PBW (twoterm_pfvc, pooled per 0.1 log
# MORE PBW/PFVC, so kept as it is) and log PFVC alone at the same VT/PBW (pfvc, pooled
# per 0.1 log MORE PFVC, so negated)
JM_EXPOSURE_ROWS <- tibble(form = c("twoterm_pfvc", "pfvc"),
                           unit = c("per 0.1 log PBW/PFVC", "per 0.1 log PFVC"),
                           sign = c(100, -100),
                           Exposure = c("PBW/PFVC at a fixed PBW", "PFVC alone (same VT/PBW, no PBW term)"))
jm_exposure_rows <- function(d) d %>% inner_join(JM_EXPOSURE_ROWS, by = c("form", "unit")) %>%
  mutate(est = sign * pooled, lo_ = pmin(sign * lo, sign * hi), hi_ = pmax(sign * lo, sign * hi),
         ce_est = sign * ce_pooled, ce_l = pmin(sign * ce_lo, sign * ce_hi), ce_h = pmax(sign * ce_lo, sign * ce_hi),
         Exposure = factor(Exposure, JM_EXPOSURE_ROWS$Exposure))
if (!is.null(lc) && nrow(lc)) {
  # the main model's daily panel (the longest), both exposure forms, harmonised units
  lc <- lc %>% mutate(arm_tag = coalesce(arm_tag, "")) %>%
    filter(model == "main", grid == "daily") %>% jm_exposure_rows() %>%
    filter(panel_days(panel_h) == max(panel_days(panel_h), na.rm = TRUE)) %>%
    mutate(day = horizon_h / 24, marker_lab = coalesce(MARKER[marker], marker),
           fit = if_else(arm_tag == "rrtcause_", "dialysis as a competing cause", "main"))
  # Table 6: the fit Figure 5 draws (creatinine with dialysis as a competing cause where
  # returned), the gap averaged over days 1 to 7 only, without the any-vasopressor
  # sensitivity, for each exposure. The difference on each day is in Table S4 (since
  # Dec 18; the time term is linear, so the mean carries what the days did).
  # the arms shown: severity only, then + age, + sex, + race one at a time, and + height
  # for PFVC alone (JM_ARM_LEVELS); the older unadjusted and adjusted arms are left out
  arm_rows <- function(d) d %>% filter(adjustment %in% JM_ARM_LEVELS) %>%
    mutate(adjustment = factor(adjustment, JM_ARM_LEVELS))
  if (!is.null(lc)) lc <- arm_rows(lc)
  if (!is.null(mg) && nrow(mg)) {
    mg <- mg %>% mutate(arm_tag = coalesce(arm_tag, "")) %>%
      filter(model == "main") %>% jm_exposure_rows() %>% arm_rows() %>%
      filter(panel_days(panel_h) == max(panel_days(panel_h), na.rm = TRUE)) %>%
      mutate(when = if ("from_day" %in% names(.)) paste0("Mean, days ", from_day, "-", to_day) else "Mean gap",
             marker_lab = coalesce(MARKER[marker], marker),
             fit = if_else(arm_tag == "rrtcause_", "dialysis as a competing cause", "main"))
  } else mg <- NULL
  primary_fit <- function(d) d %>% filter(marker != "any_pressor") %>% group_by(marker, Exposure) %>%
    filter(arm_tag == if (marker[1] == "creatinine" && any(arm_tag == "rrtcause_")) "rrtcause_" else "") %>% ungroup()
  if (!is.null(mg) && nrow(primary_fit(mg))) {
    t5 <- primary_fit(mg) %>% mutate(col = when) %>%
      mutate(cell = paste0(ci_text(est, lo_, hi_), if_else(is.na(k), "", paste0("; k = ", k))),
             marker = factor(marker, unique(c(names(MARKER), marker)))) %>%
      select(Exposure, marker, marker_lab, fit, adjustment, col, cell) %>%
      pivot_wider(names_from = col, values_from = cell) %>%
      arrange(Exposure, marker, adjustment) %>%
      transmute(Exposure = as.character(Exposure), Marker = marker_lab, Fit = fit,
                Adjustment = unname(JM_ARM_SHORT[as.character(adjustment)]), across(starts_with("Mean")))
    write_item(t5, "Table 6")
  } else note("Table 6", "no pooled joint-model mean gap (a site run before Dec 17 has no jm_mean_gap_ table: rerun 08 there)")
  s4 <- bind_rows(
    if (!is.null(mg)) mg %>% transmute(Family = "Mean gap (joint model)", Exposure, marker, Marker = marker_lab, Fit = fit,
                                       Adjustment = JM_ARM_SHORT[as.character(adjustment)], When = when, est, lo_, hi_, k, i2, ce_est, ce_l, ce_h),
    lc %>% transmute(Family = "Level contrast (joint model)", Exposure, marker, Marker = marker_lab, Fit = fit,
                     Adjustment = JM_ARM_SHORT[as.character(adjustment)],
                     When = paste("Day", day), est, lo_, hi_, k, i2, ce_est, ce_l, ce_h),
    if (!is.null(lt) && nrow(lt)) lt %>% mutate(arm_tag = coalesce(arm_tag, "")) %>%
      filter(model == "main") %>% jm_exposure_rows() %>% arm_rows() %>%
      transmute(Family = "Longitudinal lung-size term", Exposure, marker, Marker = coalesce(MARKER[marker], marker),
                Fit = if_else(arm_tag == "rrtcause_", "dialysis as a competing cause", "main"),
                Adjustment = JM_ARM_SHORT[as.character(adjustment)],
                When = if_else(grepl(":", term), "per day (lung size x day)", "at day 0 (lung size)"),
                est, lo_, hi_, k, i2, ce_est, ce_l, ce_h)) %>%
    mutate(marker = factor(marker, unique(c(names(MARKER), marker))), Family = factor(Family, unique(Family))) %>%
    mutate(Adjustment = factor(unname(Adjustment), unname(JM_ARM_SHORT[JM_ARM_LEVELS]))) %>%
    arrange(Exposure, Family, marker, Fit, Adjustment) %>%
    mutate(Exposure = as.character(Exposure), Family = as.character(Family), Adjustment = as.character(Adjustment)) %>%
    transmute(Exposure, Family, Marker, Fit, Adjustment, When,
              `Per 10% smaller predicted lung (0.1 log units) x100, pooled (95% CI)` = ci_text(est, lo_, hi_), Pooling = pooling_text(k), k, `I2` = i2_text(i2),
              `Sensitivity: common effect (95% CI)` = ci_if(k >= MIN_K_RANDOM, ce_est, ce_l, ce_h))
  write_item(s4, "Table S4")
} else for (id in c("Table 6", "Table S4")) note(id, "no pooled joint-model table (estimates/biotrauma/); run the biotrauma step")

# =============================================================================
# Table S2: lambda left after each adjustment; Table S3: E-values
# =============================================================================
idf <- read_sites("surrogate", "surrogate_identifiability_")
if (nrow(idf)) {
  s2 <- idf %>% filter(alt == "pfvc") %>%
    mutate(cell = paste0(num(sd_lambda, 3), " (", num(100 * share_lambda_left, 0), "%)"),
           adjustment = factor(adjustment, unique(c(ADJ_ORDER, adjustment)))) %>%
    select(adjustment, site, cell) %>% pivot_wider(names_from = site, values_from = cell) %>% arrange(adjustment) %>%
    transmute(Adjustment = if_else(adjustment == "none", "log PBW only", paste("log PBW and", adjustment)),
              across(any_of(SITE_LABELS)))
  write_item(s2, "Table S2")
} else note("Table S2", "no site returned surrogate/surrogate_identifiability_")
ev <- read_sites("cross_sectional", "evalues_")
if (nrow(ev)) {
  s3 <- ev %>% arrange(factor(site, SITE_LABELS)) %>%
    transmute(Site = site, across(any_of(c(Analysis = "analysis", Outcome = "outcome", Model = "model_spec", Fit = "model",
                                              Adjustment = "adjustment"))),
              Exposure = coalesce(term_label, term), `Exposure SD` = num(exposure_sd),
              `Per SD, age linear (95% CI)` = ci_text(est_linage, lo_linage, hi_linage),
              `Per SD, age spline (95% CI)` = ci_text(est_splineage, lo_splineage, hi_splineage),
              `E-value, point` = num(evalue_point), `E-value, CI` = num(evalue_ci))
  write_item(s3, "Table S3")
} else note("Table S3", "no site returned cross_sectional/evalues_")

# =============================================================================
# Tables S5 and S6: the injury slopes and the day-by-day changes, pooled
# =============================================================================
INJ_MARKER <- c(MARKER, pressor_any = "Any vasopressor (sensitivity)", aki = "AKI (log HR)")
inj_dir <- file.path(est_root, "injury")
sl <- read_pooled(inj_dir, "pooled_injury_slopes.csv")
slc <- read_pooled(inj_dir, "pooled_injury_slopes_control.csv")
if (!is.null(sl) && nrow(sl)) {
  # the ventilated cohort, its ICU-clock arm, the control arm, then the contrast
  arm_rank <- function(a) case_when(a == "ventilated" ~ 1, startsWith(a, "ventilated (") ~ 2,
                                    startsWith(a, "no-support") ~ 3, TRUE ~ 4)
  n_text <- function(n, masked) if_else(is.na(n), paste0("masked at ", masked, " site(s)"), as.character(n))
  s5 <- bind_rows(
    sl %>% transmute(marker, Arm = arm, adjustment, n_patients = n_text(n_total, n_sites_masked), scale, effect_01, lo_01, hi_01, k, i2),
    if (!is.null(slc) && nrow(slc)) slc %>% transmute(marker, Arm = paste0("Ventilated minus control (", window, ")"), adjustment,
                                                      n_patients = "", scale, effect_01, lo_01, hi_01, k, i2)) %>%
    mutate(marker = factor(marker, unique(c(names(INJ_MARKER), marker))), Arm = factor(Arm, unique(Arm[order(arm_rank(Arm), Arm)])),
           adjustment = factor(adjustment, unique(c(ADJ_ORDER, adjustment)))) %>%
    arrange(marker, Arm, adjustment) %>% mutate(Arm = as.character(Arm)) %>%
    transmute(Marker = coalesce(INJ_MARKER[as.character(marker)], as.character(marker)), Arm,
              Adjustment = as.character(adjustment), Scale = scale, `n (summed)` = n_patients,
              `Per 0.1 log units of lambda, pooled (95% CI)` = ci_text(effect_01, lo_01, hi_01, 4), Pooling = pooling_text(k), k, `I2` = i2_text(i2))
  if ("alt" %in% names(sl) && any(sl$alt != "pfvc")) message("Table S5: rows for sizes other than PFVC are kept, labelled by arm only")
  write_item(s5, "Table S5")
} else note("Table S5", "no pooled injury slopes (estimates/injury/); run the injury step")
lag <- read_pooled(inj_dir, "pooled_injury_lag.csv")
if (!is.null(lag) && nrow(lag)) {
  s6 <- lag %>% filter(alt == "pfvc") %>%
    mutate(marker = factor(marker, unique(c(names(INJ_MARKER), marker))),
           adjustment = factor(adjustment, unique(c(ADJ_ORDER, adjustment))),
           term = factor(term, unique(c("s", "lambda", "s:lambda", term)))) %>%
    arrange(marker, model, adjustment, lag, term) %>%
    transmute(Marker = coalesce(INJ_MARKER[as.character(marker)], as.character(marker)), Model = model,
              Adjustment = as.character(adjustment), `Lag (days)` = lag, Term = as.character(term), Units = units,
              `Pooled (95% CI)` = ci_text(pooled, lo, hi, 4), Pooling = pooling_text(k), k, `I2` = i2_text(i2))
  write_item(s6, "Table S6")
} else note("Table S6", "no pooled day-by-day table (estimates/injury/); run the injury step")

# =============================================================================
# Table S8: before and after intubation (script 09), with coverage
# =============================================================================
pp <- read_pooled(inj_dir, "pooled_prepost.csv")
ppc <- read_pooled(inj_dir, "pooled_prepost_coverage.csv")
if (!is.null(pp) && nrow(pp)) {
  tot <- function(n, masked) if_else(is.na(n), paste0("masked at ", masked, " site(s)"),
                                     paste0(n, if_else(masked > 0, paste0(" (", masked, " site(s) masked)"), "")))
  if (!"window" %in% names(pp)) pp$window <- "to_day7"
  if (!is.null(ppc) && !"window" %in% names(ppc)) ppc$window <- "to_day7"
  WIN_TEXT <- c(matched = "72 h each side (primary)", to_day7 = "72 h before, to day 7 after (sensitivity)")
  cov_cols <- if (!is.null(ppc) && nrow(ppc)) ppc %>%
    transmute(marker, window, `Ventilated patients` = n_ventilated_total, `With a period before intubation` = n_pre_total,
              `With both periods` = n_both_total,
              `Both, with a vasopressor before intubation` = if ("n_both_pre_nonzero_total" %in% names(ppc)) n_both_pre_nonzero_total else NA_real_) else
    tibble(marker = character(), window = character())
  PP_PERIODS <- c("before intubation", "on the ventilator", "change at intubation")
  s8 <- pp %>% mutate(marker = as.character(marker)) %>%
    left_join(cov_cols %>% mutate(marker = as.character(marker)), by = c("marker", "window")) %>%
    mutate(marker = factor(marker, unique(c(names(INJ_MARKER), marker))),
           window = factor(window, names(WIN_TEXT)),
           form = factor(form, c("twoterm_pfvc", "pfvc")), period = factor(period, PP_PERIODS),
           adjustment = factor(adjustment, unique(c(JM_ARM_LEVELS, adjustment)))) %>%
    arrange(window, marker, form, adjustment, period) %>%
    transmute(Window = unname(WIN_TEXT[as.character(window)]),
              Marker = coalesce(INJ_MARKER[as.character(marker)], as.character(marker)), Exposure = exposure,
              Adjustment = coalesce(unname(JM_ARM_SHORT[as.character(adjustment)]), as.character(adjustment)),
              Period = as.character(period),
              `Per 10% smaller predicted lung (0.1 log units) x100, toward injury, pooled (95% CI)` =
                ci_text(100 * effect_01, 100 * lo_01, 100 * hi_01, 2), Pooling = pooling_text(k),
              `Smallest effect it could find (80% power), x100` = num(100 * mde80_01, 2),
              k, `I2` = i2_text(i2), `Patients in the model (summed)` = tot(n_total, n_sites_masked),
              across(any_of(c("Ventilated patients", "With a period before intubation", "With both periods",
                              "Both, with a vasopressor before intubation"))))
  write_item(s8, "Table S8")
} else note("Table S8", "no pooled before-and-after-intubation table (estimates/injury/pooled_prepost.csv); run 09 at the sites, then the injury step")

# =============================================================================
# Table S9: the day-by-day gap around intubation, and the comparison event (script 09)
# =============================================================================
ppf <- read_pooled(inj_dir, "pooled_prepost_profile.csv"); ppd <- read_pooled(inj_dir, "pooled_prepost_comparison.csv")
if (!is.null(ppf) && nrow(ppf)) {
  s9_row <- function(d) d %>% mutate(marker = factor(marker, unique(c(names(INJ_MARKER), marker))), form = factor(form, c("twoterm_pfvc", "pfvc")),
                                     adjustment = factor(adjustment, unique(c(JM_ARM_LEVELS, adjustment)))) %>%
    transmute(marker, form, adjustment, part, ord, Marker = coalesce(INJ_MARKER[as.character(marker)], as.character(marker)), Exposure = exposure,
              Adjustment = coalesce(unname(JM_ARM_SHORT[as.character(adjustment)]), as.character(adjustment)), Analysis = part, Estimate = what,
              `Per 10% smaller predicted lung x100, toward injury, pooled (95% CI)` = ci_text(100 * effect_01, 100 * lo_01, 100 * hi_01, 2),
              Pooling = pooling_text(k), k, `I2` = i2_text(i2), `Smallest effect it could find (80% power), x100` = num(100 * mde80_01, 2),
              `Ventilated patients (summed)` = nv, `Never-intubated patients (summed)` = nc, `Test that the days before are flat, p by site` = pre)
  n_or_masked <- function(n) if_else(is.na(n), "masked", as.character(n))
  s9 <- bind_rows(
    ppf %>% mutate(part = "Gap against the last 24 h before intubation", ord = coalesce(as.numeric(day), 99),
                   what = if_else(is.na(day), "mean, days 0 to 6", paste("day", day)), nv = n_or_masked(n_total), nc = "", pre = p_pretrend_by_site) %>% s9_row(),
    if (!is.null(ppd) && nrow(ppd)) ppd %>% mutate(part = if_else(grepl("mean gap", quantity), "Gap after the event, days 0 to 6 (S/F-adjusted)", "Slope per day (S/F-adjusted)"),
                   ord = 0, what = quantity, nv = n_or_masked(n_ventilated_total), nc = n_or_masked(n_comparison_total), pre = "") %>% s9_row()) %>%
    arrange(marker, form, adjustment, factor(part, unique(part)), ord) %>% select(-marker, -form, -adjustment, -part, -ord)
  write_item(s9, "Table S9")
} else note("Table S9", "no pooled day-by-day table (estimates/injury/pooled_prepost_profile.csv); run 09 at the sites, then the injury step")

# =============================================================================
# Table 5: the lead injury result, the gap after intubation minus the gap after HFNC or NIV
# =============================================================================
if (!is.null(ppd) && nrow(ppd)) {
  p_text <- function(p) case_when(is.na(p) ~ "", p < 0.001 ~ "<0.001", TRUE ~ formatC(p, format = "f", digits = 3))
  key <- c("marker", "form", "exposure", "adjustment")
  gap <- function(q) ppd %>% filter(quantity == q) %>% mutate(ci = ci_text(100 * effect_01, 100 * lo_01, 100 * hi_01, 2))
  by_site <- read_sites("surrogate", "prepost_comparison_") %>% filter(quantity == "difference in mean gaps") %>%
    mutate(cell = ci_text(10 * estimate, 10 * (estimate - 1.96 * se), 10 * (estimate + 1.96 * se), 2)) %>%
    select(all_of(key), site, cell) %>% pivot_wider(names_from = site, values_from = cell, names_glue = "Difference, {site}")
  # every row a dataset returned, so a model that could not be fitted reads "not estimable"
  t5 <- by_site %>% select(all_of(key)) %>% distinct() %>%
    left_join(gap("difference in mean gaps"), by = key) %>%
    left_join(gap("mean gap after intubation") %>% select(all_of(key), after = ci), by = key) %>%
    left_join(gap("mean gap after HFNC or NIV") %>% select(all_of(key), event = ci), by = key) %>%
    left_join(by_site, by = key) %>%
    # the lead test: PBW/PFVC at a fixed PBW, S/F only, the two primary markers
    mutate(lead = form == "twoterm_pfvc" & adjustment == "severity" & marker %in% PRIMARY_MARKERS,
           p_holm = replace(rep(NA_real_, n()), lead, holm_primary(marker[lead], p[lead]))) %>%
    mutate(marker = factor(marker, unique(c(names(INJ_MARKER), marker))), form = factor(form, c("twoterm_pfvc", "pfvc")),
           adjustment = factor(adjustment, unique(c(JM_ARM_LEVELS, adjustment)))) %>%
    arrange(form, marker, adjustment) %>%
    transmute(Exposure = exposure, Marker = coalesce(INJ_MARKER[as.character(marker)], as.character(marker)),
              Adjustment = c(severity = "S/F only", severity_age = "S/F + age", severity_sex = "S/F + sex", severity_race = "S/F + race",
                             severity_height = "S/F + height")[as.character(adjustment)],
              `After intubation, pooled (95% CI)` = coalesce(after, "not estimable"),
              `After HFNC or NIV, pooled (95% CI)` = coalesce(event, "not estimable"),
              across(any_of(paste0("Difference, ", SITE_LABELS))), `Difference, pooled (95% CI)` = coalesce(ci, "not estimable"),
              `p, two-sided` = p_text(p), `p, Holm-corrected (two primary markers)` = p_text(p_holm), Pooling = pooling_text(k), k, `I2` = i2_text(i2),
              `Smallest difference it could find (80% power)` = num(100 * mde80_01, 2),
              `Ventilated patients (summed)` = if_else(is.na(k), "", if_else(is.na(n_ventilated_total), "masked", as.character(n_ventilated_total))),
              `Never-intubated patients (summed)` = if_else(is.na(k), "", if_else(is.na(n_comparison_total), "masked", as.character(n_comparison_total))))
  write_item(t5, "Table 5")
} else note("Table 5", "no pooled comparison (estimates/injury/pooled_prepost_comparison.csv); run 09 at the sites, then the injury step")

# =============================================================================
# Table S10 and Figure S5: the before/after comparison at each site (script 09)
# =============================================================================
# The gap after intubation, the gap after HFNC or NIV and their difference, for each
# site and pooled, every marker, exposure and adjustment (Table 5 shows each site's
# difference only). Figure S5's last pages: the day-by-day gaps by site, S/F only and + age.
cmp_site <- read_sites("surrogate", "prepost_comparison_")
if (nrow(cmp_site) && !is.null(ppd) && nrow(ppd)) {
  Q10 <- c("mean gap after intubation" = "After intubation", "mean gap after HFNC or NIV" = "After HFNC or NIV (never intubated)",
           "difference in mean gaps" = "Difference")
  ADJ10 <- c(severity = "S/F only", severity_age = "S/F + age", severity_sex = "S/F + sex", severity_race = "S/F + race", severity_height = "S/F + height")
  site_rows <- cmp_site %>% filter(quantity %in% names(Q10)) %>%
    transmute(marker, form, exposure, adjustment, quantity, site, est = 10 * estimate, lo = 10 * (estimate - 1.96 * se), hi = 10 * (estimate + 1.96 * se),
              n_v = as.character(n_ventilated), n_c = as.character(n_comparison), k = NA_real_, i2 = NA_real_)
  pool_rows <- ppd %>% filter(quantity %in% names(Q10)) %>%
    transmute(marker, form, exposure, adjustment, quantity, site = SITE_FOREST_POOLED, est = 100 * effect_01, lo = 100 * lo_01, hi = 100 * hi_01,
              n_v = if_else(is.na(n_ventilated_total), "masked", as.character(n_ventilated_total)),
              n_c = if_else(is.na(n_comparison_total), "masked", as.character(n_comparison_total)), k, i2)
  site_levels <- sort(unique(site_rows$site))
  s10 <- bind_rows(site_rows, pool_rows) %>%
    mutate(marker = factor(marker, unique(c(names(INJ_MARKER), marker))), form = factor(form, c("twoterm_pfvc", "pfvc")),
           adjustment = factor(adjustment, unique(c(names(ADJ10), adjustment))), quantity = factor(quantity, names(Q10)),
           site = factor(site, c(site_levels, SITE_FOREST_POOLED)))
  write_item(s10 %>% arrange(form, marker, adjustment, quantity, site) %>%
    transmute(Exposure = exposure, Marker = coalesce(INJ_MARKER[as.character(marker)], as.character(marker)),
              Adjustment = coalesce(ADJ10[as.character(adjustment)], as.character(adjustment)), Estimate = Q10[as.character(quantity)],
              Dataset = as.character(site), `Per 10% smaller predicted lung x100, toward injury (95% CI)` = ci_text(est, lo, hi, 2),
              Pooling = if_else(site == SITE_FOREST_POOLED, pooling_text(k), ""), `I2` = i2_text(i2),
              `Ventilated patients` = n_v, `Never-intubated patients` = n_c), "Table S10")
  fcols <- site_forest_colours(site_levels)
  d <- s10 %>% filter(is.finite(est)) %>%
    mutate(row = factor(paste(Q10[as.character(quantity)], site, sep = " | "),
                        rev(as.vector(outer(Q10, c(site_levels, SITE_FOREST_POOLED), paste, sep = " | ")))),
           panel = factor(coalesce(ADJ10[as.character(adjustment)], as.character(adjustment)), unique(c(ADJ10, as.character(adjustment)))))
  FORM10 <- c(twoterm_pfvc = "PBW/PFVC at a fixed PBW", pfvc = "PFVC alone")
  combos <- d %>% distinct(marker, form) %>% arrange(form, marker)
  pages <- lapply(seq_len(nrow(combos)), function(i) {
    mk <- as.character(combos$marker[i]); fm <- as.character(combos$form[i])
    dm <- d %>% filter(marker == mk, form == fm) %>% droplevels()
    ggplot(dm, aes(est, row, colour = as.character(site), shape = site == SITE_FOREST_POOLED)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y", linewidth = 0.5) + geom_point(size = 2.2) +
      scale_colour_manual(values = fcols, guide = "none") + scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
      facet_wrap(~ panel, ncol = 3, scales = "free_x") +
      labs(title = paste0(coalesce(INJ_MARKER[mk], mk), ", ", FORM10[[fm]], ": the gap after intubation and after HFNC or NIV, at each site"),
           subtitle = "mean gap over days 0 to 6 against the last 24 h before the event, % toward injury per 10% smaller predicted lung, 95% CI\ncolour: each dataset; black diamond: pooled",
           x = "% toward injury per 10% smaller predicted lung", y = NULL) + site_forest_theme(9) + theme(plot.margin = margin(8, 8, 8, 14))
  })
  # Day-by-day pages, by site: the ventilated (index SOFA and S/F, as the profile of 09),
  # S/F only and + age; then both groups of the comparison (S/F as the only severity
  # term, since the never intubated have no SOFA), when the sites returned them. Each
  # marker keeps one y scale on every day page. Under the points, the patients with a
  # value that day, by site (masked as returned; sites run before Dec 28 give none).
  day_rows <- function(d, adj) d %>% filter(summary == "day", adjustment == adj, is.finite(estimate), is.finite(se)) %>%
    transmute(marker, form, site, day = as.numeric(day), est = 10 * estimate, lo = 10 * (estimate - 1.96 * se), hi = 10 * (estimate + 1.96 * se),
              n = if ("n_patients_day" %in% names(d)) as.character(n_patients_day) else NA_character_)
  prof_site <- read_sites("surrogate", "prepost_profile_")
  grp_site <- read_sites("surrogate", "prepost_profile_groups_")
  day_sets <- list()
  ADJ_DAY <- c(severity = "S/F only", severity_age = "S/F + age")
  if (nrow(prof_site)) for (a in names(ADJ_DAY))
    day_sets[[paste("vent", a)]] <- list(d = day_rows(prof_site, a), title = paste0("The lung-size gap in the ventilated, day by day, at each site: ", c(severity = "SOFA and S/F", severity_age = "SOFA and S/F + age")[[a]]),
      sub = paste0("adjusted for SOFA and S/F at intubation", if (a == "severity_age") " and age (4-df spline)" else "",
                   ", each with its own term on every day\n% toward injury per 10% smaller predicted lung against the last 24 h before intubation (day -1), 95% CI"),
      x = "Day from intubation")
  if (nrow(grp_site)) for (a in names(ADJ_DAY)) {
    g <- grp_site %>% filter(group == "HFNC or NIV (never intubated)")
    if (nrow(g)) day_sets[[paste("ctrl", a)]] <- list(d = day_rows(g, a), title = paste0("The lung-size gap in the never intubated, day by day, at each site: ", ADJ_DAY[[a]]),
      sub = paste0("adjusted for S/F at the start of HFNC or NIV", if (a == "severity_age") " and age (4-df spline)" else "",
                   ", each with its own term on every day\n% toward injury per 10% smaller predicted lung against the last 24 h before HFNC or NIV (day -1), 95% CI"),
      x = "Day from the start of HFNC or NIV")
  }
  day_sets <- Filter(function(x) nrow(x$d) > 0, day_sets)
  if (length(day_sets)) {
    # one y scale per marker for the two pages of a group (S/F only and + age)
    all_d <- bind_rows(lapply(names(day_sets), function(k) day_sets[[k]]$d %>% mutate(set = sub(" .*", "", k))))
    lims <- all_d %>% group_by(set, marker) %>% summarise(ylo = min(c(lo, 0), na.rm = TRUE), yhi = max(c(hi, 0), na.rm = TRUE), .groups = "drop") %>%
      mutate(gap = 0.07 * (yhi - ylo))
    n_sites <- length(site_levels)
    LAB_FORM <- c(twoterm_pfvc = "PBW/PFVC at a fixed PBW", pfvc = "PFVC alone")
    for (k in names(day_sets)) {
      ds <- day_sets[[k]]; dd <- ds$d; lim_k <- lims %>% filter(set == sub(" .*", "", k)) %>% select(-set)
      dd <- bind_rows(dd, dd %>% distinct(marker, form, site) %>% mutate(day = -1, est = 0, lo = NA_real_, hi = NA_real_, n = NA_character_)) %>%
        left_join(lim_k, by = "marker")
      cnt <- dd %>% filter(!is.na(n), nzchar(n), n != "NA") %>%
        mutate(y = ylo - gap * (1.2 + match(site, site_levels) - 1))
      frame <- lim_k %>% tidyr::crossing(form = unique(dd$form)) %>%
        transmute(marker, form, y1 = ylo - gap * (n_sites + 0.8), y2 = yhi) %>% tidyr::pivot_longer(c(y1, y2), values_to = "y")
      lab <- function(z) z %>% mutate(marker = coalesce(INJ_MARKER[marker], marker), form = factor(LAB_FORM[form], LAB_FORM))
      dd <- lab(dd); cnt <- lab(cnt); frame <- lab(frame)
      pg <- ggplot(dd, aes(day, est, colour = site)) +
        geom_blank(data = frame, aes(x = 0, y = y), inherit.aes = FALSE) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") + geom_vline(xintercept = -0.5, colour = "grey70") +
        geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, position = position_dodge(0.4), na.rm = TRUE) +
        geom_point(position = position_dodge(0.4), size = 1.8) +
        scale_colour_manual(values = fcols, name = NULL) +
        facet_grid(marker ~ form, scales = "free_y") + scale_x_continuous(breaks = -3:6) +
        labs(title = ds$title, subtitle = paste0(ds$sub, if (nrow(cnt)) "\nnumbers under the points: patients with a value that day, by site (colour)" else ""),
             x = ds$x, y = "% toward injury per 10% smaller predicted lung") +
        site_forest_theme(9) + theme(legend.position = "bottom", plot.margin = margin(8, 8, 8, 14))
      if (nrow(cnt)) pg <- pg + geom_text(data = cnt, aes(day, y, label = n, colour = site), size = 2.3, show.legend = FALSE)
      pages[[k]] <- pg
    }
  }
  pdf(ms_path(out_dir, "Figure S5"), width = 11, height = 8.5); for (pg in pages) print(pg); invisible(dev.off())
  note("Figure S5", paste0("made: ", length(pages), " page(s)"))
} else {
  note("Table S10", "no prepost_comparison_<site>.csv tables; run 09 at the sites")
  note("Figure S5", "no prepost_comparison_<site>.csv tables; run 09 at the sites")
}

# =============================================================================
# The figures the other steps draw, and INDEX.md
# =============================================================================
for (id in MANUSCRIPT_ITEMS$id[grepl("\\.pdf$", MANUSCRIPT_ITEMS$file)]) {
  if (!is.null(made[[id]])) next
  made[[id]] <- if (file.exists(ms_path(out_dir, id))) "made" else "not made by this run (see the step's messages above)"
}
for (id in MANUSCRIPT_ITEMS$id) if (is.null(made[[id]])) made[[id]] <- "not made"

stale <- RETIRED_POOLED_FILES[file.exists(file.path(out_dir, RETIRED_POOLED_FILES))]
stray <- setdiff(list.files(out_dir), c(basename(MANUSCRIPT_ITEMS$file), "INDEX.md", ESTIMATES_FOLDER, "surrogate", stale))

item_md <- function(section) {
  it <- MANUSCRIPT_ITEMS %>% filter(section == !!section)
  unlist(pmap(it, function(id, section, file, made_by, title, legend) c(
    paste0("**", id, ". ", title, ".** ", legend),
    "",
    paste0("- File: `", file, "`", if (made[[id]] != "made") paste0(" (", made[[id]], ")") else ""),
    paste0("- Made by: `code/", made_by, "`"),
    "")))
}
index <- c(
  "# Pooled manuscript set",
  "",
  paste0("Pooled across ", length(SITE_LABELS), " site(s): ", paste(SITE_LABELS, collapse = ", "),
         " (anonymised; Site A has the largest cohort). Written by `code/pooling/run_pooling.R` on ",
         format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "."),
  "",
  paste("Every table follows the one masking rule (`code/lib/masking.R`): a count from 1 to 9 reads \"<10\".",
        "Names, titles and legends live in `code/lib/manuscript_items.R`; renumber there.",
        "The pooled estimates behind the items, every site's estimate beside each pool, are in `estimates/`;",
        "the surrogate pool and its review report are in `surrogate/`."),
  "",
  "## Main", "", item_md("Main"),
  "## Supplement", "", item_md("Supplement"),
  if (length(stale)) c("## Files from earlier runs to delete by hand", "",
                       "No pooling step writes these now; their contents moved to the numbered items or `estimates/`.", "",
                       paste0("- `", stale, if_else(dir.exists(file.path(out_dir, stale)), "/` (folder)", "`")), "") else NULL,
  if (length(stray)) c("## Other files here", "", "Not written by the pooling; left as they are.", "",
                       paste0("- `", stray, "`"), "") else NULL)
# written as UTF-8 bytes, so the "\u2265" signs survive whatever the session's locale
writeBin(charToRaw(enc2utf8(paste0(paste(index, collapse = "\n"), "\n"))), file.path(out_dir, "INDEX.md"))
if (length(stale)) message("Files from earlier pooling runs, no longer written (delete by hand):\n  ",
                           paste(file.path(out_dir, stale), collapse = "\n  "))
message("manuscript_set complete: ", sum(unlist(made) == "made"), " of ", nrow(MANUSCRIPT_ITEMS), " items -> ",
        file.path(out_dir, "INDEX.md"))
