# =============================================================================
# Pool the injury slopes (06) and the day-by-day changes (07) across sites
# =============================================================================
# Reads each site's surrogate/ tables (masked for export: counts under the cell size
# read "<10"; pooling never needs a count, so counts are read as text and only
# summed where every site released one):
#   injury_quick_<site>.csv   06_injury_slopes.R: gamma = -b2 per marker, arm, size and
#                             adjustment, toward injury, with its cluster-robust SE
#   injury_lag_<site>.csv     07_injury_lag.R: every model, term, lag, size and
#                             adjustment, already per 0.1 log units and toward injury
# and pools each estimate across sites:
#   common effect     inverse variance (primary; with few sites tau^2 is barely estimable)
#   random effects    REML with the Knapp-Hartung adjustment, from k = 3 (sensitivity)
# with Q, I^2 and tau^2 as descriptions, and the per-site estimates beside each pool.
# Rows are pooled only within one marker, arm, size, adjustment and scale (06) or one
# marker, size, lag, model, adjustment, term and units (07), so two scales never mix.
#
# The control contrast: 06 fits the ventilated ICU-day-0 patients and the hypoxemic,
# never-intubated controls on one clock (ICU admission) as two arms of different
# patients. Each site's ventilated-minus-control difference in gamma (SE from the two
# arms' SEs, the arms being independent) is pooled as well, per control index window.
#
# Sites are anonymised as they are read ("Site A" = the largest cohort, from each
# site's attrition log, utils/site_anonymization.R), and the script stops if a real
# site name reaches a pooled table.
#
# Output (<root>/All sites/estimates/injury/, formatted as Tables S5 and S6 by manuscript_set.R):
#   pooled_injury_slopes.csv            06 per arm
#   pooled_injury_slopes_control.csv    06 ventilated minus control, ICU clock
#   pooled_injury_lag.csv               07
#   pooled_prepost.csv                  09, before and after intubation, per period
#   pooled_prepost_coverage.csv         09's coverage, summed over sites (and by site)
# and <root>/All sites/Figure_S3_injury_slopes.pdf, the forest of the unadjusted 06
# slopes and contrasts, and Figure_S4_slopes_before_and_after_intubation.pdf (09; one
# page per exposure) (lib/manuscript_items.R names them).
#
# Usage: uvr run code/pooling/run_pooling.R runs this with the other pooling steps. Alone:
#        PBWPFVC_RESULTS_ROOT=/path/to/results uvr run code/pooling/pooled_injury.R
# =============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(here); library(metafor) })

source(here("code", "lib", "pooling_sites.R"))
root <- pooling_results_root()
if (!dir.exists(root)) stop("results root not found: ", root)
sites <- pooling_report_sites(pooling_sites(root, "attrition", pooling_env_list("PBWPFVC_POOL_SITES")), "pooled_injury")$folder
if (!length(sites)) stop("pooled_injury: no site folder under ", root, " holds cross_sectional/attrition_log_<site>.csv")
source(file.path("code", "lib", "manuscript_items.R"))
source(here("code", "lib", "site_forest.R"))
fig_dir <- file.path(root, POOLED_FOLDER); dir.create(fig_dir, showWarnings = FALSE)
out_dir <- estimates_dir(fig_dir, "injury")   # the pooled tables; the figure is Figure S3
source(here("utils", "site_anonymization.R"))
alias_tbl <- build_site_aliases(file.path(root, sites))
print_site_alias_key(alias_tbl)
anon <- function(x) anonymize_site(x, alias_tbl$aliases)
REAL_SITE_NAMES <- unique(c(alias_tbl$table$site, alias_tbl$table$folder))

# one table family from every site's surrogate/ folder, counts as text; a site
# without the table is named, not an error
read_site_table <- function(prefix) {
  got <- map(sites, function(s) {
    site_name <- alias_tbl$table$site[alias_tbl$table$folder == s]
    f <- file.path(root, s, "surrogate", paste0(prefix, site_name, ".csv"))
    if (!file.exists(f)) return(NULL)
    hdr <- names(read_csv(f, n_max = 0, show_col_types = FALSE))
    as_text <- grep("^n(_|$)", hdr, value = TRUE)   # every count column, masked or not
    read_csv(f, show_col_types = FALSE, guess_max = 1e5,
             col_types = do.call(cols, c(setNames(as.list(rep("c", length(as_text))), as_text),
                                         list(.default = col_guess())))) %>%
      mutate(site = anon(s))
  })
  missing <- sites[map_lgl(got, is.null)]
  if (length(missing)) message("  ", prefix, "<site>.csv not returned by: ", paste(anon(missing), collapse = ", "))
  bind_rows(got)
}

# Pool one estimate/SE set into one row (as pooled_biotrauma.R's pool_one)
pool_one <- function(d) {
  d <- d %>% filter(is.finite(estimate), is.finite(se), se > 0)
  k <- nrow(d)
  if (k == 0) return(tibble())
  site_cols <- tibble(sites = paste(d$site, collapse = ";"), site_estimates = paste(signif(d$estimate, 4), collapse = ";"))
  if (k == 1) return(bind_cols(tibble(k = 1L, method = "single site", pooled = d$estimate, se = d$se,
                                      lo = d$estimate - 1.96 * d$se, hi = d$estimate + 1.96 * d$se,
                                      q_p = NA_real_, i2 = NA_real_, tau2 = NA_real_,
                                      re_pooled = NA_real_, re_lo = NA_real_, re_hi = NA_real_, re_status = "k < 3"), site_cols))
  fe <- rma(yi = d$estimate, sei = d$se, method = "FE")
  re <- tryCatch(rma(yi = d$estimate, sei = d$se, method = "REML", test = "knha"), error = function(e) conditionMessage(e))
  re_ok <- inherits(re, "rma")
  bind_cols(tibble(k = k, method = "common effect", pooled = as.numeric(fe$b), se = fe$se, lo = fe$ci.lb, hi = fe$ci.ub,
                   q_p = fe$QEp, i2 = if (re_ok) re$I2 else NA_real_, tau2 = if (re_ok) re$tau2 else NA_real_,
                   re_pooled = if (re_ok && k >= 3) as.numeric(re$b) else NA_real_,
                   re_lo = if (re_ok && k >= 3) re$ci.lb else NA_real_, re_hi = if (re_ok && k >= 3) re$ci.ub else NA_real_,
                   re_status = if (!re_ok) paste("random-effects fit failed:", re) else if (k < 3) "k < 3" else "REML, Knapp-Hartung"),
            site_cols)
}
pool_by <- function(d, ...) d %>% group_by(...) %>% group_modify(~ pool_one(.x)) %>% ungroup()
# the total of a count column across the sites that released it, and how many masked it
count_total <- function(x) { v <- masked_count(x); if (any(is.na(v) & !is.na(x))) NA_real_ else sum(v, na.rm = TRUE) }
count_masked <- function(x) sum(is.na(masked_count(x)) & !is.na(x))
check_no_real_names <- function(d, what) {
  hit <- intersect(unlist(lapply(d, function(col) if (is.character(col)) unique(unlist(strsplit(col, ";"))) else NULL)), REAL_SITE_NAMES)
  if (length(hit)) stop(what, ": a real site name reached the pooled table (", paste(hit, collapse = ", "), ")")
  d
}
write_pooled <- function(d, name) {
  check_no_real_names(d, name)
  write_csv(d, file.path(out_dir, paste0(name, ".csv")))
  message(name, ": ", nrow(d), " pooled rows")
}

# --- 06: the slopes per arm, and the ventilated-minus-control contrast ----------------
slopes <- read_site_table("injury_quick_")
if (nrow(slopes)) {
  slopes <- slopes %>% mutate(estimate = gamma, se = se_gamma)
  counts <- slopes %>% group_by(marker, arm, alt, adjustment, scale) %>%
    summarise(n_total = count_total(n), n_sites_masked = count_masked(n), .groups = "drop")
  pooled_slopes <- pool_by(slopes, marker, arm, alt, adjustment, scale) %>%
    left_join(counts, by = c("marker", "arm", "alt", "adjustment", "scale")) %>%
    mutate(effect_01 = 0.1 * pooled, lo_01 = 0.1 * lo, hi_01 = 0.1 * hi,
           unit = "per 0.1 log units of lambda = log(PBW / size) at a fixed PBW, toward injury")
  write_pooled(pooled_slopes, "pooled_injury_slopes")

  # each site's difference between its two ICU-clock arms, per control index window
  icu <- slopes %>% filter(grepl("ICU clock", arm)) %>%
    mutate(window = str_match(arm, "\\((ICU clock[^)]*)\\)")[, 2],
           side = if_else(startsWith(arm, "ventilated"), "vent", "ctrl"))
  contrast <- icu %>% select(site, marker, alt, adjustment, scale, window, side, estimate, se) %>%
    pivot_wider(names_from = side, values_from = c(estimate, se)) %>%
    filter(is.finite(estimate_vent), is.finite(estimate_ctrl)) %>%
    transmute(site, marker, alt, adjustment, scale, window,
              estimate = estimate_vent - estimate_ctrl, se = sqrt(se_vent^2 + se_ctrl^2))
  if (nrow(contrast)) {
    pooled_contrast <- pool_by(contrast, marker, alt, adjustment, scale, window) %>%
      mutate(effect_01 = 0.1 * pooled, lo_01 = 0.1 * lo, hi_01 = 0.1 * hi,
             unit = "ventilated minus no-support control, per 0.1 log units of lambda, toward injury")
    write_pooled(pooled_contrast, "pooled_injury_slopes_control")
  } else pooled_contrast <- NULL

  # the forest: unadjusted, PFVC, the ventilated cohort and each ICU-clock contrast
  LABELS <- c(platelets = "Platelets", creatinine = "Creatinine", pressor_dose = "Vasopressor dose",
              pressor_any = "Any vasopressor\n(sensitivity)", osi = "OSI", aki = "AKI (log HR)",
              co2 = "CO2 clearance", compliance = "Compliance")
  site_rows <- bind_rows(
    slopes %>% filter(arm == "ventilated") %>% transmute(marker, alt, adjustment, column = "Ventilated cohort", site, estimate, se),
    contrast %>% transmute(marker, alt, adjustment, column = paste0("Ventilated minus control\n(", window, ")"), site, estimate, se))
  pool_rows <- bind_rows(
    pooled_slopes %>% filter(arm == "ventilated") %>% transmute(marker, alt, adjustment, column = "Ventilated cohort", site = "Pooled (CE)", estimate = pooled, se),
    if (!is.null(pooled_contrast)) pooled_contrast %>% transmute(marker, alt, adjustment, column = paste0("Ventilated minus control\n(", window, ")"),
                                                                  site = "Pooled (CE)", estimate = pooled, se))
  fd <- bind_rows(site_rows, pool_rows) %>%
    filter(alt == "pfvc", adjustment == "none", marker %in% names(LABELS), is.finite(estimate), is.finite(se)) %>%
    mutate(across(c(estimate, se), ~ .x * 0.1), lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
           marker = droplevels(factor(LABELS[marker], levels = LABELS)),
           site = if_else(site == "Pooled (CE)", SITE_FOREST_POOLED, site))
  forest_sites <- sort(setdiff(unique(fd$site), SITE_FOREST_POOLED))
  if (nrow(fd)) {
    p <- ggplot(site_forest_prepare(fd, forest_sites), aes(estimate, site, colour = site)) +
      site_forest_layers(forest_sites) +
      # each marker sits on its own scale, so a wide marker doesn't flatten the others
      facet_wrap(vars(marker, column), ncol = n_distinct(fd$column), scales = "free_x",
                 labeller = labeller(.multi_line = FALSE)) +
      labs(title = "Injury slopes by PBW's error against predicted FVC, pooled (unadjusted)",
           subtitle = paste0("change in the daily slope per 0.1 log units of lambda = log(PBW / PFVC) at a fixed PBW, toward injury, 95% CI\n",
                             "log markers and vasopressor dose: log units per day; any vasopressor: probability per day; AKI: log hazard ratio"),
           x = NULL, y = NULL) +
      site_forest_theme(10)
    ggsave(ms_path(fig_dir, "Figure S3"), p, width = 4 + 3.2 * n_distinct(fd$column),
           height = 1.4 + (0.25 * (length(forest_sites) + 1) + 0.9) * n_distinct(fd$marker), limitsize = FALSE)
  }
}

# --- 07: every model, term and lag -------------------------------------------------
lag_tbl <- read_site_table("injury_lag_")
if (nrow(lag_tbl)) {
  lag_tbl <- lag_tbl %>% mutate(estimate = est)
  counts <- lag_tbl %>% group_by(marker, alt, lag, model, adjustment, term, units) %>%
    summarise(n_total = count_total(n), n_patients_total = count_total(n_patients),
              n_sites_masked = count_masked(n_patients), .groups = "drop")
  pooled_lag <- pool_by(lag_tbl, marker, alt, lag, model, adjustment, term, units) %>%
    left_join(counts, by = c("marker", "alt", "lag", "model", "adjustment", "term", "units"))
  write_pooled(pooled_lag, "pooled_injury_lag")
}
# --- 09: before and after intubation (the within-patient negative control) ----------
# Two windows after intubation: matched (72 h, the primary) and to_day7 (sensitivity).
# A site run before the windows were added returned only the day-7 window, unlabelled.
PP_WINDOW_LABELS <- c(matched = "72 h before and 72 h after intubation (primary)",
                      to_day7 = "72 h before intubation, to day 7 after (sensitivity)")
with_window <- function(d) {
  if (!nrow(d)) return(d)
  if (!"window" %in% names(d)) d$window <- NA_character_
  d %>% mutate(window = coalesce(window, "to_day7"), window_label = unname(PP_WINDOW_LABELS[window]))
}
pp <- with_window(read_site_table("prepost_"))
cov_tbl <- with_window(read_site_table("prepost_coverage_"))
if (nrow(cov_tbl)) {
  cov_cols <- intersect(c("n_ventilated", "n_pre", "n_on", "n_both", "n_both_pre_nonzero"), names(cov_tbl))
  cov_tbl <- cov_tbl %>% mutate(across(all_of(cov_cols), as.character))
  pooled_cov <- cov_tbl %>% group_by(marker, window, window_label) %>%
    summarise(k_sites = n_distinct(site), across(all_of(cov_cols), ~ if (all(is.na(.x))) NA_real_ else count_total(.x), .names = "{.col}_total"),
              n_sites_masked = count_masked(n_both), .groups = "drop")
  write_pooled(pooled_cov, "pooled_prepost_coverage")
  # each site's own counts, for judging coverage site by site (already masked)
  write_pooled(cov_tbl %>% select(site, marker, window, window_label, all_of(cov_cols), any_of(c("pre_days", "on_days"))),
               "prepost_coverage_by_site")
}
if (nrow(pp)) {
  PP_PERIODS <- c("before intubation", "on the ventilator", "change at intubation")
  keys <- c("marker", "window", "window_label", "form", "exposure", "adjustment", "period")
  counts <- pp %>% group_by(across(all_of(keys))) %>%
    summarise(n_total = count_total(n_patients), n_sites_masked = count_masked(n_patients), .groups = "drop")
  pooled_pp <- pool_by(pp, across(all_of(keys))) %>%
    left_join(counts, by = keys) %>%
    mutate(effect_01 = 0.1 * pooled, lo_01 = 0.1 * lo, hi_01 = 0.1 * hi,
           unit = "per 0.1 log units of a smaller predicted lung, toward injury")
  write_pooled(pooled_pp, "pooled_prepost")

  # Figure S4: one page per exposure; markers by adjustment, the three periods in each,
  # the primary window in black and the day-7 sensitivity window in grey beside it
  PP_MARKERS <- c(platelets = "Platelets", creatinine = "Creatinine", pressor_dose = "Vasopressor dose",
                  pressor_any = "Any vasopressor")
  PP_ADJ <- c(severity = "Severity only", severity_age = "Severity + age", severity_sex = "Severity + sex",
              severity_race = "Severity + race", severity_height = "Severity + height")
  WIN_SHORT <- c(matched = "72 h each side (primary)", to_day7 = "after: to day 7 (sensitivity)")
  pd_all <- pooled_pp %>% filter(is.finite(pooled), is.finite(se), marker %in% names(PP_MARKERS)) %>%
    mutate(est = 100 * effect_01, lo = 100 * lo_01, hi = 100 * hi_01,
           marker = factor(PP_MARKERS[marker], levels = PP_MARKERS),
           adjustment = factor(PP_ADJ[adjustment], levels = PP_ADJ),
           period = factor(period, levels = rev(PP_PERIODS)),
           window = factor(WIN_SHORT[window], levels = rev(WIN_SHORT)))
  PREPOST_TITLE <- c(twoterm_pfvc = "PBW/PFVC at a fixed PBW", pfvc = "PFVC alone")
  dodge <- position_dodge(width = 0.55)
  pages <- lapply(intersect(names(PREPOST_TITLE), unique(pd_all$form)), function(fm) {
    pd <- pd_all %>% filter(form == fm)
    ggplot(pd, aes(est, period, xmin = lo, xmax = hi, colour = window, group = window,
                   shape = period == "change at intubation")) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_errorbarh(height = 0.2, position = dodge) + geom_point(aes(fill = window), size = 2.4, position = dodge) +
      scale_shape_manual(values = c(`TRUE` = 23, `FALSE` = 21), guide = "none") +
      scale_colour_manual(values = setNames(c("black", "grey60"), WIN_SHORT), breaks = WIN_SHORT, name = NULL) +
      scale_fill_manual(values = setNames(c("black", "grey60"), WIN_SHORT), guide = "none") +
      facet_grid(marker ~ adjustment, scales = "free_x") +
      labs(title = paste0(PREPOST_TITLE[[fm]], ": marker slopes before intubation and on the ventilator, pooled"),
           subtitle = paste0("each ventilated patient with measurements in both periods: the 72 h before intubation, and the 72 h after (black; primary) ",
                             "or to day 7 (grey; sensitivity), each to extubation if earlier\n",
                             "change in the daily slope (% per day; vasopressor dose: of its log mean) per 10% smaller predicted lung, toward injury, ",
                             "common effect, 95% CI; diamond = change at intubation\n",
                             "strain can act only on the ventilator: a gradient before intubation as large as the one after points to confounding"),
           x = "% per day toward injury, per 10% smaller predicted lung (95% CI)", y = NULL) +
      theme_bw(base_size = 9) + theme(strip.background = element_rect(fill = "grey95"), legend.position = "bottom")
  })
  if (length(pages)) {
    pdf(ms_path(fig_dir, "Figure S4"), width = 3 + 2.4 * n_distinct(pd_all$adjustment), height = 2 + 1.7 * n_distinct(pd_all$marker))
    for (pg in pages) print(pg)
    invisible(dev.off())
    message("Figure S4: ", length(pages), " page(s) -> ", ms_path(fig_dir, "Figure S4"))
  }
}
if (!nrow(slopes) && !nrow(lag_tbl) && !nrow(pp)) message("pooled_injury: no site returned injury_quick_, injury_lag_ or prepost_ tables; nothing pooled")
message("pooled_injury complete -> ", out_dir)
