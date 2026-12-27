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
#   three or more     random effects: REML, Hartung-Knapp interval never narrower than the
#                     unmodified one (primary), the 95% prediction interval, and the common
#                     effect as the sensitivity
#   two               the average of those two datasets (the spread between settings cannot
#                     be estimated from two); lib/pool_effects.R holds the one rule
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
#   pooled_prepost_profile.csv          09, the day-by-day gap around intubation
#   pooled_prepost_comparison.csv       09, intubation against HFNC or NIV without intubation
#   pooled_prepost_coverage.csv         09's coverage, summed over sites (and by site)
#   pooled_prepost_baseline.csv         09, the marker's level before the event by lung size, and the change by that level
#   prepost_baseline_quartiles_by_site.csv  09, the marker's median before the event by exposure quartile, each site
# and <root>/All sites/Figure_S3_injury_slopes.pdf, the forest of the unadjusted 06
# slopes and contrasts, and Figure_S4_slopes_before_and_after_intubation.pdf (09; one
# page per exposure) and Figure_4_day_by_day_around_intubation.pdf (09's profile and
# comparison event) (lib/manuscript_items.R names them).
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

# Pool one estimate/SE set into one row (lib/pool_effects.R: random effects from three
# datasets up, the common effect beside it)
source(file.path("code", "lib", "pool_effects.R"))
pool_by <- function(d, ...) d %>% group_by(...) %>% group_modify(~ { r <- pool_sites(.x); if (is.null(r)) tibble() else r }) %>% ungroup()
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
    pooled_slopes %>% filter(arm == "ventilated") %>% transmute(marker, alt, adjustment, column = "Ventilated cohort", site = SITE_FOREST_POOLED, estimate = pooled, se, plo = lo, phi = hi, k),
    if (!is.null(pooled_contrast)) pooled_contrast %>% transmute(marker, alt, adjustment, column = paste0("Ventilated minus control\n(", window, ")"),
                                                                  site = SITE_FOREST_POOLED, estimate = pooled, se, plo = lo, phi = hi, k))
  fd <- bind_rows(site_rows, pool_rows) %>%
    filter(alt == "pfvc", adjustment == "none", marker %in% names(LABELS), is.finite(estimate), is.finite(se)) %>%
    mutate(across(c(estimate, se), ~ .x * 0.1), lo = coalesce(0.1 * plo, estimate - 1.96 * se), hi = coalesce(0.1 * phi, estimate + 1.96 * se),
           marker = droplevels(factor(LABELS[marker], levels = LABELS)))
  forest_sites <- sort(setdiff(unique(fd$site), SITE_FOREST_POOLED))
  if (nrow(fd)) {
    p <- ggplot(site_forest_prepare(fd, forest_sites), aes(estimate, site, colour = site)) +
      site_forest_layers(forest_sites) +
      # each marker sits on its own scale, so a wide marker doesn't flatten the others
      facet_wrap(vars(marker, column), ncol = n_distinct(fd$column), scales = "free_x",
                 labeller = labeller(.multi_line = FALSE)) +
      labs(title = "Injury slopes by PBW's error against predicted FVC, pooled (unadjusted)",
           subtitle = paste0("change in the daily slope per 0.1 log units of lambda = log(PBW / PFVC) at a fixed PBW, toward injury, 95% CI\n",
                             "log markers and vasopressor dose: log units per day; any vasopressor: probability per day; AKI: log hazard ratio\n",
                             "diamond: ", pool_caption(fd$k)),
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
  cov_cols <- intersect(c("n_ventilated", "n_pre", "n_on", "n_both", "n_both_pre_nonzero", "n_comparison_excluded_imv",
                         "n_esrd_left_out", "n_cut_at_rrt", "n_comparison_esrd_left_out", "n_comparison_cut_at_rrt"), names(cov_tbl))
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
    mutate(effect_01 = 0.1 * pooled, lo_01 = 0.1 * lo, hi_01 = 0.1 * hi, mde80_01 = 0.1 * mde80,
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
                             "95% CI; diamond = change at intubation\n",
                             "strain can act only on the ventilator: a gradient before intubation as large as the one after points to confounding"),
           caption = paste0("pooled: ", pool_caption(pd$k)),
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
# --- 09: the day-by-day profile and the comparison event (Figure 4) -------------------
prof <- read_site_table("prepost_profile_"); cmp <- read_site_table("prepost_comparison_")
PP_LABEL <- c(platelets = "Platelets", creatinine = "Creatinine", pressor_dose = "Vasopressor dose", pressor_any = "Any vasopressor")
PP_FORM <- c(twoterm_pfvc = "PBW/PFVC at a fixed PBW", pfvc = "PFVC alone")
per_01 <- function(d) d %>% mutate(effect_01 = 0.1 * pooled, lo_01 = 0.1 * lo, hi_01 = 0.1 * hi, mde80_01 = 0.1 * mde80)
if (nrow(prof)) {
  counts <- prof %>% group_by(marker, form, exposure, adjustment, day, summary, unit) %>%
    summarise(n_total = count_total(n_patients), n_sites_masked = count_masked(n_patients),
              # each dataset's test that the days before are flat: named, not combined
              p_pretrend_by_site = paste(paste(site, signif(p_pretrend, 2)), collapse = "; "), .groups = "drop")
  pooled_prof <- pool_by(prof, marker, form, exposure, adjustment, day, summary, unit) %>%
    left_join(counts, by = c("marker", "form", "exposure", "adjustment", "day", "summary", "unit")) %>% per_01()
  write_pooled(pooled_prof, "pooled_prepost_profile")
}
if (nrow(cmp)) {
  counts <- cmp %>% group_by(marker, form, exposure, adjustment, quantity, unit) %>%
    summarise(n_ventilated_total = count_total(n_ventilated), n_comparison_total = count_total(n_comparison),
              n_sites_masked = max(count_masked(n_ventilated), count_masked(n_comparison)), .groups = "drop")
  pooled_cmp <- pool_by(cmp, marker, form, exposure, adjustment, quantity, unit) %>%
    left_join(counts, by = c("marker", "form", "exposure", "adjustment", "quantity", "unit")) %>% per_01()
  write_pooled(pooled_cmp, "pooled_prepost_comparison")
}
# 09's check of the level before the event (prepost_baseline_check): pooled per row, and
# the quartile medians side by side by site (medians do not pool)
bl <- read_site_table("prepost_baseline_")
if (nrow(bl)) {
  keys <- c("marker", "sample", "form", "exposure", "adjustment", "part", "group", "stratum", "unit")
  counts <- bl %>% group_by(across(all_of(keys))) %>%
    summarise(n_total = count_total(n_patients), n_sites_masked = count_masked(n_patients), .groups = "drop")
  write_pooled(pool_by(bl, across(all_of(keys))) %>% left_join(counts, by = keys) %>% per_01(), "pooled_prepost_baseline")
}
blq <- read_site_table("prepost_baseline_quartiles_")
if (nrow(blq)) write_pooled(blq, "prepost_baseline_quartiles_by_site")
s5_pages <- list()
s5_theme <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92"),
                                             strip.background = element_rect(fill = "grey95"), strip.text = element_text(face = "bold"))
if (nrow(prof)) {
  d <- pooled_prof %>% filter(summary == "day", adjustment == "severity", marker %in% names(PP_LABEL), is.finite(pooled))
  if (nrow(d)) {
    # the reference day is drawn at zero: it is the zero every other day is read against
    ref <- d %>% distinct(marker, form) %>% mutate(day = -1, effect_01 = 0, lo_01 = NA_real_, hi_01 = NA_real_)
    d <- bind_rows(d, ref) %>% mutate(marker = factor(PP_LABEL[marker], PP_LABEL), form = factor(PP_FORM[form], PP_FORM))
    s5_pages$profile <- ggplot(d, aes(day, 100 * effect_01)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_vline(xintercept = -0.5, colour = "grey70") +
      geom_errorbar(aes(ymin = 100 * lo_01, ymax = 100 * hi_01), width = 0.2, linewidth = 0.6, na.rm = TRUE) +
      geom_line(linewidth = 0.5, colour = "grey45") + geom_point(size = 2.6) +
      facet_grid(marker ~ form, scales = "free_y") + scale_x_continuous(breaks = -3:6) +
      labs(title = "The lung-size gap on each day around intubation",
           subtitle = paste0("% difference toward injury per 10% smaller predicted lung, against the last 24 h before intubation (day -1, zero)\n",
                             "95% CI; severity only; vertical line: intubation. Strain predicts a flat line before it and a rise after"),
           caption = paste0("pooled: ", pool_caption(d$k)), x = "Day from intubation", y = "% toward injury") + s5_theme
  }
}
if (nrow(cmp)) {
  Q <- c("mean gap after intubation" = "After intubation", "mean gap after HFNC or NIV" = "After HFNC or NIV\n(never intubated)",
         "difference in mean gaps" = "Difference")
  d <- pooled_cmp %>% filter(quantity %in% names(Q), adjustment == "severity", marker %in% names(PP_LABEL), is.finite(pooled)) %>%
    mutate(marker = factor(PP_LABEL[marker], PP_LABEL), form = factor(PP_FORM[form], PP_FORM), what = factor(Q[quantity], rev(Q)))
  # each dataset's own difference beside the pool: with two datasets these are read first
  by_site <- cmp %>% filter(quantity == "difference in mean gaps", adjustment == "severity", marker %in% names(PP_LABEL), is.finite(estimate), is.finite(se)) %>%
    transmute(marker = factor(PP_LABEL[marker], PP_LABEL), form = factor(PP_FORM[form], PP_FORM), what = paste0("Difference, ", site), site,
              effect_01 = 0.1 * estimate, lo_01 = 0.1 * (estimate - 1.96 * se), hi_01 = 0.1 * (estimate + 1.96 * se))
  forest_sites <- sort(unique(by_site$site))
  rows <- c(Q[1:2], paste0("Difference, ", forest_sites), "Difference")
  d <- bind_rows(d %>% mutate(what = as.character(what), site = SITE_FOREST_POOLED), by_site) %>% mutate(what = factor(what, rev(rows)))
  if (nrow(d)) s5_pages$comparison <- ggplot(d, aes(100 * effect_01, what, shape = what == "Difference", colour = site)) +
    scale_colour_manual(values = site_forest_colours(forest_sites), guide = "none") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = 100 * lo_01, xmax = 100 * hi_01), width = 0.2, orientation = "y", linewidth = 0.6) + geom_point(size = 3) +
    scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
    facet_wrap(vars(marker, form), ncol = 2, scales = "free_x", labeller = labeller(.multi_line = FALSE)) +
    labs(title = "Is it the ventilator, or getting sicker?",
         subtitle = paste0("the lung-size gap that opened over the 7 days after intubation, and after starting HFNC or NIV without intubation\n",
                           "worsening illness would open a gap in both groups; strain only in the ventilated. 95% CI; adjusted for S/F"),
         caption = paste0("black: pooled, ", pool_caption(d$k), "; colour: each dataset"), x = "% toward injury per 10% smaller predicted lung", y = NULL) + s5_theme
}
if (length(s5_pages)) {
  pdf(ms_path(fig_dir, "Figure 4"), width = 10, height = 8.5); for (pg in s5_pages) print(pg); invisible(dev.off())
  message("Figure 4: ", length(s5_pages), " page(s) -> ", ms_path(fig_dir, "Figure 4"))
}
if (!nrow(slopes) && !nrow(lag_tbl) && !nrow(pp)) message("pooled_injury: no site returned injury_quick_, injury_lag_ or prepost_ tables; nothing pooled")
message("pooled_injury complete -> ", out_dir)
