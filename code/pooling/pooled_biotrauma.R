# =============================================================================
# Pooled biotrauma results across sites (run centrally by the coordinator)
# =============================================================================
# Discovers each site's aggregate biotrauma outputs under a results root that
# holds one subfolder per site (each site's final/ renamed to the site name,
# PBWPFVC_RESULTS_ROOT, default results/). The pooled tables go to All sites/
# estimates/biotrauma/ and the figures to All sites/ under their manuscript numbers
# (Figure 4 and S2; lib/manuscript_items.R). All sites/ is excluded from discovery.
#
# How the pooling is done:
#   units   log_pfvc_sd is standardised inside each site's own panel, so a per-SD
#           estimate means a different lung-size difference at every site. Every
#           per-SD estimate is converted to per 0.1 log units of PFVC using that
#           site's jm_scale_{h}_{site}.csv, and the unit is a grouping key, so a
#           site without a scale table is never pooled with a converted one.
#           VT/PFVC (vtpfvc_c) is per percentage point everywhere and is pooled
#           as it stands.
#   method  common-effect inverse variance, because this project has two or three
#           sites: a random-effects tau2 from k = 2 is not estimable in any
#           useful sense. Heterogeneity (Q p, I2, tau2) is reported beside every
#           pooled row, and a REML + Knapp-Hartung estimate is added as a
#           sensitivity from k = 3. A failed random-effects fit is reported in
#           re_status, never silently replaced.
#   gate    one gate, on the lung-size terms (lib/biotrauma_grid.R): a site's fit enters
#           a pool only if the R-hat of its size level and divergence is at or below
#           1.1. The level contrasts use the rhat_gate column of the site's own table
#           (the size gate, joint_model/report.R); the longitudinal terms use the
#           fit's size gate computed from its estimates.
#           A site left out is named under the figure that would have drawn it.
#           The hazard-link convergence is reported by each site (hazard_rhat) and read
#           with the longitudinal-only comparison. The association hazard ratios are
#           pooled without a gate, because the hazard links of the 7-day fits do not
#           converge (read as descriptive).
#   arms    each joint-model table's arm tag (day0_, sevstd_, sf<lo>to<hi>_, nolag_,
#           rrtcause_, offset_; parse_jm_name) is a grouping key, so a restricted or
#           sensitivity fit pools only with the same arm at other sites; the figures
#           draw the full ventilated cohort (no tag)
#   units   rows per SD of log PBW/PFVC (ldisc_sd, the retired disc form) are left
#           out: no site exports that SD, so they cannot be put on one unit
#
# What is pooled (each row is estimate + standard error per site):
#   jm_level_contrast_*    the joint model's marker difference per SD of log PFVC
#                          (or log PBW/PFVC) at 24/48/72 h; SE = (hi - lo) / 3.92
#                          from the posterior interval; the log-odds scale for the
#                          any-pressor part
#   jm_mean_gap_*          the injury summary: the marker difference per SD of log PFVC
#                          averaged over days 1 to 7 (the area under the difference-by-
#                          day curve over its length); SE = (hi - lo) / 3.92. Panel B of
#                          the pooled joint-model figure since Dec 17 (it was the rate)
#   jm_association_hr_*    log hazard ratio of death / extubation per SD of the
#                          current marker (value) or per unit slope
#   jm_estimates_*         the key longitudinal terms (dose slope, dose x
#                          discordance, dose x age) with posterior SD as SE
#   jm_lme_check_*         the mean gap over days 1 to 7 from each fit's longitudinal
#                          submodel alone (the divergence check)
# Not pooled: tables from analyses removed from the site pipeline (the control-arm
# difference-in-differences, the height fingerprint, the ventilated-vs-control
# mortality contrast by GLI input). An older site run can still hold them; they are
# named and ignored (section 5).
# Joint-model tables are keyed by the panel horizon in the file tag (24h/48h/72h)
# as well as the contrast horizon, so one site's three panels are never pooled as
# three sites. Every pooled row carries k, I2, tau2 and the per-site estimates it
# was built from. Sites are anonymised with utils/site_anonymization.R as they are
# read ("Site A" = the largest cohort, from each site's attrition log), and the
# script stops if a real site name reaches any pooled table.
#
# Usage: uvr run code/pooling/run_pooling.R runs this with the other pooling steps. Alone:
#        PBWPFVC_RESULTS_ROOT=/path/to/results uvr run code/pooling/pooled_biotrauma.R
# =============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(here); library(metafor) })
rm(list = ls())

# The sites: every folder under the root, except All sites/, with an attrition log (the
# anonymised labels are ranked from it; lib/pooling_sites.R), or PBWPFVC_POOL_SITES.
source(here("code", "lib", "pooling_sites.R"))
root <- pooling_results_root()
if (!dir.exists(root)) stop("results root not found: ", root)
sites <- pooling_report_sites(pooling_sites(root, "attrition", pooling_env_list("PBWPFVC_POOL_SITES")), "pooled_biotrauma")$folder
if (!length(sites)) stop("pooled_biotrauma: no site folder under ", root, " holds cross_sectional/attrition_log_<site>.csv")
out_dir <- file.path(root, "All sites"); dir.create(out_dir, showWarnings = FALSE)
source(file.path("code", "lib", "manuscript_items.R"))
est_dir <- estimates_dir(out_dir, "biotrauma")   # the pooled tables; figures stay at the top, numbered
# Site labels: "Site A", "Site B", ... by cohort size, largest first, from each site's
# attrition log. Every table is aliased as it is read (read_family), so no real site
# name enters a pool, a figure or a written table; a folder without an attrition log
# is skipped and named (lib/pooling_sites.R).
source(here("utils", "site_anonymization.R"))
source(here("code", "lib", "biotrauma_grid.R"))   # RHAT_GATE, CHANNELS, fit_convergence()
alias_tbl <- build_site_aliases(file.path(root, sites))
print_site_alias_key(alias_tbl)
anon <- function(x) anonymize_site(x, alias_tbl$aliases)
site_levels <- alias_tbl$table$site_label
REAL_SITE_NAMES <- unique(c(alias_tbl$table$site, alias_tbl$table$folder))
# the coordinator's cross-sectional pooling script uses the same palette and ordering: Okabe-Ito
# by cohort, largest first, so a cohort keeps its colour across every pooled figure;
# the pooled estimate is a black diamond on a row at the foot of each panel
source(here("code", "lib", "site_forest.R"))   # one forest style and site palette for the paper
source(here("code", "lib", "jm_main_figure.R"))   # marker names and picks; JM_ARM_LEVELS, the arms drawn
POOLED_LABEL <- "Pooled (CE)"        # common effect (see pool_one); drawn as "Pooled"
site_colors <- site_forest_colours(site_levels)[site_levels]
forest_palette <- c(site_colors, setNames("#000000", POOLED_LABEL))
okabe <- c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#000000")

# Injury is drawn upward in every pooled figure: a marker's estimate is per 0.1 log
# units MORE predicted lung, so it is negated for a marker that is worse when higher,
# and kept for one that is worse when lower. The result reads "change toward injury
# per 10% smaller predicted lung" for every marker, and the strip names the marker
# in words rather than by its column name.
MARKER_LABELS <- c(platelets = "Platelets", creatinine = "Creatinine", bilirubin = "Bilirubin",
                   pressor_dose = "Vasopressor dose\n(days on a pressor; conditional)", any_pressor = "Any vasopressor\n(on/off; log-odds)",
                   ne_equiv_peak = "Peak vasopressor\n(NE-equivalents per kg)", osi = "Oxygen saturation index",
                   sf = "SpO2 / FiO2\n(positive control)", dp = "Driving pressure")
MARKER_WORSE  <- c(platelets = "lower", creatinine = "higher", bilirubin = "higher", pressor_dose = "higher",
                   any_pressor = "higher", ne_equiv_peak = "higher", osi = "higher", sf = "lower", dp = "higher")
toward_injury <- function(d) {
  unknown <- setdiff(unique(d$marker), names(MARKER_WORSE))
  if (length(unknown)) stop("no injury direction for marker(s): ", paste(unknown, collapse = ", "))
  d %>% mutate(sign = if_else(MARKER_WORSE[marker] == "higher", -1, 1),
               estimate = sign * estimate, lo_new = pmin(sign * lo, sign * hi), hi = pmax(sign * lo, sign * hi), lo = lo_new,
               marker_label = factor(MARKER_LABELS[marker], levels = MARKER_LABELS[names(MARKER_LABELS) %in% marker])) %>%
    select(-sign, -lo_new)
}
# One forest in the cross-sectional style: sites as coloured points with capped
# intervals, the pooled estimate as a black diamond at the foot, one row per marker
# and one column per `column`. Each marker row has its own x scale, shared by the
# columns in that row: markers sit on different scales (log-odds for any vasopressor
# is ten times wider than a log lab value), so one scale for the page would flatten
# the lab rows, while a row-wide scale keeps a row's columns directly comparable.
# The rows are separate plots stacked with patchwork. A site row whose `converged`
# column is FALSE (its lung-size terms did not converge, so it is not in the pool)
# is drawn as a hollow point.
draw_forest <- function(d, title, subtitle, x_label) {
  if (!"converged" %in% names(d)) d$converged <- NA
  d <- d %>% mutate(site = factor(site, levels = c(POOLED_LABEL, site_levels)),
                    kind = case_when(site == POOLED_LABEL ~ "Pooled",
                                     !is.na(converged) & !converged ~ "Site, not converged",
                                     TRUE ~ "Site"))
  row_labels <- levels(droplevels(d$marker_label))
  forest_row <- function(row_label) {
    is_top <- row_label == first(row_labels)
    is_bottom <- row_label == last(row_labels)
    row_data <- d %>% filter(marker_label == row_label) %>% mutate(marker_label = droplevels(marker_label))
    ggplot(row_data, aes(x = estimate, y = site, colour = site)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.3, orientation = "y", linewidth = 0.6) +
      geom_point(aes(size = kind, shape = kind)) +
      # a pool built from fewer sites than the panel shows says so beside its diamond
      { if ("k" %in% names(row_data))
          geom_text(aes(label = if_else(site == POOLED_LABEL & !is.na(k) & k < n_distinct(d$site) - 1,
                                        paste0("k = ", k), "")),
                    vjust = -1.1, size = 2.7, colour = "grey30", show.legend = FALSE) } +
      facet_grid(marker_label ~ column, drop = FALSE) +
      scale_y_discrete(limits = levels(droplevels(d$site)), labels = c(setNames(SITE_FOREST_POOLED, POOLED_LABEL), setNames(site_levels, site_levels))) +
      scale_colour_manual(values = forest_palette, guide = "none") +
      scale_shape_manual(values = c(Site = 16, `Site, not converged` = 1, Pooled = 18), guide = "none") +
      scale_size_manual(values = c(Site = 2.6, `Site, not converged` = 2.6, Pooled = 5), guide = "none") +
      labs(x = if (is_bottom) x_label else NULL, y = NULL) +
      site_forest_theme(11) +
      theme(strip.text.x = if (is_top) element_text(face = "bold") else element_blank(),
            strip.text.y = element_text(face = "bold", angle = 0),
            panel.spacing = unit(0.6, "lines"))
  }
  patchwork::wrap_plots(map(row_labels, forest_row), ncol = 1) +
    patchwork::plot_annotation(title = title, subtitle = subtitle)
}
# every row carries its own x axis, so each row gets room for its tick labels
forest_height <- function(d) 2 + n_distinct(d$marker_label) * (0.28 * (n_distinct(d$site) + 1.5) + 0.3)

# read one file family from every site, tagging the site; tolerant of absent files.
# Every table a site returns is named {family}_{tags}{site name}.csv, and one family
# can hold several tables per site (one per panel, form or restriction tag), so a
# table is keyed by its name without the site name. The same key twice in one site
# folder (a flat return beside the block-sorted one, say) is a stale or duplicated
# copy, and so is a table carrying another site name: reading both would count the
# site twice and reading either would be a guess, so the script stops and names them.
read_family <- function(pattern, folders = c("", "injury")) {
  # A count masked at one site ("<10") is read as text there and as a number elsewhere;
  # such a column is kept as text at every site so the sites bind (a reader that needs
  # the number converts it and says what was masked).
  bind_mixed <- function(tables) {
    tables <- compact(tables)
    mixed <- unique(unlist(map(tables, ~ names(.x)[map_lgl(.x, is.character)])))
    bind_rows(map(tables, ~ mutate(.x, across(any_of(mixed), as.character))))
  }
  bind_mixed(map(sites, function(s) {
    # a returned final/ is sorted by block; most tables pooled here are in injury/, the
    # supplement's in supplement/ (folders = c("", "supplement")). controls/ is never
    # listed, so a control cohort cannot enter a pool of the ventilated one. The site
    # folder itself is listed too, for a flat (older) return.
    fs <- list.files(file.path(root, s, folders), pattern = pattern, full.names = TRUE)
    if (!length(fs)) return(NULL)
    site_suffix <- paste0("_", alias_tbl$table$site[alias_tbl$table$folder == s], ".csv")
    other_site <- fs[!endsWith(basename(fs), site_suffix)]
    if (length(other_site))
      stop("site folder ", s, " holds table(s) not named for its site (", sub("^_", "", site_suffix),
           "); remove the stale copy:\n  ", paste(other_site, collapse = "\n  "))
    table_key <- substr(basename(fs), 1, nchar(basename(fs)) - nchar(site_suffix))
    repeated <- table_key[duplicated(table_key)]
    if (length(repeated))
      stop("site folder ", s, " holds more than one copy of a table; expected one. Remove the stale copy:\n  ",
           paste(fs[table_key %in% repeated], collapse = "\n  "))
    bind_mixed(map(fs, function(f) read_csv(f, show_col_types = FALSE, guess_max = 1e5) %>%
                     mutate(site = anon(s), file = basename(f), .before = 1)))
  }))
}

# Pool one estimate/SE set into one row. The primary pool is common-effect
# (inverse-variance): with the two or three sites this project has, a
# random-effects tau2 is estimated from too few studies to mean anything, and
# Knapp-Hartung on k = 2 gives a t(1) interval so wide it says nothing. The
# random-effects fit is reported beside it as a sensitivity from k = 3, and its
# heterogeneity (Q, I2, tau2) is reported at every k so a reader can see when the
# sites disagree. A failed random-effects fit is recorded in re_status, never
# swapped silently for another estimator.
pool_one <- function(d) {
  d <- d %>% filter(is.finite(estimate), is.finite(se), se > 0)
  k <- nrow(d)
  if (k == 0) return(NULL)
  one_site <- tibble(k = 1L, method = "single site", pooled = d$estimate[1], se = d$se[1],
                     lo = d$estimate[1] - 1.96 * d$se[1], hi = d$estimate[1] + 1.96 * d$se[1],
                     q_p = NA_real_, i2 = NA_real_, tau2 = NA_real_,
                     re_pooled = NA_real_, re_lo = NA_real_, re_hi = NA_real_, re_status = "k < 3")
  if (k == 1) return(one_site %>% mutate(sites = d$site, site_estimates = as.character(signif(d$estimate, 4))))
  fe <- rma(yi = d$estimate, sei = d$se, method = "FE")
  re <- tryCatch(rma(yi = d$estimate, sei = d$se, method = "REML", test = "knha"),
                 error = function(e) conditionMessage(e))
  re_ok <- inherits(re, "rma")
  tibble(k = k, method = "common effect", pooled = as.numeric(fe$b), se = fe$se,
         lo = fe$ci.lb, hi = fe$ci.ub,
         q_p = fe$QEp, i2 = if (re_ok) re$I2 else NA_real_, tau2 = if (re_ok) re$tau2 else NA_real_,
         re_pooled = if (re_ok && k >= 3) as.numeric(re$b) else NA_real_,
         re_lo = if (re_ok && k >= 3) re$ci.lb else NA_real_,
         re_hi = if (re_ok && k >= 3) re$ci.ub else NA_real_,
         re_status = if (!re_ok) paste("random-effects fit failed:", re) else if (k < 3) "k < 3" else "REML, Knapp-Hartung",
         sites = paste(d$site, collapse = ";"), site_estimates = paste(signif(d$estimate, 4), collapse = ";"))
}
pool_by <- function(d, ...) d %>% group_by(...) %>% group_modify(~ pool_one(.x)) %>% ungroup()
# A joint-model table is named jm_{table}_{arm tag}{form_}{panel}_{site}.csv (joint_model/fit.R),
# where the arm tag is, in this order: rrtcause_ (creatinine's dialysis-as-third-cause
# fit), day0_ (the ICU-day-0 arm of the ventilated-vs-control comparison), sevstd_
# (severity standardised), sf<lo>to<hi>_ (an index SF band: the hypoxemic control), nolag_ (no previous-day SF
# and pressor terms), nodose_ (no VT/PBW terms), offset_ (baseline offset). Each arm tag is its own arm: arm_tag is a
# grouping key in every pool, so a restricted or sensitivity fit never pools with the
# full ventilated cohort's (arm_tag ""), which is what the figures draw.
JM_ARM_TAGS <- "(rrtcause_)?(day0_)?(sevstd_)?(sf[0-9.]+to[0-9.]+_)?(nolag_)?(nodose_)?(offset_)?"
parse_jm_name <- function(file, family) {
  parts <- str_match(file, paste0("^", family, "_", JM_ARM_TAGS, "(?:(\\w+?)_)?(\\d+[hd])_"))
  tibble(arm_tag = apply(parts[, 2:8, drop = FALSE], 1, function(tags) paste(na.omit(tags), collapse = "")),
         form = parts[, 9], panel_h = parts[, 10])
}
jm_form  <- function(file, family, default) parse_jm_name(file, family)$form %>% replace_na(default)
jm_panel <- function(file, family) parse_jm_name(file, family)$panel_h
jm_arm   <- function(file, family) parse_jm_name(file, family)$arm_tag
# an interaction is written in whichever order the model formula produced it
# (log_pfvc_sd:vent_day at one site, vent_day:log_pfvc_sd at another): sort the
# components so the same term from two sites lands in one pool
canonical_term <- function(term) map_chr(str_split(term, ":"), ~ paste(sort(.x), collapse = ":"))

# --- units. log_pfvc_sd and ldisc_sd are standardised inside each site's own panel,
# so a per-SD estimate means a different lung-size difference at every site and the
# raw numbers must not be pooled. jm_scale_{h}_{site}.csv carries each site's SD of
# log PFVC (sd_log_pfvc) and of log PBW/PFVC (sd_ldisc); every per-SD estimate is
# converted to PER_LOG_PFVC log units of its own exposure (0.1 log units is about a
# 10% smaller predicted lung, of PFVC alone, or of PFVC at a fixed PBW for log
# PBW/PFVC). VT/PFVC needs no conversion: vtpfvc_c is per percentage point of
# predicted FVC everywhere.
PER_LOG_PFVC <- 0.1
sc <- read_family("^jm_scale_.*\\.csv$")
pfvc_sd <- if (nrow(sc)) sc %>% filter(cohort == "imv") %>%
  # the panel tag comes from the file name (jm_scale_48h_*, jm_scale_7d_*), as for every
  # other family: horizon_days would turn a 48-hour panel into "2d" and miss its estimates
  transmute(site, panel_h = str_match(file, "^jm_scale_(\\d+[hd])_")[, 2], sd_log_pfvc,
            sd_ldisc = if ("sd_ldisc" %in% names(sc)) sd_ldisc else NA_real_) %>% distinct() else
  tibble(site = character(), panel_h = character(), sd_log_pfvc = double(), sd_ldisc = double())
# Scale the estimates that are per SD of log PFVC or of log PBW/PFVC (`per_sd`, one
# value per row; `lambda` TRUE for log PBW/PFVC) to per PER_LOG_PFVC log units, leaving
# every other row as it is with the unit the caller names. A site with no scale table
# keeps its per-SD estimate and is labelled, so it never joins a pool of converted
# ones: `unit` is a grouping key in every pool below.
to_log_units <- function(d, per_sd, other_unit, lambda = rep(FALSE, nrow(d))) {
  d %>% mutate(.per_sd = per_sd, .other_unit = other_unit, .lambda = lambda) %>%
    left_join(pfvc_sd, by = c("site", "panel_h")) %>%
    mutate(.sd = if_else(.lambda, sd_ldisc, sd_log_pfvc),
           .what = if_else(.lambda, "log PBW/PFVC", "log PFVC"),
           scale_factor = if_else(.per_sd & !is.na(.sd), PER_LOG_PFVC / .sd, 1),
           unit = case_when(!.per_sd ~ .other_unit,
                            !is.na(.sd) ~ paste0("per ", PER_LOG_PFVC, " ", .what),
                            TRUE ~ paste0("per site SD of ", .what, " (not harmonised)")),
           across(any_of(c("estimate", "se", "lo", "hi")), ~ .x * scale_factor)) %>%
    select(-.per_sd, -.other_unit, -.lambda, -.sd, -.what, -any_of("sd_ldisc"))
}

# Vasopressors are a two-part outcome: any_pressor (on/off, log-odds) and pressor_dose
# (log dose on pressor days, conditional on being on a pressor). marker is a key of
# every pool, so the two never mix; each pooled row names its own scale. The SD
# conversion above is the same for a log-odds rate as for a log-marker rate.
marker_scale <- function(marker) if_else(marker == "any_pressor", "log-odds of any vasopressor", "log marker")
pooled <- list()
PFVC_UNIT <- paste0("per ", PER_LOG_PFVC, " log PFVC")   # the harmonised units the figures draw
LDISC_UNIT <- paste0("per ", PER_LOG_PFVC, " log PBW/PFVC")
# The two joint-model exposures (08_injury_joint_model.R), each in its own form:
# log PBW/PFVC at a fixed PBW (twoterm_pfvc: ldisc_sd beside log PBW) and log PFVC alone
# at the same VT/PBW (pfvc), each with its harmonised unit
JM_EXPOSURE_FORMS <- c(twoterm_pfvc = "ldisc_sd", pfvc = "log_pfvc_sd")
JM_EXPOSURE_UNITS <- c(twoterm_pfvc = LDISC_UNIT, pfvc = PFVC_UNIT)

# ldisc_sd (log PBW/PFVC, standardised within each site's panel) is the exposure of
# the PBW/PFVC-at-a-fixed-PBW form (twoterm_pfvc), converted with sd_ldisc. In any other
# form (the retired disc_level) it is left out of every pool, and the script says how
# many: those fits had no log PBW beside it, so they read another question.
drop_ldisc_sd <- function(d, column, family_label) {
  is_ldisc <- str_detect(d[[column]], "ldisc_sd") & d$form != "twoterm_pfvc"
  if (any(is_ldisc)) message(family_label, ": ", sum(is_ldisc), " row(s) per SD of log PBW/PFVC (ldisc_sd) from a form ",
                             "other than twoterm_pfvc left out")
  d[!is_ldisc, ]
}

# --- 1. joint-model level contrasts (the PFVC-level question). A site enters only if
#        its lung-size terms converged (rhat_gate, the size gate, in its own table); a
#        site left out is named here and drawn hollow in the forest.
lc <- read_family("^jm_level_contrast_.*\\.csv$")
if (nrow(lc)) {
  lc <- lc %>% mutate(se = (hi - lo) / 3.92,
                      grid = if ("grid" %in% names(lc)) grid else NA_character_,
                      converged = as.logical(rhat_gate),
                      arm_tag = jm_arm(file, "jm_level_contrast"),
                      form = jm_form(file, "jm_level_contrast", "pfvc"), panel_h = jm_panel(file, "jm_level_contrast")) %>%
    drop_ldisc_sd("exposure", "level contrasts") %>%
    to_log_units(per_sd = .$exposure %in% c("log_pfvc_sd", "ldisc_sd"),
                 other_unit = if_else(.$exposure == "vtpfvc_c", "per point of VT/PFVC", "per site unit of the exposure"),
                 lambda = .$exposure == "ldisc_sd")
  lc_dropped <- lc %>% filter(!converged) %>% distinct(site, marker, adjustment, arm_tag, form, panel_h, size_terms_rhat)
  if (nrow(lc_dropped)) message("level contrasts left out of the pool, lung-size terms not converged:\n  ",
                                paste(with(lc_dropped, sprintf("%s %s %s (%s%s %s, size R-hat %.2f)", site, marker, adjustment,
                                                               arm_tag, form, panel_h, size_terms_rhat)), collapse = "\n  "))
  pooled$level_contrast <- pool_by(lc %>% filter(converged), marker, model, adjustment, exposure, unit, panel_h, horizon_h, grid, arm_tag, form) %>%
    mutate(scale = marker_scale(marker))
}

# --- 1b. the injury summary: the difference averaged over days 1 to 7 (jm_mean_gap_*,
#         joint_model/report.R), gated and converted like the level contrasts. A site run
#         before Dec 17 has no such table: rerunning 08 rewrites it from the cached fits.
mg <- read_family("^jm_mean_gap_.*\\.csv$")
if (nrow(mg)) {
  mg <- mg %>% mutate(se = (hi - lo) / 3.92,
                      grid = if ("grid" %in% names(mg)) grid else NA_character_,
                      converged = as.logical(rhat_gate),
                      arm_tag = jm_arm(file, "jm_mean_gap"),
                      form = jm_form(file, "jm_mean_gap", "pfvc"), panel_h = jm_panel(file, "jm_mean_gap")) %>%
    drop_ldisc_sd("exposure", "mean gaps") %>%
    to_log_units(per_sd = .$exposure %in% c("log_pfvc_sd", "ldisc_sd"),
                 other_unit = if_else(.$exposure == "vtpfvc_c", "per point of VT/PFVC", "per site unit of the exposure"),
                 lambda = .$exposure == "ldisc_sd")
  pooled$mean_gap <- pool_by(mg %>% filter(converged), marker, model, adjustment, exposure, unit, panel_h, summary,
                             from_day, to_day, grid, arm_tag, form) %>%
    mutate(scale = marker_scale(marker))
}
missing_gap <- setdiff(unique(lc$site), unique(mg$site))
if (length(missing_gap))
  message("no jm_mean_gap_ table (the injury summary) from: ", paste(missing_gap, collapse = ", "),
          "; rerun 08 there (the cached fits are reused, nothing is refitted)")

# --- 2. association hazard ratios (joint_model/fit.R), pooled without an rhat gate
ah <- read_family("^jm_association_hr_.*\\.csv$")
if (nrow(ah)) {
  ah <- ah %>% mutate(estimate = log_hr, se = (log_hr_hi - log_hr_lo) / 3.92,
                      grid = if ("grid" %in% names(ah)) grid else NA_character_,
                      arm_tag = jm_arm(file, "jm_association_hr"),
                      form = jm_form(file, "jm_association_hr", "disc"), panel_h = jm_panel(file, "jm_association_hr"))
  pooled$association <- pool_by(ah, marker, model, adjustment, kind, cause, panel_h, grid, arm_tag, form) %>%
    mutate(hr = exp(pooled), hr_lo = exp(lo), hr_hi = exp(hi))
}

# --- 3. key longitudinal terms from the estimates tables
es <- read_family("^jm_estimates_.*\\.csv$")
if (nrow(es)) {
  # written with the interaction components in either order; canonical_term sorts them
  # (ldisc_sd and its slope are kept for the twoterm_pfvc form only: see drop_ldisc_sd)
  key <- canonical_term(c("l_vtpbw_within", "l_vtpbw_within:ldisc_c", "l_vtpbw_within:age10_c",
           "log_pfvc_sd", "log_pfvc_sd:vent_day", "ldisc_sd", "ldisc_sd:vent_day",
           "vtpfvc_c", "vtpfvc_c:vent_day",
           "ers_pfvc_0:l_vtpbw_within", "vtpbw_idx",
           CHANNELS, paste0(CHANNELS, ":vent_day")))
  es <- es %>% mutate(arm_tag = jm_arm(file, "jm_estimates"),
                      form = jm_form(file, "jm_estimates", "disc"), panel_h = jm_panel(file, "jm_estimates"))
  # the fit's lung-size gate (lib/biotrauma_grid.R), one per site, arm and fit, from its
  # full estimates table before the key terms are picked out
  es_gate <- es %>% group_by(form) %>%
    group_modify(~ fit_convergence(.x, .y$form, by = c("site", "file", "marker", "model", "adjustment"))) %>% ungroup()
  es <- es %>% left_join(es_gate %>% select(form, site, file, marker, model, adjustment, size_terms_rhat, size_gate),
                         by = c("form", "site", "file", "marker", "model", "adjustment")) %>%
    mutate(term = canonical_term(term)) %>% filter(block == "longitudinal") %>%
    drop_ldisc_sd("term", "longitudinal terms") %>%
    filter(term %in% key) %>%
    mutate(se = sd, grid = if ("grid" %in% names(es)) grid else NA_character_)
  # a site enters only if its fit's lung-size terms converged; the dropped fits are
  # named, not counted, so a reader can see which marker lost which site
  dropped <- es %>% filter(!size_gate) %>% distinct(site, marker, adjustment, arm_tag, form, panel_h, size_terms_rhat) %>%
    transmute(what = paste0(site, " ", marker, " ", adjustment, " (", arm_tag, form, " ", panel_h,
                            ", size R-hat ", round(size_terms_rhat, 2), ")"))
  if (nrow(dropped)) message("longitudinal terms dropped, lung-size R-hat > ", RHAT_GATE, ":\n  ",
                             paste(dropped$what, collapse = "\n  "))
  es <- es %>% filter(size_gate) %>%
    to_log_units(per_sd = str_detect(.$term, "log_pfvc_sd|ldisc_sd"),
                 other_unit = if_else(str_detect(.$term, "vtpfvc_c"), "per point of VT/PFVC", "per site unit of the term"),
                 lambda = str_detect(.$term, "ldisc_sd"))
  pooled$longitudinal_terms <- pool_by(es, marker, model, adjustment, term, unit, panel_h, grid, arm_tag, form) %>%
    mutate(scale = marker_scale(marker))
}

# The injury summary is read two ways: the joint model's mean gap is pooled in section
# 1b (Figure 4), and the same mean gap from its longitudinal
# submodel fitted alone (no death correction) is pooled here, under `estimator`, for
# the divergence check figure.
LME_METHOD <- "longitudinal only"

# --- 4. the ventilated cohort's mean gap read the same two ways: the joint model's is
#        pooled in section 1b, and each fit's longitudinal submodel alone is in
#        jm_lme_check_* beside it (term "mean gap days 1-7"), pooled here for the
#        divergence check figure (no death correction anywhere in it).
is_gap_term <- function(term) grepl("^mean gap days ", term)
lmec <- read_family("^jm_lme_check_.*\\.csv$")
lme_check_sites <- unique(lmec$site)
if (nrow(lmec)) {
  lmec <- lmec %>% filter(is_gap_term(term), exposure %in% c("log_pfvc_sd", "ldisc_sd")) %>%
    mutate(arm_tag = jm_arm(file, "jm_lme_check"), form = jm_form(file, "jm_lme_check", "pfvc"),
           panel_h = jm_panel(file, "jm_lme_check"), estimator = LME_METHOD,
           estimate = lme_estimate, se = lme_se) %>%
    drop_ldisc_sd("exposure", "longitudinal-only check") %>%
    to_log_units(per_sd = TRUE, other_unit = NA_character_, lambda = .$exposure == "ldisc_sd")
  if (nrow(lmec)) pooled$divergence_lme <- pool_by(lmec, marker, model, adjustment, estimator, term, unit,
                                                   panel_h, arm_tag, form) %>%
    mutate(scale = paste0("mean gap by lung size over the days named in term, longitudinal submodel alone, ", marker_scale(marker)))
}

# --- 5. tables from analyses that no site runs any more. The control-arm
#        difference-in-differences (27_control_comparison.R), the height fingerprint
#        (28_height_fingerprint.R) and the ventilated-vs-control mortality contrast with
#        its GLI-input breakdown (supplement/xsec_pfvc_age_control.R) were removed from
#        the site pipeline in December 2026, and nothing here pools them. A site folder
#        returned from an older run can still hold them; they are named and ignored, so
#        one site's leftovers never reach a pooled table or figure.
RETIRED_FAMILIES <- c("^jm_control_did_", "^jm_hypoxemic_control_did_", "^fingerprint_", "^pfvc_age_control_")
retired <- unlist(map(sites, function(s) {
  fs <- basename(list.files(file.path(root, s, c("", "injury", "supplement")), pattern = "\\.csv$"))
  fs <- fs[map_lgl(fs, function(f) any(str_detect(f, RETIRED_FAMILIES)))]
  if (length(fs)) paste0(anon(s), ": ", length(fs), " table(s)") else NULL
}))
if (length(retired))
  message("tables from analyses no longer run, ignored (left from an older site run):\n  ",
          paste(retired, collapse = "\n  "))

# --- write. Every table was aliased as it was read; stop if a real site name reached
#     any pooled table all the same (a site column, or a ";"-joined sites list).
leaked <- imap(pooled, function(tbl, nm) {
  values <- tbl %>% select(where(is.character)) %>% unlist(use.names = FALSE) %>% str_split(";") %>% unlist()
  intersect(values, REAL_SITE_NAMES)
}) %>% compact()
if (length(leaked))
  stop("real site name(s) in pooled table(s): ",
       paste(names(leaked), map_chr(leaked, paste, collapse = ", "), sep = ": ", collapse = "; "))
for (nm in names(pooled)) {
  write_csv(pooled[[nm]], file.path(est_dir, paste0("pooled_biotrauma_", nm, ".csv")))
  message(nm, ": ", nrow(pooled[[nm]]), " pooled rows")
}

# Both joint-model exposures are drawn per 10% smaller predicted lung, toward injury.
# A PFVC-alone estimate is per 0.1 log units MORE PFVC (a larger lung), which
# toward_injury() expects. A PBW/PFVC estimate is per 0.1 log units MORE PBW/PFVC, which
# at a fixed PBW is 0.1 log units LESS PFVC: it is negated here first, so it too reads
# per larger lung before toward_injury() turns it toward injury.
per_larger_lung <- function(d, form) {
  if (form != "twoterm_pfvc") return(d)
  d %>% mutate(lo_new = -hi, hi = -lo, lo = lo_new, estimate = -estimate) %>% select(-lo_new)
}
# The title and the per-10% wording for each exposure, the same in every figure
JM_EXPOSURE_TITLE <- c(twoterm_pfvc = "PBW/PFVC at a fixed PBW", pfvc = "PFVC alone")
JM_EXPOSURE_PER <- c(
  twoterm_pfvc = "per 10% smaller predicted lung at the same PBW (0.1 log units more PBW/PFVC; log PBW in the model)",
  pfvc         = "per 10% smaller predicted lung (0.1 log units less PFVC; no PBW term, so PBW varies with it)")
JM_EXPOSURE_COLUMNS <- function(form) if (form == "pfvc") JM_ARM_LEVELS else setdiff(JM_ARM_LEVELS, "severity_height")
JM_EXPOSURE_ADJ_TEXT <- c(twoterm_pfvc = "the other columns add one of age, sex or race to it (no height: PBW is height and sex)",
                          pfvc = "the other columns add one of age, sex, race or height to it")

# --- the divergence check, pooled: the ventilated cohort's mean gap by predicted lung
#     size over days 1 to 7 (the injury summary) read from each fit's longitudinal
#     submodel alone, with no death correction, site by site and pooled; one page per
#     exposure and adjustment. Main model, the daily panel, per 0.1 log units.
#     It checks the joint model's mean gap (Figure 4,
#     below): a fit whose joint model failed to converge still has a longitudinal
#     submodel, so this figure fills cells the joint-model figure leaves empty.
#     A site run before Dec 17 has no mean-gap row in its jm_lme_check_ table and is
#     named and left out until 08 is rerun there.
#     Output: All sites/Figure_S2_divergence_check_longitudinal_only.pdf (PBW/PFVC at a
#     fixed PBW first, then PFVC alone; one page per arm in each)
CHECK_COLUMN <- "Ventilated cohort:\nmean difference by predicted lung size"
# Creatinine's fit carries the arm tag rrtcause_ (dialysis a third cause), every other
# marker's none.
is_primary_divergence <- function(d, form) d$model == "main" & d$form == form &
  d$arm_tag == if_else(d$marker == "creatinine", "rrtcause_", "")
check_rows <- function(d, pooled_rows, form) {
  if (is.null(d) || !nrow(d)) return(NULL)
  u <- JM_EXPOSURE_UNITS[[form]]
  d <- d[is_primary_divergence(d, form), ] %>% filter(grepl("d$", panel_h), unit == u)
  if (pooled_rows)
    d %>% transmute(marker, adjustment, unit, panel_h, term, column = CHECK_COLUMN,
                    site = POOLED_LABEL, k, estimate = pooled, lo, hi)
  else
    d %>% transmute(marker, adjustment, unit, panel_h, term, column = CHECK_COLUMN, site,
                    estimate, lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)
}
no_gap_check <- setdiff(lme_check_sites, unique(lmec$site))
if (length(no_gap_check))
  message("divergence check: no mean-gap row in jm_lme_check_ from: ", paste(no_gap_check, collapse = ", "),
          " (rerun 08 there; nothing is refitted)")
check_pages <- list(); check_height <- 0
for (form in names(JM_EXPOSURE_FORMS)) {
  fd_check <- bind_rows(if (nrow(lmec)) check_rows(lmec, FALSE, form),
                        check_rows(pooled$divergence_lme, TRUE, form))
  if (!nrow(fd_check)) { message("divergence check: no ", JM_EXPOSURE_TITLE[[form]], " rows"); next }
  # SF is oxygenation, not organ injury: it keeps its own pooled tables.
  # A log difference times 100 is a percentage difference to within a point here, and
  # for the yes/no any-vasopressor sensitivity it is log-odds times 100.
  fd_check <- fd_check %>% filter(marker != "sf") %>%
    mutate(column = factor(column)) %>%
    per_larger_lung(form) %>%
    toward_injury() %>%
    mutate(across(c(estimate, lo, hi), ~ .x * 100))
  # one page per arm shown: severity only, then + age, + sex, + race (and + height, PFVC alone)
  for (adj in JM_EXPOSURE_COLUMNS(form)) {
    d <- fd_check %>% filter(adjustment == adj)
    if (!nrow(d)) next
    days <- sub("^mean gap ", "", first(d$term))
    p_check <- draw_forest(d,
      title = paste0("Check: ", JM_EXPOSURE_TITLE[[form]], ", mean difference over ", days,
                     " of ventilation, longitudinal submodel alone (", tolower(JM_ARM_SHORT[[adj]]), ")"),
      subtitle = paste0(JM_ARM_SHORT[[adj]], ": severity = ", JM_ARM_SEVERITY_LINES,
                        "\neach site's marker model fitted without the death and extubation parts of its joint model:",
                        "\nno death correction, and no R-hat to fail;",
                        "\ncompare Figure 4 (the same mean difference, from the joint model)",
                        "\nthe marker difference averaged over ", days, ", in percent",
                        if (any(d$marker == "any_pressor")) " (log-odds x 100 for the any-vasopressor row)" else "",
                        ", 95% CI; injury upward for every marker",
                        "\n", JM_EXPOSURE_PER[[form]],
                        "\nblack diamond = common-effect pooled estimate, marked k where a site is missing; ",
                        "dashed line = null (0)"),
      x_label = paste0("% mean difference over ", days, " toward injury, per 10% smaller predicted lung (95% CI)"))
    check_pages[[paste(form, adj)]] <- p_check; check_height <- max(check_height, forest_height(d))
  }
}
# Figure S2: PBW/PFVC at a fixed PBW, then PFVC alone; one page per arm, severity only first
if (length(check_pages)) save_pages(ms_path(out_dir, "Figure S2"), check_pages, width = 11, height = check_height)

# --- Figure 4, the joint-model injury figure, pooled: the mean difference toward injury
#     over days 1 to 7 (jm_mean_gap_), one row per marker (platelets, creatinine with
#     dialysis as a third cause, vasopressor dose, OSI, and any other marker some site
#     returned except the any-vasopressor sensitivity; PBWPFVC_FIG_MARKERS picks the
#     rows), severity only beside severity + one of age, sex or race (and height, for
#     PFVC alone), each site and the common-effect pool. Two pages, one per exposure:
#       page 1  log PBW/PFVC at a fixed PBW (twoterm_pfvc), per 0.1 log units more
#               PBW/PFVC: a 10% smaller predicted lung at the same PBW
#       page 2  log PFVC alone at the same VT/PBW (pfvc), per 0.1 log units less PFVC:
#               a 10% smaller predicted lung, PBW free to vary with it
#     The full ventilated cohort, main model, the daily panel.
#     A site whose lung-size terms did not converge is left out of the pool and the
#     figure and named under it, and so is a site that returned no jm_mean_gap_ table.
#     Output: All sites/Figure_4_injury_biomarkers_joint_model.pdf
draw_pooled_jm_page <- function(form, panel, rrt_sites) {
  ex <- JM_EXPOSURE_FORMS[[form]]; fm <- form; u <- JM_EXPOSURE_UNITS[[form]]
  primary_arm <- function(d) d %>%
    filter(.data$form == fm, exposure == ex, model == "main", panel_h == panel, unit == u,
           arm_tag == if_else(marker == "creatinine" & length(rrt_sites) > 0, "rrtcause_", ""))
  pool_gap <- pooled$mean_gap %>% primary_arm()
  site_gap <- mg %>% primary_arm()
  if (!nrow(pool_gap)) { message("pooled joint-model figure: no ", JM_EXPOSURE_TITLE[[form]], " mean gaps"); return(NULL) }
  pick <- jm_fig_markers(unique(pool_gap$marker))
  if (!length(pick$present)) { message("pooled joint-model figure: no marker has a pooled ", JM_EXPOSURE_TITLE[[form]], " mean gap"); return(NULL) }
  if (length(pick$missing)) message("pooled joint-model figure (", JM_EXPOSURE_TITLE[[form]], "): no pooled mean gap for: ",
                                    paste(pick$missing, collapse = ", "))
  gap_days <- paste0("days ", min(pool_gap$from_day), " to ", max(pool_gap$to_day))
  cols <- JM_EXPOSURE_COLUMNS(form)
  # a site whose lung-size terms did not converge is left out of the pool and of the
  # figure, and named under it
  left_out <- site_gap %>% filter(marker %in% pick$present, adjustment %in% cols, !converged) %>%
    distinct(marker, adjustment, site) %>% arrange(marker, adjustment, site)
  adj_cols <- JM_ARM_SHORT[cols]
  # sites that returned mean gaps but none of the severity arms: run before Dec 18,
  # when the fits had only the unadjusted and adjusted arms
  no_severity <- setdiff(unique(site_gap$site), unique(site_gap$site[site_gap$adjustment %in% cols]))
  # A log difference times 100 is a percentage difference to within a point here, and
  # for the yes/no any-vasopressor sensitivity it is log-odds times 100.
  d <- bind_rows(
    site_gap %>% filter(converged) %>% transmute(marker, adjustment, site, estimate, lo, hi, converged),
    pool_gap %>% transmute(marker, adjustment, site = POOLED_LABEL, k, estimate = pooled, lo, hi)) %>%
    filter(marker %in% pick$present, adjustment %in% names(adj_cols)) %>%
    mutate(column = factor(adj_cols[adjustment], levels = adj_cols)) %>%
    per_larger_lung(form) %>%
    toward_injury() %>%
    mutate(across(c(estimate, lo, hi), ~ .x * 100))
  n_sites <- n_distinct(d$site[d$site != POOLED_LABEL])
  notes <- c(
    if (length(missing_gap)) paste0("No mean-difference table (rerun 08 there; nothing is refitted): ",
                                    paste(missing_gap, collapse = ", ")),
    if (length(no_severity)) paste0("No severity-only fits (rerun 08 there; cached fits are reused): ",
                                    paste(sort(no_severity), collapse = ", ")),
    if (nrow(left_out)) paste0("Left out (lung-size R-hat > ", RHAT_GATE, " after the longer rerun): ",
                               paste(sprintf("%s, %s %s", left_out$site, gsub("\n.*", "", MARKER_LABELS[left_out$marker]),
                                             tolower(JM_ARM_SHORT[left_out$adjustment])), collapse = "; ")),
    if (length(pick$missing)) paste0("No pooled estimate for: ",
                                     paste(gsub("\n.*", "", JM_FIG_LABEL[pick$missing]), collapse = ", ")))
  p <- draw_forest(d,
    title = paste0(JM_EXPOSURE_TITLE[[form]], ": organ-injury markers by predicted lung size at the same VT/PBW, ",
                   "joint model, mean difference over ", gap_days),
    subtitle = paste0(n_sites, " site", if (n_sites == 1) "" else "s",
                      "; each site's joint model (death and extubation modelled; dialysis too, for creatinine)",
                      "\nthe marker difference averaged over ", gap_days, " at the same day-0 value (first 24 h after intubation), in percent, 95% CI",
                      "\n", JM_EXPOSURE_PER[[form]], "; injury to the right for every marker",
                      "\nseverity only = ", JM_ARM_SEVERITY_LINES, ";\n", JM_EXPOSURE_ADJ_TEXT[[form]],
                      "\nblack diamond = common-effect pooled estimate, marked k where a site is missing; dashed line = null (0)",
                      if (length(notes)) paste0("\n", paste(notes, collapse = "\n")) else ""),
    x_label = paste0("% mean difference over ", gap_days, " toward injury, per 10% smaller predicted lung (95% CI)"))
  list(plot = p, height = forest_height(d) + 0.5 + 0.2 * length(notes), width = 3 + 2 * length(cols), form = form)
}
draw_pooled_jm_figure <- function() {
  if (!nrow(lc) || is.null(pooled$mean_gap) || !nrow(pooled$mean_gap)) {
    message("pooled joint-model figure: no pooled mean gaps to draw ",
            "(a site run before Dec 17 has no jm_mean_gap_ table: rerun 08 there; nothing is refitted)")
    return(invisible(NULL))
  }
  daily_panels <- unique(c(lc$panel_h[grepl("d$", lc$panel_h)]))
  if (!length(daily_panels)) { message("pooled joint-model figure: no daily-grid joint models returned"); return(invisible(NULL)) }
  panel <- daily_panels[which.max(as.numeric(sub("d$", "", daily_panels)))]
  # creatinine's primary fit is the one with dialysis as a third cause, where a site returned it
  rrt_sites <- unique(lc$site[lc$marker == "creatinine" & lc$arm_tag == "rrtcause_" & lc$panel_h == panel])
  pages <- compact(map(names(JM_EXPOSURE_FORMS), draw_pooled_jm_page, panel = panel, rrt_sites = rrt_sites))
  if (!length(pages)) return(invisible(NULL))
  out <- ms_path(out_dir, "Figure 4")
  save_pages(out, map(pages, "plot"), width = max(11, max(map_dbl(pages, "width"))), height = max(map_dbl(pages, "height")))
  message("pooled joint-model figure (", length(pages), " page(s): ",
          paste(JM_EXPOSURE_TITLE[map_chr(pages, "form")], collapse = ", "), ") -> ", out)
}
draw_pooled_jm_figure()
message("pooled_biotrauma complete -> ", out_dir)
