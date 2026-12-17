# =============================================================================
# Pooled biotrauma results across sites (run centrally by the coordinator)
# =============================================================================
# Discovers each site's aggregate biotrauma outputs under a results root that
# holds one subfolder per site (each site's final/ renamed to the site name,
# PBWPFVC_RESULTS_ROOT, default results/). The pooled tables and forests go to
# the All sites/ subfolder, which is excluded from discovery.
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
#           A site left out is named, and drawn hollow in the level-contrast forest.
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
#   jm_association_hr_*    log hazard ratio of death / extubation per SD of the
#                          current marker (value) or per unit slope
#   jm_estimates_*         the key longitudinal terms (dose slope, dose x
#                          discordance, dose x age) with posterior SD as SE
#   jm_lme_check_*         the divergence from each fit's longitudinal submodel alone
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
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
POOLED_LABEL <- "Pooled (CE)"        # common effect (see pool_one)
site_colors <- if (length(site_levels) > length(okabe_ito))
  setNames(grDevices::colorRampPalette(okabe_ito)(length(site_levels)), site_levels) else
  setNames(okabe_ito[seq_along(site_levels)], site_levels)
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
  d <- d %>% mutate(site = factor(site, levels = c(POOLED_LABEL, rev(site_levels))),
                    kind = case_when(site == POOLED_LABEL ~ "Pooled",
                                     !is.na(converged) & !converged ~ "Site, not converged",
                                     TRUE ~ "Site"))
  row_labels <- levels(droplevels(d$marker_label))
  forest_row <- function(row_label) {
    is_top <- row_label == first(row_labels)
    is_bottom <- row_label == last(row_labels)
    row_data <- d %>% filter(marker_label == row_label) %>% mutate(marker_label = droplevels(marker_label))
    ggplot(row_data, aes(x = estimate, y = site, colour = site)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y") +
      geom_point(aes(size = kind, shape = kind)) +
      # a pool built from fewer sites than the panel shows says so beside its diamond
      { if ("k" %in% names(row_data))
          geom_text(aes(label = if_else(site == POOLED_LABEL & !is.na(k) & k < n_distinct(d$site) - 1,
                                        paste0("k = ", k), "")),
                    vjust = -1.1, size = 2.7, colour = "grey30", show.legend = FALSE) } +
      facet_grid(marker_label ~ column, drop = FALSE) +
      scale_y_discrete(limits = levels(droplevels(d$site))) +
      scale_colour_manual(values = forest_palette, guide = "none") +
      scale_shape_manual(values = c(Site = 16, `Site, not converged` = 1, Pooled = 18), guide = "none") +
      scale_size_manual(values = c(Site = 2.3, `Site, not converged` = 2.3, Pooled = 3.4), guide = "none") +
      labs(x = if (is_bottom) x_label else NULL, y = NULL) +
      theme_minimal(base_size = 11) +
      theme(strip.text.x = if (is_top) element_text(face = "bold") else element_blank(),
            strip.text.y = element_text(face = "bold", angle = 0),
            panel.spacing = unit(0.6, "lines"),
            panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.5))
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

# --- units. log_pfvc_sd is standardised inside each site's own panel, so a
# per-SD estimate means a different lung-size difference at every site and the
# raw numbers must not be pooled. jm_scale_{h}_{site}.csv carries each site's
# SD of log PFVC; every per-SD estimate is converted to PER_LOG_PFVC log units
# (0.1 log units is about a 10% smaller predicted lung). VT/PFVC needs no
# conversion: vtpfvc_c is per percentage point of predicted FVC everywhere.
PER_LOG_PFVC <- 0.1
sc <- read_family("^jm_scale_.*\\.csv$")
pfvc_sd <- if (nrow(sc)) sc %>% filter(cohort == "imv") %>%
  # the panel tag comes from the file name (jm_scale_48h_*, jm_scale_7d_*), as for every
  # other family: horizon_days would turn a 48-hour panel into "2d" and miss its estimates
  transmute(site, panel_h = str_match(file, "^jm_scale_(\\d+[hd])_")[, 2], sd_log_pfvc) %>% distinct() else
  tibble(site = character(), panel_h = character(), sd_log_pfvc = double())
# Scale the estimates that are per SD of log PFVC (`per_sd`, one value per row)
# to per PER_LOG_PFVC log units, leaving every other row as it is with the unit
# the caller names. A site with no scale table keeps its per-SD estimate and is
# labelled, so it never joins a pool of converted ones: `unit` is a grouping key
# in every pool below.
to_log_units <- function(d, per_sd, other_unit) {
  d %>% mutate(.per_sd = per_sd, .other_unit = other_unit) %>%
    left_join(pfvc_sd, by = c("site", "panel_h")) %>%
    mutate(scale_factor = if_else(.per_sd & !is.na(sd_log_pfvc), PER_LOG_PFVC / sd_log_pfvc, 1),
           unit = case_when(!.per_sd ~ .other_unit,
                            !is.na(sd_log_pfvc) ~ paste0("per ", PER_LOG_PFVC, " log PFVC"),
                            TRUE ~ "per site SD of log PFVC (not harmonised)"),
           across(any_of(c("estimate", "se", "lo", "hi")), ~ .x * scale_factor)) %>%
    select(-.per_sd, -.other_unit)
}

# Vasopressors are a two-part outcome: any_pressor (on/off, log-odds) and pressor_dose
# (log dose on pressor days, conditional on being on a pressor). marker is a key of
# every pool, so the two never mix; each pooled row names its own scale. The SD
# conversion above is the same for a log-odds rate as for a log-marker rate.
marker_scale <- function(marker) if_else(marker == "any_pressor", "log-odds of any vasopressor", "log marker")
pooled <- list()
PFVC_UNIT <- paste0("per ", PER_LOG_PFVC, " log PFVC")   # the harmonised unit the figures draw

# The retired disc form's exposure, ldisc_sd, is log PBW/PFVC standardised within each
# site's panel, and no table carries its SD, so its estimates are in a different unit
# at every site: they are left out of every pool, and the script says how many.
drop_ldisc_sd <- function(d, column, family_label) {
  is_ldisc <- str_detect(d[[column]], "ldisc_sd")
  if (any(is_ldisc)) message(family_label, ": ", sum(is_ldisc), " row(s) per SD of log PBW/PFVC (ldisc_sd) left out: ",
                             "the per-site SD is not exported, so the unit differs by site")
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
    to_log_units(per_sd = .$exposure == "log_pfvc_sd",
                 other_unit = if_else(.$exposure == "vtpfvc_c", "per point of VT/PFVC", "per site unit of the exposure"))
  lc_dropped <- lc %>% filter(!converged) %>% distinct(site, marker, adjustment, arm_tag, form, panel_h, size_terms_rhat)
  if (nrow(lc_dropped)) message("level contrasts left out of the pool, lung-size terms not converged:\n  ",
                                paste(with(lc_dropped, sprintf("%s %s %s (%s%s %s, size R-hat %.2f)", site, marker, adjustment,
                                                               arm_tag, form, panel_h, size_terms_rhat)), collapse = "\n  "))
  pooled$level_contrast <- pool_by(lc %>% filter(converged), marker, model, adjustment, exposure, unit, panel_h, horizon_h, grid, arm_tag, form) %>%
    mutate(scale = marker_scale(marker))
}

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
  # (ldisc_sd and its slope are not keys: see drop_ldisc_sd)
  key <- canonical_term(c("l_vtpbw_within", "l_vtpbw_within:ldisc_c", "l_vtpbw_within:age10_c",
           "log_pfvc_sd", "log_pfvc_sd:vent_day",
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
    to_log_units(per_sd = str_detect(.$term, "log_pfvc_sd"),
                 other_unit = if_else(str_detect(.$term, "vtpfvc_c"), "per point of VT/PFVC", "per site unit of the term"))
  pooled$longitudinal_terms <- pool_by(es, marker, model, adjustment, term, unit, panel_h, grid, arm_tag, form) %>%
    mutate(scale = marker_scale(marker))
}

# The divergence below is read two ways, from the joint model and from its longitudinal
# submodel fitted alone (no death correction), and pooled side by side under `estimator`.
JM_METHOD <- "joint model"; LME_METHOD <- "longitudinal only"

# --- 4. the ventilated cohort's own divergence read the same two ways: the joint
#        model's term is pooled in section 3, and each fit's longitudinal submodel
#        alone is in jm_lme_check_* beside it. Pooling it here lets the whole of
#        figure 4 be drawn without a death correction anywhere in it.
lmec <- read_family("^jm_lme_check_.*\\.csv$")
if (nrow(lmec)) {
  lmec <- lmec %>% filter(term == "divergence per day", exposure == "log_pfvc_sd") %>%
    mutate(arm_tag = jm_arm(file, "jm_lme_check"), form = jm_form(file, "jm_lme_check", "pfvc"),
           panel_h = jm_panel(file, "jm_lme_check"), estimator = LME_METHOD,
           estimate = lme_estimate, se = lme_se) %>%
    to_log_units(per_sd = TRUE, other_unit = NA_character_)
  if (nrow(lmec)) pooled$divergence_lme <- pool_by(lmec, marker, model, adjustment, estimator, unit,
                                                   panel_h, arm_tag, form) %>%
    mutate(scale = paste0("divergence by lung size, longitudinal submodel alone, ", marker_scale(marker), " per day"))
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
  write_csv(pooled[[nm]], file.path(out_dir, paste0("pooled_biotrauma_", nm, ".csv")))
  message(nm, ": ", nrow(pooled[[nm]]), " pooled rows")
}

# --- figure 4 pooled: the divergence and the control contrast that tests it, site by
#     site and pooled, one file per adjustment. Main model, the daily panel, per
#     0.1 log units of PFVC only.
DIVERGENCE <- c(pfvc = "log_pfvc_sd:vent_day")
FIG4_COLUMNS <- c(divergence = "Ventilated cohort:\ndivergence by predicted lung size")
# the column label is read from the calling environment (.env) so that no table column
# of the same name can shadow it
fig4_rows <- function(d, column_key, keep = TRUE) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d %>% filter(keep, grepl("d$", panel_h)) %>%
    transmute(marker, adjustment, unit, panel_h, column = FIG4_COLUMNS[[.env$column_key]], site,
              converged = if ("converged" %in% names(d)) converged else NA,
              estimate, lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)
}
fig4_pooled <- function(d, column_key, keep = TRUE) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d %>% filter(keep, grepl("d$", panel_h)) %>%
    transmute(marker, adjustment, unit, panel_h, column = FIG4_COLUMNS[[.env$column_key]],
              site = POOLED_LABEL, k, estimate = pooled, lo, hi)
}
# the divergence column is the full ventilated cohort's fit (pfvc form, no restriction);
# 29 fits creatinine only with dialysis as a third cause, so its fit carries the arm
# tag rrtcause_ and every other marker's carries none
# The two sources name the same quantity differently: the joint model's estimates table
# holds the model term, jm_lme_check_* holds a row already labelled "divergence per
# day", and a pooled table carries no term column at all.
DIVERGENCE_TERMS <- c(DIVERGENCE[["pfvc"]], "divergence per day")
is_primary_divergence <- function(d) d$model == "main" & d$form == "pfvc" &
  d$arm_tag == if_else(d$marker == "creatinine", "rrtcause_", "") &
  (if ("term" %in% names(d)) d$term %in% DIVERGENCE_TERMS else TRUE)
# The figure is drawn twice: once from the joint models and once from the longitudinal
# submodel fitted alone. The second is not a
# sensitivity tacked on -- the death correction moves these slopes by a fraction of a
# standard error, while it is the joint models that fail to converge -- so the
# longitudinal-only figure carries cells the joint-model one has to leave empty.
fig4_data <- function(method) {
  divergence_site   <- if (method == JM_METHOD) es else lmec
  divergence_pooled <- if (method == JM_METHOD) pooled$longitudinal_terms else pooled$divergence_lme
  bind_rows(
    if (!is.null(divergence_site) && nrow(divergence_site))
      fig4_rows(divergence_site, "divergence", is_primary_divergence(divergence_site)),
    if (!is.null(divergence_pooled))
      fig4_pooled(divergence_pooled, "divergence", is_primary_divergence(divergence_pooled)))
}
# An unconverged fit is not an estimate, so it is not drawn: one of them lands two
# orders of magnitude out and would set its row's scale. The pooled point carries
# "k = 1" instead, so a pool missing a site cannot be read as a pool of both.
for (method in c(JM_METHOD, LME_METHOD)) {
  fd4 <- fig4_data(method)
  if (is.null(fd4) || !nrow(fd4)) next
  # SF is oxygenation, not organ injury: it reads as a positive control for the
  # mechanics of ventilating a small lung, not as a row of this figure. It keeps its
  # own pooled tables and the level-contrast forest.
  # Every model here estimates a rate, and a rate per day in log units reads as a
  # number near zero however large the effect is: the axis, not the estimate, is what
  # looks small. So the figure shows what the rate accumulates to over the week the
  # panel covers, as a percentage: a log difference times 100 is a percentage
  # difference to within a point over this range, and for the yes/no marker it is
  # log-odds times 100, which the row's own strip names.
  # The control comparison is 06_injury_slopes.R's, on the ICU clock, pooled by
  # pooled_injury.R; the control-arm joint models are no longer fitted at sites.
  fd4 <- fd4 %>% filter(unit == PFVC_UNIT, marker != "sf") %>%
    mutate(column = factor(column, levels = intersect(unname(FIG4_COLUMNS), unique(column))),
           horizon_days = as.numeric(sub("d$", "", panel_h))) %>%
    toward_injury() %>%
    mutate(across(c(estimate, lo, hi), ~ .x * horizon_days * 100))
  stem <- if (method == JM_METHOD) "pooled_biotrauma_figure4" else "pooled_biotrauma_figure4_lme"
  source_note <- if (method == JM_METHOD)
    "joint models: the longitudinal trajectory linked to death and to extubation or escalation" else
    "each arm's longitudinal submodel fitted alone: no death correction, and no R-hat to fail"
  for (adj in c("adjusted", "unadjusted")) {
    d <- fd4 %>% filter(adjustment == adj)
    if (!nrow(d)) next
    p4 <- draw_forest(d,
      title = paste0("Figure 4 pooled: divergence by predicted lung size over 7 days of ventilation (", adj, ")"),
      subtitle = paste0(source_note,
                        "\nthe difference the daily rate accumulates to by day ", max(d$horizon_days),
                        ", in percent (log-odds x 100 for any vasopressor), 95% CI; injury upward for every marker",
                        "\nper 10% smaller predicted lung; one SD of predicted lung size is 22% smaller, so a ",
                        "contrast that wide is 2.5 times what is shown",
                        "\nblack diamond = common-effect pooled estimate, marked k = 1 where a site was left out; ",
                        "dashed line = null (0)"),
      x_label = paste0("% difference by day ", max(d$horizon_days), " toward injury, per 10% smaller predicted lung (95% CI)"))
    ggsave(file.path(out_dir, paste0(stem, if (adj == "unadjusted") "_unadjusted" else "", ".pdf")),
           # one panel per column some site returned, so the width follows those, with
           # room for the subtitle when only the divergence column is drawn
           p4, width = max(11, 4 + 3.7 * nlevels(d$column)), height = forest_height(d), limitsize = FALSE)
  }
}

# --- forests: the PFVC-level contrast per marker and horizon, per site and pooled,
#     one file per adjustment
if (nrow(lc) && any(lc$form == "pfvc" & lc$arm_tag == "" & lc$panel_h == paste0(lc$horizon_h, "h"))) {
  # the primary read: the full ventilated cohort's pfvc-form contrast at each contrast
  # horizon, from the panel of the same length
  primary_contrast <- function(d) d %>%
    filter(exposure == "log_pfvc_sd", model == "main", form == "pfvc", arm_tag == "", panel_h == paste0(horizon_h, "h"))
  fd <- lc %>% primary_contrast() %>%
    transmute(marker, adjustment, horizon_h, unit, site, estimate, lo, hi, converged) %>%
    bind_rows(pooled$level_contrast %>% primary_contrast() %>%
                transmute(marker, adjustment, horizon_h, unit, site = POOLED_LABEL, estimate = pooled, lo, hi)) %>%
    filter(unit == PFVC_UNIT) %>%
    mutate(column = factor(paste0("Marker difference at ", horizon_h, " h"),
                           levels = paste0("Marker difference at ", sort(unique(horizon_h)), " h"))) %>%
    toward_injury()
  for (adj in c("adjusted", "unadjusted")) {
    d <- fd %>% filter(adjustment == adj)
    if (!nrow(d)) next
    p <- draw_forest(d,
      title = paste0("Marker difference by predicted lung size at the horizon, joint model (", adj, ")"),
      subtitle = paste0("log marker per 10% smaller predicted lung (", PER_LOG_PFVC, " log units of PFVC), 95% CI, death before the horizon modelled; ",
                        "injury upward for every marker;\nblack diamond = common-effect pooled estimate; dashed line = null (0); ",
                        "any-vasopressor rows are log-odds; hollow point = the site's lung-size terms did not converge (R-hat > 1.1; not pooled)"),
      x_label = "difference toward injury per 10% smaller predicted lung (95% CI)")
    ggsave(file.path(out_dir, paste0("pooled_biotrauma_level_contrast", if (adj == "unadjusted") "_unadjusted" else "", ".pdf")),
           p, width = 4 + 3.5 * n_distinct(d$horizon_h), height = forest_height(d), limitsize = FALSE)
  }
}
# --- the joint-model injury figure, pooled: the site figure (joint_model/figures.R,
#     biotrauma_fig_main_*) drawn from the pooled estimates, with the same drawing
#     (lib/jm_main_figure.R). One row per marker: platelets, creatinine (its dialysis-as-
#     third-cause fit), vasopressor dose and OSI, and any other marker some site returned
#     except the any-vasopressor sensitivity (PBWPFVC_FIG_MARKERS picks the rows, as at a
#     site). The full ventilated cohort, pfvc form, main model, the daily panel; per 0.1
#     log units LOWER PFVC (about a 10% smaller predicted lung), toward injury.
#       A  the pooled difference toward injury by day (common effect), 95% CI
#       B  the rate per day: each site that entered the pool, and the pooled estimate
#          (diamond), adjusted beside unadjusted
#       C  P(difference in the injury direction) = pnorm(estimate / SE) of the pool, the
#          normal approximation in place of a site's posterior
#     A site whose lung-size terms did not converge is left out of the pool, as in every
#     pooled table, and the row's label names it. Counts are summed over the sites in
#     the pool (a masked count, "<10", is not added, and the sum is marked "at least").
#     Output: All sites/pooled_biotrauma_jm_figure.pdf
source(here("code", "lib", "jm_main_figure.R"))
draw_pooled_jm_figure <- function() {
  if (!nrow(lc) || is.null(pooled$level_contrast) || is.null(pooled$longitudinal_terms)) {
    message("pooled joint-model figure: no level contrasts or longitudinal terms to draw"); return(invisible(NULL))
  }
  daily_panels <- unique(c(lc$panel_h[grepl("d$", lc$panel_h)]))
  if (!length(daily_panels)) { message("pooled joint-model figure: no daily-grid joint models returned"); return(invisible(NULL)) }
  panel <- daily_panels[which.max(as.numeric(sub("d$", "", daily_panels)))]
  # creatinine's primary fit is the one with dialysis as a third cause, where a site returned it
  rrt_sites <- unique(lc$site[lc$marker == "creatinine" & lc$arm_tag == "rrtcause_" & lc$panel_h == panel])
  primary_arm <- function(d) d %>%
    filter(form == "pfvc", model == "main", panel_h == panel, unit == PFVC_UNIT,
           arm_tag == if_else(marker == "creatinine" & length(rrt_sites) > 0, "rrtcause_", ""))
  rate_term <- canonical_term(DIVERGENCE[["pfvc"]])
  sign_of <- function(m) if_else(JM_FIG_WORSE[m] == "higher", -1, 1)   # toward injury, per unit LOWER PFVC
  pool_trend <- pooled$level_contrast %>% filter(exposure == "log_pfvc_sd") %>% primary_arm() %>%
    mutate(s = sign_of(marker), inj = s * pooled, inj_lo = pmin(s * lo, s * hi), inj_hi = pmax(s * lo, s * hi),
           p_harm = pnorm(inj / se), day = horizon_h / 24, ok = TRUE)
  pool_rate <- pooled$longitudinal_terms %>% filter(term == rate_term) %>% primary_arm() %>%
    mutate(s = sign_of(marker), e = s * pooled, l = pmin(s * lo, s * hi), h = pmax(s * lo, s * hi),
           arm = POOLED_LABEL, kind = "Pooled", ok = TRUE)
  site_rate <- es %>% filter(term == rate_term) %>% primary_arm() %>%
    mutate(s = sign_of(marker), e = s * estimate, l = pmin(s * lo, s * hi), h = pmax(s * lo, s * hi),
           arm = site, kind = "Site", ok = TRUE)
  pick <- jm_fig_markers(intersect(unique(pool_trend$marker), unique(pool_rate$marker)))
  if (!length(pick$present)) { message("pooled joint-model figure: no marker has both a pooled contrast and a pooled rate"); return(invisible(NULL)) }
  if (length(pick$missing)) message("pooled joint-model figure: no pooled joint-model estimate for: ", paste(pick$missing, collapse = ", "))
  rate <- bind_rows(site_rate, pool_rate) %>% filter(marker %in% pick$present) %>%
    mutate(arm = factor(arm, c(intersect(site_levels, unique(site_rate$arm)), POOLED_LABEL))) %>%
    select(marker, adjustment, arm, e, l, h, ok, kind)
  trend <- pool_trend %>% filter(marker %in% pick$present) %>%
    select(marker, adjustment, day, inj, inj_lo, inj_hi, p_harm, ok)
  # each row's label: the sites in the pool, the counts summed over them, and the sites
  # left out because their lung-size terms did not converge
  site_rows <- lc %>% filter(exposure == "log_pfvc_sd", horizon_h == 0) %>% primary_arm() %>% filter(marker %in% pick$present)
  number <- function(x) suppressWarnings(as.numeric(x))
  counts <- site_rows %>% filter(converged, adjustment == "adjusted") %>% group_by(marker) %>%
    summarise(k = n_distinct(site),
              n = sum(number(n_patients), na.rm = TRUE), n_masked = any(is.na(number(n_patients))),
              d = sum(number(n_deaths), na.rm = TRUE), d_masked = any(is.na(number(n_deaths))), .groups = "drop")
  left_out <- site_rows %>% filter(!converged) %>% group_by(marker) %>%
    summarise(note = paste0("\nleft out (lung-size R-hat > ", RHAT_GATE, "): ",
                            paste(sprintf("%s %s", site, adjustment), collapse = ", ")), .groups = "drop")
  k_by_adj <- pool_rate %>% filter(marker %in% pick$present) %>% group_by(marker) %>%
    summarise(k_note = paste(sprintf("%s k = %d", adjustment, k), collapse = ", "), .groups = "drop")
  right_label <- setNames(map_chr(pick$present, function(m) {
    cnt <- counts[counts$marker == m, ]
    paste0(JM_FIG_LABEL[m], "\n(worse = ", JM_FIG_WORSE[m], ")",
           if (m == "creatinine" && length(rrt_sites)) "\ndialysis modelled as a third cause" else "",
           "\nsites in the pool: ", coalesce(k_by_adj$k_note[match(m, k_by_adj$marker)], "none"),
           if (nrow(cnt)) sprintf("\nn = %s%s, deaths = %s%s (adjusted fit's sites)",
                                  if (cnt$n_masked) "at least " else "", jm_fig_count(cnt$n),
                                  if (cnt$d_masked) "at least " else "", jm_fig_count(cnt$d)) else "",
           coalesce(left_out$note[match(m, left_out$marker)], ""))
  }), pick$present)
  n_sites <- n_distinct(site_rate$arm)
  p <- draw_jm_main_figure(
    trend, rate, markers = pick$present, right_label = right_label,
    title = paste0("A smaller predicted lung, at the same VT/PBW, and organ-injury markers over ",
                   sub("d$", "", panel), " days of ventilation: all sites pooled"),
    subtitle = paste0(n_sites, " site", if (n_sites == 1) "" else "s",
                      ", common-effect pool of each site's joint model (death and extubation modelled; dialysis too, for creatinine); ",
                      "per 0.1 log units lower PFVC (about a 10% smaller predicted lung).",
                      "\nA site enters a marker's pool only if its lung-size terms converged (R-hat <= ", RHAT_GATE, "); ",
                      "the row's label names any site left out. Row counts are the ventilated cohorts', summed.",
                      if (length(pick$missing)) paste0("\nNo pooled joint-model estimate for: ",
                                                       paste(gsub("\n.*", "", JM_FIG_LABEL[pick$missing]), collapse = ", "),
                                                       " (no site returned a converged fit)") else ""),
    rate_title = "Rate per day, by site", rate_subtitle = "each site in the pool; diamond = pooled",
    p_subtitle = "pooled: pnorm(estimate / SE); dotted lines at 0.025 and 0.975",
    unit_text = "per 0.1 log lower PFVC")
  fig_size <- jm_fig_size(length(pick$present), nlevels(rate$arm))
  out <- file.path(out_dir, "pooled_biotrauma_jm_figure.pdf")
  ggsave(out, p, width = fig_size[["width"]], height = fig_size[["height"]], limitsize = FALSE)
  message("pooled joint-model figure (", paste(pick$present, collapse = ", "), ") -> ", out)
}
draw_pooled_jm_figure()
message("pooled_biotrauma complete -> ", out_dir)
