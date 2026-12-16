# =============================================================================
# Pooled displays: figures 1C, 2 and 3C, and the ratio's height channel
# =============================================================================
# Run centrally by the coordinator, like pooled_biotrauma.R. Two of the displays
# need no patient data at all; the other two pool tables every site returns.
#
#   Figure 1C  the counterfactual dosing grid (formulas only): the tidal volume
#              6 mL/kg PBW prescribes against the volume that delivers 11% of
#              predicted FVC (about the 75th percentile of VT/PFVC in the ARMA low
#              tidal volume arm), by age, sex, race and height
#   Claim 2    the ratio's height channel (formulas only): log PBW/PFVC across height
#              by sex at a fixed age. GLI FVC is a power law in height and Devine PBW a
#              line with an intercept, so the log ratio is an inverted U whose peak
#              differs by sex
#   Figure 2   delivered strain inside the 6-8 mL/kg band: the pooled VT/PFVC
#              distribution by sex, race, age and height (dose_vtpfvc_histograms_*,
#              04 section 4l), and the variance of log VT/PFVC split into the
#              clinician's dose and the label's mis-sizing, pooled exactly from each
#              site's moments (dose_variance_decomposition_*)
#   Figure 3C  the age-matched head-to-head (crs_channels_estimates_*, _tests_*,
#              supplement/xsec_crs_channels.R): the Crs exponent on PFVC, PFVC at age 25
#              and PBW with an age spline, pooled, and the summed AIC difference against PBW
#
# The formulas mirror script 03: Devine PBW = 50 (men) or 45.5 (women) + 2.3 kg per
# inch over 60; race-specific GLI-2012 FVC (rspiro::pred_GLI, White = 1, Black = 2).
# Colours: viridis for age (continuous), Okabe-Ito for sex, race and sites.
#
# Usage: uvr run code/pooling/run_pooling.R runs this with the other pooling steps. Alone:
#        PBWPFVC_RESULTS_ROOT=/path/to/results uvr run code/pooling/pooled_displays.R
#   (one subfolder per site holding its returned results; output to <root>/All sites/)
# =============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(here); library(patchwork); library(rspiro) })

# The sites: every folder under the root, except All sites/, with an attrition log (the
# anonymised labels are ranked from it; lib/pooling_sites.R), or PBWPFVC_POOL_SITES.
source(here("code", "lib", "pooling_sites.R"))
source(here("code", "lib", "masking.R"))
root <- pooling_results_root()
if (!dir.exists(root)) stop("results root not found: ", root)
sites <- pooling_report_sites(pooling_sites(root, "attrition", pooling_env_list("PBWPFVC_POOL_SITES")), "pooled_displays")$folder
if (!length(sites)) stop("pooled_displays: no site folder under ", root, " holds cross_sectional/attrition_log_<site>.csv")
out_dir <- file.path(root, "All sites"); dir.create(out_dir, showWarnings = FALSE)
source(here("utils", "site_anonymization.R"))
site_aliases <- build_site_aliases(file.path(root, sites))
print_site_alias_key(site_aliases)

OKABE_ITO <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
SEX_COLOURS  <- c(Male = "#0072B2", Female = "#D55E00")
VTPFVC_TARGET <- 11   # % of predicted FVC: about the 75th percentile of VT/PFVC in the ARMA low tidal volume arm
theme_set(theme_minimal(base_size = 10))

# One table per site, whichever block subfolder it sits in. Each family read here is
# one file per site ({prefix}{site}.csv), so a second match is a stale or duplicated
# copy (a flat return beside the block-sorted one, say): reading both would count the
# site twice, and reading either would be a guess, so the script stops and names them.
read_sites <- function(prefix) {
  map_dfr(sites, function(s) {
    files <- unlist(map(c("", "final", "cross_sectional", "supplement", "final/cross_sectional", "final/supplement"),
                        ~ Sys.glob(file.path(root, s, .x, paste0(prefix, "*.csv")))))
    if (!length(files)) return(NULL)
    if (length(files) > 1)
      stop("site folder ", s, " holds ", length(files), " ", prefix, "*.csv tables; expected one. Remove the stale copy:\n  ",
           paste(files, collapse = "\n  "))
    # counts can be masked text ("<10") at one site and numbers at another, so they are
    # read as text and turned into numbers where they are used (masked_count())
    read_csv(files, show_col_types = FALSE) %>%
      mutate(across(any_of(c("n", "count")), as.character), site = anonymize_site(s, site_aliases$aliases))
  })
}
devine_pbw <- function(height_cm, sex) if_else(sex == "Male", 50, 45.5) + 2.3 * (height_cm / 2.54 - 60)
gli_fvc <- function(age, height_cm, sex, race) pred_GLI(age = age, height = height_cm / 100,
                                                       gender = if_else(sex == "Male", 1, 2),
                                                       ethnicity = if_else(race == "Black", 2, 1), param = "FVC")

# =============================================================================
# Figure 1C: the dosing grid (no patient data)
# =============================================================================
dosing_grid <- expand_grid(age = seq(40, 90, by = 10), height_cm = seq(150, 200, by = 5),
                           sex = c("Female", "Male"), race = c("White", "Black")) %>%
  mutate(pbw = devine_pbw(height_cm, sex), pfvc_l = gli_fvc(age, height_cm, sex, race),
         vt_pbw_ml = 6 * pbw, vt_strain_ml = VTPFVC_TARGET / 100 * pfvc_l * 1000,
         vtpfvc_at_6_ml_kg = vt_pbw_ml / (pfvc_l * 1000) * 100,
         excess_ml = vt_pbw_ml - vt_strain_ml)
write_csv(dosing_grid, file.path(out_dir, "figure1c_dosing_grid.csv"))
fig_1c <- ggplot(dosing_grid, aes(height_cm, vtpfvc_at_6_ml_kg, colour = age, group = age)) +
  geom_hline(yintercept = VTPFVC_TARGET, linetype = 2, colour = "grey40") +
  geom_line(linewidth = 0.8) +
  facet_grid(race ~ sex) +
  scale_colour_viridis_c(name = "Age (years)") +
  labs(title = "C. The strain 6 mL/kg PBW delivers, by age, sex, race and height",
       subtitle = sprintf("VT/PFVC (%% of predicted FVC) at 6 mL/kg PBW; dashed line: %d%%. Devine PBW, race-specific GLI-2012 FVC", VTPFVC_TARGET),
       x = "Height (cm)", y = "VT/PFVC at 6 mL/kg PBW (%)")
ggsave(file.path(out_dir, "figure1c_dosing_grid.pdf"), fig_1c, width = 8, height = 6)

# =============================================================================
# Claim 2: the ratio's height channel (no patient data)
# =============================================================================
HEIGHT_CHANNEL_AGE <- 60
height_channel <- expand_grid(height_cm = seq(150, 200, by = 0.5), sex = c("Female", "Male"), race = "White") %>%
  mutate(log_ratio = log(devine_pbw(height_cm, sex) / gli_fvc(HEIGHT_CHANNEL_AGE, height_cm, sex, race))) %>%
  group_by(sex) %>%
  mutate(log_ratio_vs_peak = log_ratio - max(log_ratio), peak_height_cm = height_cm[which.max(log_ratio)],
         range_150_200 = max(log_ratio) - min(log_ratio)) %>% ungroup()
write_csv(height_channel, file.path(out_dir, "claim2_height_channel.csv"))
message("Height channel at age ", HEIGHT_CHANNEL_AGE, ": peak ",
        paste(distinct(height_channel, sex, peak_height_cm) %>% transmute(txt = sprintf("%s %.1f cm", sex, peak_height_cm)) %>% pull(txt), collapse = ", "),
        "; range 150-200 cm ",
        paste(distinct(height_channel, sex, range_150_200) %>% transmute(txt = sprintf("%s %.3f", sex, range_150_200)) %>% pull(txt), collapse = ", "))
fig_height <- ggplot(height_channel, aes(height_cm, log_ratio_vs_peak, colour = sex)) +
  geom_line(linewidth = 0.9) +
  geom_vline(data = distinct(height_channel, sex, peak_height_cm), aes(xintercept = peak_height_cm, colour = sex), linetype = 3) +
  scale_colour_manual(values = SEX_COLOURS, name = NULL) +
  labs(title = "The ratio's height channel is small, curved and sex-reversed",
       subtitle = sprintf("log PBW/PFVC relative to its peak, white patients aged %d; dotted: the peak", HEIGHT_CHANNEL_AGE),
       x = "Height (cm)", y = "log PBW/PFVC minus its maximum")
ggsave(file.path(out_dir, "claim2_height_channel.pdf"), fig_height, width = 7, height = 4.5)

# =============================================================================
# Figure 2: delivered strain inside the band (pooled from the sites)
# =============================================================================
dose_hist <- read_sites("dose_vtpfvc_histograms_")
dose_moments <- read_sites("dose_variance_decomposition_")
if (nrow(dose_hist) && nrow(dose_moments)) {
  # A site's bin under the cell size (1 to 9 patients by default) is masked ("<10"). The curves count a masked bin as 0
  # (only the counts the sites released); the table beside them also gives the most the
  # masked bins could hold, so the share over the target is reported as a range.
  dose_hist <- dose_hist %>% mutate(cap = masked_cap(count), count = masked_count(count))
  masked_bins <- sum(!is.na(dose_hist$cap))
  if (masked_bins) message("Figure 2: ", masked_bins, " masked histogram bin(s) (under the cell size) counted as 0 in the curves")
  pooled_hist <- dose_hist %>% group_by(group_type, group_value, bin_left, bin_right) %>%
    summarise(masked_bins = sum(!is.na(cap)), masked_max = sum(cap, na.rm = TRUE),
              count = sum(count, na.rm = TRUE), .groups = "drop") %>%
    group_by(group_type, group_value) %>%
    mutate(n = sum(count), share = count / n, mid = (bin_left + bin_right) / 2) %>% ungroup()
  # Each masked bin holds 1 to (cell size - 1) patients; the range puts the masked bins over the
  # target at their fewest and those under it at their most, then the reverse.
  over_target <- pooled_hist %>% mutate(over = bin_left >= VTPFVC_TARGET) %>%
    group_by(group_type, group_value, n) %>%
    summarise(pct_over_target = 100 * sum(count[over]) / first(n),
              pct_over_target_min = 100 * (sum(count[over]) + sum(masked_bins[over])) /
                (first(n) + sum(masked_bins[over]) + sum(masked_max[!over])),
              pct_over_target_max = 100 * (sum(count[over]) + sum(masked_max[over])) /
                (first(n) + sum(masked_max[over]) + sum(masked_bins[!over])),
              masked_bins = sum(masked_bins),
              median = if (first(n) > 0) mid[which(cumsum(count) >= first(n) / 2)[1]] else NA_real_, .groups = "drop")
  # the one masking rule (lib/masking.R): a pooled group under the cell size is masked too
  write_masked_csv(over_target, file.path(out_dir, "figure2a_vtpfvc_by_group.csv"),
                   group_estimates = c("pct_over_target", "pct_over_target_min", "pct_over_target_max", "median"))
  group_order <- c(sex = "Sex", race = "Race", age_bin = "Age (years)", height_bin = "Height (cm)")
  # one panel per grouping, each with its own legend: the groupings share no levels
  group_panel <- function(g) {
    d <- pooled_hist %>% filter(group_type == g, n > 0)   # a group masked in every bin has no curve
    levels_in_order <- unique(d$group_value[order(suppressWarnings(as.numeric(str_extract(d$group_value, "[0-9]+"))), d$group_value)])
    ggplot(d %>% mutate(group_value = factor(group_value, levels_in_order)), aes(mid, share, colour = group_value)) +
      geom_vline(xintercept = VTPFVC_TARGET, linetype = 2, colour = "grey40") +
      geom_line(linewidth = 0.7) +
      scale_colour_manual(values = OKABE_ITO, name = NULL) +
      labs(subtitle = group_order[[g]], x = "VT/PFVC (%)", y = if (g == "sex") "share per 0.5-point bin" else NULL) +
      theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 2))
  }
  fig_2a <- wrap_plots(map(names(group_order), group_panel), nrow = 1) +
    plot_annotation(title = "A. Delivered VT/PFVC inside the 6-8 mL/kg band",
                    subtitle = sprintf("pooled across %d site(s); dashed line: %d%% of predicted FVC%s",
                                       n_distinct(dose_hist$site), VTPFVC_TARGET,
                                       if (masked_bins) "; bins under the cell size at a site count as 0" else ""))

  # exact pooled variance and covariance from each site's moments: within-site sums of
  # squares plus the spread of the site means around the grand mean
  pool_moments <- function(d) {
    N <- sum(d$n)
    grand_vtpbw <- sum(d$n * d$mean_log_vtpbw) / N; grand_ratio <- sum(d$n * d$mean_log_ratio) / N
    var_vtpbw <- (sum((d$n - 1) * d$var_log_vtpbw) + sum(d$n * (d$mean_log_vtpbw - grand_vtpbw)^2)) / (N - 1)
    var_ratio <- (sum((d$n - 1) * d$var_log_ratio) + sum(d$n * (d$mean_log_ratio - grand_ratio)^2)) / (N - 1)
    cov_vr <- (sum((d$n - 1) * d$cov_log_vtpbw_ratio) +
                 sum(d$n * (d$mean_log_vtpbw - grand_vtpbw) * (d$mean_log_ratio - grand_ratio))) / (N - 1)
    total <- var_vtpbw + var_ratio + 2 * cov_vr
    tibble(n = N, var_log_vtpfvc = total, share_clinician = var_vtpbw / total,
           share_missizing = var_ratio / total, share_covariance = 2 * cov_vr / total)
  }
  # A group of 1 to 9 patients at a site has its n masked and its moments blanked, so it
  # carries nothing to pool; it is left out of that group's pooled moments.
  dose_moments <- dose_moments %>% mutate(n = masked_count(n))
  dropped <- dose_moments %>% filter(is.na(n) | is.na(var_log_vtpbw))
  if (nrow(dropped)) message("Figure 2B: left out ", nrow(dropped), " site group(s) under the cell size: ",
                             paste(sprintf("%s %s=%s", dropped$site, dropped$group_type, dropped$group_value), collapse = ", "))
  dose_moments <- dose_moments %>% filter(!is.na(n), !is.na(var_log_vtpbw))
  decomposition <- bind_rows(
    dose_moments %>% select(site, group_type, group_value, n, var_log_vtpfvc, share_clinician, share_missizing, share_covariance),
    dose_moments %>% group_by(group_type, group_value) %>% group_modify(~ pool_moments(.x)) %>% ungroup() %>%
      mutate(site = "Pooled"))
  write_csv(decomposition, file.path(out_dir, "figure2b_variance_decomposition.csv"))
  fig_2b <- decomposition %>% filter(group_type == "overall") %>%
    pivot_longer(starts_with("share_"), names_to = "component", values_to = "share") %>%
    mutate(component = factor(recode(component, share_missizing = "Mis-sizing (PBW/PFVC)",
                                      share_clinician = "Clinician's dose (VT/PBW)", share_covariance = "Covariance"),
                              c("Mis-sizing (PBW/PFVC)", "Clinician's dose (VT/PBW)", "Covariance")),
           site = factor(site, c("Pooled", sort(setdiff(unique(site), "Pooled"))))) %>%
    ggplot(aes(share, fct_rev(site), fill = component)) +
    geom_col(width = 0.6) +
    geom_vline(xintercept = 0, colour = "grey30") +
    scale_fill_manual(values = c(`Mis-sizing (PBW/PFVC)` = "#D55E00", `Clinician's dose (VT/PBW)` = "#0072B2",
                                 Covariance = "#999999"), name = NULL) +
    scale_x_continuous(labels = scales::percent) +
    labs(title = "B. Where the variance in delivered strain comes from",
         subtitle = "Var(log VT/PFVC) = Var(log VT/PBW) + Var(log PBW/PFVC) + 2 Cov; inside the band",
         x = "share of the variance of log VT/PFVC", y = NULL) +
    theme(legend.position = "bottom")
  ggsave(file.path(out_dir, "figure2_delivered_strain.pdf"), wrap_elements(fig_2a) / fig_2b + plot_layout(heights = c(1.4, 1)),
         width = 13, height = 8.5)
  message("Figure 2 -> ", file.path(out_dir, "figure2_delivered_strain.pdf"))
} else message("Figure 2 skipped: no dose_vtpfvc_histograms_ or dose_variance_decomposition_ tables (04 section 4l)")

# =============================================================================
# Figure 3C: the age-matched head-to-head (pooled from the sites)
# =============================================================================
# The Crs exponent on log PFVC, log PFVC at age 25 and log PBW, each alone with an age
# spline in every model, in everyone and in women below their site's median height
# (xsec_crs_channels.R section 2), pooled by common-effect inverse variance; beside
# it the AIC difference against PBW, summed across sites (negative favours the
# alternative).
crs <- read_sites("crs_channels_estimates_")
crs_tests <- read_sites("crs_channels_tests_")
if (nrow(crs) && nrow(crs_tests)) {
  population_of <- function(x) if_else(str_detect(x, "women"), "Women below the median height", "Everyone")
  h2h <- crs %>% filter(sample == "all plateau-measured", str_detect(model, "^head-to-head.*age spline")) %>%
    mutate(population = population_of(model)) %>%
    group_by(population, exposure) %>%
    summarise(k = n(), pooled = sum(estimate / se^2) / sum(1 / se^2), se = sqrt(1 / sum(1 / se^2)), .groups = "drop") %>%
    mutate(lo = pooled - 1.96 * se, hi = pooled + 1.96 * se)
  aic <- crs_tests %>% filter(sample == "all plateau-measured", str_detect(test, "age spline"), str_detect(test, "AIC")) %>%
    mutate(population = population_of(test), exposure = str_match(test, "AIC, (.*) minus PBW")[, 2]) %>%
    group_by(population, exposure) %>% summarise(k_aic = n(), summed_delta_aic = sum(statistic), .groups = "drop")
  write_csv(left_join(h2h, aic, by = c("population", "exposure")), file.path(out_dir, "figure3c_head_to_head.csv"))
  fig_3c <- ggplot(h2h, aes(pooled, exposure, colour = exposure)) +
    geom_vline(xintercept = 1, colour = "grey30") +
    geom_pointrange(aes(xmin = lo, xmax = hi)) +
    geom_text(data = aic, aes(x = Inf, y = exposure, label = sprintf("dAIC vs PBW %+.0f", summed_delta_aic)),
              hjust = 1.05, vjust = -0.8, size = 3, colour = "grey30", inherit.aes = FALSE) +
    facet_wrap(~ population, ncol = 1) +
    scale_colour_manual(values = c(PFVC = "#0072B2", `PFVC at age 25` = "#009E73", PBW = "#D55E00"), guide = "none") +
    labs(title = "C. Which scaling does measured compliance follow, at a given age?",
         subtitle = sprintf("Crs exponent on each size measure with an age spline, pooled across %d site(s); 1 = proportional",
                            n_distinct(crs$site)),
         x = "exponent of log Crs", y = NULL)
  ggsave(file.path(out_dir, "figure3c_head_to_head.pdf"), fig_3c, width = 8, height = 5)
  message("Figure 3C -> ", file.path(out_dir, "figure3c_head_to_head.pdf"))
} else message("Figure 3C skipped: no crs_channels_estimates_ / _tests_ tables (supplement/xsec_crs_channels.R)")

message("pooled_displays complete -> ", out_dir)
