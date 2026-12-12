# =============================================================================
# Injury markers without joint models: does PBW's error against each size predict
# organ injury? (fast; preliminary)
# =============================================================================
# Run after the prep and surrogate stages (scripts 01-03 for the ventilated cohort and
# for PBWPFVC_COHORT=nosupport). The runner's stage: --stages injury_quick.
#
# Every model has the two-term form of the surrogate analysis, with log PBW and the log
# alternative size (PFVC, PFVC at 25, alveolar volume, TLC; each on the ages its
# equation covers), in the ventilated cohort while on the ventilator, to day 7:
#   markers   platelets, creatinine, OSI, CO2 clearance, compliance over time: the
#             within-patient slope of the log marker per day,
#               slope = b1 log PBW + b2 log alt + g log VT (index) + SOFA + SF [+ adjustment]
#             least squares on every measurement with a level per patient, standard
#             errors clustered by patient (injury_common.R's fit_twoterm)
#   AKI       KDIGO stage 2 or renal replacement in 7 days: Cox model of the AKI hazard
#             (death without AKI censors), same terms
# Adjustment: none, then age, sex, race and height, each alone.
# Negative control (2026-12-12): the platelet and creatinine slopes are fitted the same
# way in the no-support control (never invasively ventilated, indexed at its first
# hypoxemic room-air / cannula row after ICU admission; followed to escalation or day 7),
# without the tidal-volume term. No tidal volume, so no strain: gamma should be 0 there.
# gamma = -b2 is the effect of lambda = log(PBW / alt) at a fixed PBW. Reported per 0.1
# log units of lambda, in the direction of injury (a falling platelet count and a
# falling compliance count as injury), with an E-value:
#   slopes  standardised by the SD of the patients' own slopes, RR ~ exp(0.91 d)
#   AKI     HR per 0.1, RR ~ sqrt(HR) (AKI is not rare)
# No joint model: these slopes ignore informative dropout (extubation and death), which
# in simulation shrinks the size of the effect by about 15-20%; read them as detection.
#
# Outputs (final/surrogate/, masked when written: counts under min_cell_size read "<10"):
#   injury_quick_<site>.csv          every coefficient, E-values, n
#   injury_quick_panels_<site>.csv   patients and measurements per marker
#   injury_quick_fig_<site>.png      the forest plot, in the style of the mortality figure
# Settings: PBWPFVC_INJURY_MARKERS (the runner's --markers) or PBWPFVC_INJURY_QUICK_MARKERS
#   (default platelets,creatinine,osi,co2,compliance,aki; the first set wins)
#   PBWPFVC_WORKERS (the runner's --workers): fits in that many separate R processes
#   (parallel_common.R); default min(4, physical cores - 1)
# Usage: uvr run code/supplement/injury_quick.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(arrow) })
source("utils/config.R")
source(here::here("code", "20_biotrauma_grid.R"))
source(here::here("code", "supplement", "causal_common.R"))
source(here::here("code", "supplement", "surrogate_common.R"))   # masking, E-values
source(here::here("code", "supplement", "injury_common.R"))
source(here::here("code", "supplement", "parallel_common.R"))

t_start <- Sys.time()
site <- config$site_name
out_dir <- final_dir_for("surrogate")
min_cell <- suppressWarnings(as.integer(config$min_cell_size %||% MIN_CELL)); if (is.na(min_cell)) min_cell <- MIN_CELL
write_out <- function(x, name) {
  x <- assert_export_safe(mask_export(x %>% mutate(site = site, .before = 1), min_cell), min_cell, name)
  readr::write_csv(x, file.path(out_dir, paste0("injury_quick", name, "_", site, ".csv"))); invisible(x)
}
markers <- trimws(strsplit(Sys.getenv("PBWPFVC_INJURY_MARKERS", Sys.getenv("PBWPFVC_INJURY_QUICK_MARKERS", "platelets,creatinine,osi,co2,compliance,aki")), ",")[[1]])
LABELS <- c(platelets = "Platelets (fall)", creatinine = "Creatinine (rise)", osi = "OSI (rise)",
            co2 = "CO2 clearance (rise)", compliance = "Compliance (fall)", aki = "AKI (KDIGO 2 / RRT)")
ADJ <- c(unadjusted = "none", free_age = "age", free_sex = "sex", free_race = "race", free_height = "height")
alts <- names(INJURY_CANDIDATES)
designs <- causal_designs(TRUE) %>% filter(design %in% names(ADJ)) %>% mutate(arm = "ventilated")   # on the ventilator
# the same designs in the no-support control, without the dose term
NEG_CONTROL_MARKERS <- c("platelets", "creatinine")
designs_ctrl <- designs %>% mutate(arms = list("no support"), formula = sub(" + lv_on", "", formula, fixed = TRUE),
                                   arm = "no-support control")

patients <- as.data.frame(load_causal_patients(config))
message("injury_quick [", site, "]: ", sum(patients$vent == 1), " ventilated patients")

# the SD of the patients' own slopes of the log marker on the ventilator (the scale of d)
slope_sd <- function(panel) {
  on <- panel[panel$phase == "on" & is.finite(panel$y), c("id", "t", "y")]
  s <- on %>% group_by(id) %>% filter(n() >= 2, diff(range(t)) > 0) %>%
    summarise(b = stats::cov(t, y) / stats::var(t), .groups = "drop")
  stats::sd(s$b)
}

# one job per marker and alternative size: every adjustment design for that pair
fit_slopes <- function(job) {
  pa <- with_alt(job$patients, job$a)
  dplyr::bind_rows(lapply(seq_len(nrow(job$designs)), function(i) {
    f <- fit_twoterm(job$designs[i, ], pa, job$panel, "gaussian")
    dplyr::transmute(f, marker = job$m, arm = job$designs$arm[i], alt = job$a, adjustment = job$adj[[job$designs$design[i]]], n = n_patients,
      b1, se_b1, b2, se_b2, gamma = -job$sign * b2, se_gamma = se_b2, scale = "slope of log marker per day", sigma = job$sigma)
  }))
}
fit_aki <- function(job) {
  st <- with_alt(job$states, job$a)
  dplyr::bind_rows(lapply(seq_len(nrow(job$designs)), function(i) {
    f <- fit_aki_twoterm(job$designs[i, ], st, "injury")
    dplyr::transmute(f, marker = "aki", arm = "ventilated", alt = job$a, adjustment = job$adj[[job$designs$design[i]]], n = n_patients,
      n_events, b1, se_b1, b2, se_b2, gamma = -b2, se_gamma = se_b2, scale = "log hazard of AKI", sigma = NA_real_)
  }))
}

jobs <- list(); panels <- list()
for (m in intersect(markers, c("platelets", "creatinine", "osi", "co2", "compliance"))) {
  panel <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
  if (is.null(panel) || !nrow(panel)) next
  sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
  vent_on <- panel$phase == "on" & panel$id %in% patients$id[patients$vent == 1]
  panels[[m]] <- tibble(marker = m, arm = "ventilated", n_patients = n_distinct(panel$id[vent_on]), n_measurements = sum(vent_on))
  sig <- slope_sd(panel[vent_on, , drop = FALSE])
  for (a in alts) jobs[[length(jobs) + 1]] <- list(kind = "slope", m = m, a = a, sign = sign, sigma = sig, panel = panel,
                                                   patients = patients, designs = designs, adj = ADJ)
  message("  ", m, ": ", sum(vent_on), " measurements on the ventilator")
  if (m %in% NEG_CONTROL_MARKERS && any(patients$vent == 0)) {
    ctrl_on <- panel$phase == "on" & panel$id %in% patients$id[patients$vent == 0]
    panels[[paste0(m, "_control")]] <- tibble(marker = m, arm = "no-support control", n_patients = n_distinct(panel$id[ctrl_on]),
                                              n_measurements = sum(ctrl_on))
    sig_c <- slope_sd(panel[ctrl_on, , drop = FALSE])
    for (a in alts) jobs[[length(jobs) + 1]] <- list(kind = "slope", m = m, a = a, sign = sign, sigma = sig_c, panel = panel,
                                                     patients = patients, designs = designs_ctrl, adj = ADJ)
    message("  ", m, ": ", sum(ctrl_on), " measurements in the no-support control (negative control)")
  }
}
if ("aki" %in% markers) {
  states <- tryCatch(illness_death_states(patients, load_injury_times(config, patients, "creatinine")),
                     error = function(e) { message("  aki: ", conditionMessage(e)); NULL })
  if (!is.null(states)) {
    panels[["aki"]] <- tibble(marker = "aki", arm = "ventilated", n_patients = sum(states$eligible & states$arm == "ventilated", na.rm = TRUE),
                              n_measurements = NA_integer_)
    for (a in alts) jobs[[length(jobs) + 1]] <- list(kind = "aki", a = a, states = states, designs = designs, adj = ADJ)
  }
}

# the fits, in separate R processes; each worker loads the same helpers
workers <- min(pbwpfvc_workers(), length(jobs))
t0 <- Sys.time()
cl <- start_pbwpfvc_cluster(workers, c("dplyr", "tidyr", "purrr", "arrow"), c("fit_slopes", "fit_aki"))
if (!is.null(cl)) parallel::clusterEvalQ(cl, {
  suppressMessages({ source("utils/config.R"); source(here::here("code", "20_biotrauma_grid.R"))
    source(here::here("code", "supplement", "causal_common.R")); source(here::here("code", "supplement", "surrogate_common.R"))
    source(here::here("code", "supplement", "injury_common.R")) }); NULL })
rows <- tryCatch(pbwpfvc_map(cl, jobs, function(job) if (job$kind == "aki") fit_aki(job) else fit_slopes(job)),
                 finally = if (!is.null(cl)) parallel::stopCluster(cl))
message("  ", length(jobs), " fit sets on ", workers, " worker(s) in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")

res <- bind_rows(rows)
ev <- purrr::pmap_dfr(res, function(gamma, se_gamma, sigma, marker, ...) {
  if (!is.finite(gamma) || !is.finite(se_gamma)) return(tibble(rr_01 = NA_real_, e_01 = NA_real_, e_01_ci = NA_real_))
  r <- if (marker == "aki") approx_rr(gamma, se_gamma, 0.1, "binomial") else approx_rr(gamma, se_gamma, 0.1, "gaussian", sigma)
  e <- evalue_with_ci(r[["rr"]], r[["lo"]], r[["hi"]])
  tibble(rr_01 = r[["rr"]], e_01 = e$e_est, e_01_ci = e$e_ci)
})
res <- bind_cols(res, ev) %>% mutate(effect_01 = 0.1 * gamma, lo_01 = 0.1 * (gamma - 1.96 * se_gamma), hi_01 = 0.1 * (gamma + 1.96 * se_gamma),
                                     p_gamma = 2 * stats::pnorm(-abs(gamma / se_gamma)))
write_out(res, "")
write_out(bind_rows(panels), "_panels")

size_label <- function(x) dplyr::recode(x, !!!SURROGATE_SIZES)
# the control rows sit beside their marker as a column of their own
CTRL_LABELS <- setNames(paste0(LABELS[NEG_CONTROL_MARKERS], "\nnegative control: no-support"), NEG_CONTROL_MARKERS)
PANEL_LEVELS <- unlist(lapply(names(LABELS), function(m) c(LABELS[[m]], if (m %in% NEG_CONTROL_MARKERS) CTRL_LABELS[[m]])))
pd <- res %>% filter(is.finite(effect_01)) %>%
  mutate(marker = factor(ifelse(arm == "ventilated", LABELS[marker], CTRL_LABELS[marker]), levels = PANEL_LEVELS), alt = factor(size_label(alt), levels = size_label(alts)),
         adjustment = factor(adjustment, levels = rev(unname(ADJ))),
         # AKI on the hazard-ratio scale, the slopes as the change in the daily slope (x 100: % per day)
         est = ifelse(marker == LABELS[["aki"]], exp(effect_01), 100 * effect_01),
         lo = ifelse(marker == LABELS[["aki"]], exp(lo_01), 100 * lo_01), hi = ifelse(marker == LABELS[["aki"]], exp(hi_01), 100 * hi_01),
         ref = ifelse(marker == LABELS[["aki"]], 1, 0), lab = sprintf("E=%.2f (CI %.2f)", e_01, e_01_ci))
p <- ggplot(pd, aes(x = est, y = adjustment, xmin = lo, xmax = hi)) +
  geom_vline(aes(xintercept = ref), colour = "grey50") + geom_pointrange(size = 0.25) +
  geom_text(aes(label = lab), vjust = -0.8, size = 2.2) +
  facet_grid(alt ~ marker, scales = "free_x") +   # each marker its own x scale
  labs(x = "per 0.1 log units of lambda at a fixed PBW, toward injury (95% CI). Markers: change in the daily slope of the log marker (% per day). AKI: hazard ratio",
       y = "adjustment", title = "Organ injury: does PBW's error against each size predict injury? (no joint model; preliminary)",
       subtitle = paste("Ventilated patients, on the ventilator to day 7. Right of the line = more injury where PBW over-states this size. E-value for the point estimate (and CI).",
                        "Negative-control columns: never-ventilated, hypoxemic no-support control (no tidal volume, so no strain), to escalation or day 7.", sep = "\n")) +
  theme_bw(base_size = 9)
ggsave(file.path(out_dir, paste0("injury_quick_fig_", site, ".png")), p, width = 21, height = 11, dpi = 150)
message("injury_quick [", site, "]: done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min -> ", out_dir)
