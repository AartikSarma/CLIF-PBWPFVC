# =============================================================================
# Injury surrogate analysis at a site: which lung size predicts organ injury?
# =============================================================================
# Plan: code/supplement/INJURY_SURROGATE_PLAN.md. Run after scripts 01-03 for the
# ventilated cohort and for PBWPFVC_COHORT=nosupport (the causal designs read both).
# The same code runs on real and synthetic sites (injury_sim.R calls the same
# functions in injury_common.R for its synthetic sites).
#
# For each outcome (platelets, creatinine, any vasopressor, OSI, CO2 clearance,
# compliance over time) and each candidate size (PFVC, PFVC at 25, alveolar volume,
# TLC; each on the ages its equation covers):
#   designs   PR #52's longitudinal designs, lambda gradient, VT/PBW held and dropped
#   rule      PR #52's decision rule (outcomes with a no-support control)
#   twoterm   slope = g log VT + b1 log PBW + b2 log alt: alt carries the strain effect
#             if b1 = 0 and b2 = -beta
#   h2h       every pair of candidates in one slope model, with the identifiability floor
# and for AKI (KDIGO stage 2 or RRT) the two-term exposure on the AKI and
# death-without-AKI hazards.
#
# Outputs (final/surrogate/, masked for export when written: counts under the cell size
# read "<10", and a check refuses an unmasked count):
#   injury_panels_<site>.csv    patients and measurements per outcome, arm and phase
#   injury_designs_<site>.csv, injury_rule_<site>.csv, injury_twoterm_<site>.csv,
#   injury_h2h_<site>.csv, injury_aki_<site>.csv, injury_identifiability_<site>.csv
# Settings: PBWPFVC_INJURY_OUTCOMES (default all six).
# =============================================================================

# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(arrow) })
source("utils/config.R")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "lib", "surrogate_common.R"))   # masking
source(here::here("code", "lib", "injury_common.R"))

site <- config$site_name
out_dir <- final_dir_for("surrogate")
min_cell <- suppressWarnings(as.integer(config$min_cell_size %||% MIN_CELL)); if (is.na(min_cell)) min_cell <- MIN_CELL
write_out <- function(x, name) {
  x <- assert_export_safe(mask_export(x %>% mutate(site = site, .before = 1), min_cell), min_cell, name)
  readr::write_csv(x, file.path(out_dir, paste0("injury_", name, "_", site, ".csv"))); invisible(x)
}
outcomes <- strsplit(Sys.getenv("PBWPFVC_INJURY_OUTCOMES", paste(INJURY_OUTCOMES$marker, collapse = ",")), ",")[[1]]
stopifnot(all(outcomes %in% INJURY_OUTCOMES$marker))

patients <- as.data.frame(load_causal_patients(config))
message("injury_analysis [", site, "]: ", sum(patients$vent == 1), " ventilated, ", sum(patients$vent == 0), " no-support patients")

# identifiability: what is left of each candidate's lambda after each freed input (no outcome)
v <- patients[patients$vent == 1, ]
idf <- purrr::map_dfr(names(INJURY_CANDIDATES), function(a) {
  x <- v[[INJURY_CANDIDATES[[a]]]]; ok <- !is.na(x); vv <- v[ok, ]; x <- x[ok]
  ctl <- c(none = "1", age = "splines::ns(age10, 4)", sex = "sex_category", race = "race_category", height = "splines::ns(height_cm, 3)")
  tibble(alt = a, n_patients = length(x), freed = names(ctl),
         sd_lambda = vapply(ctl, function(r) sd(resid(lm(as.formula(paste("x ~", r)), data = vv))), numeric(1)))
})
write_out(idf, "identifiability")

panels <- list(); res <- list()
for (m in outcomes) {
  t0 <- Sys.time()
  panel <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
  if (is.null(panel) || !nrow(panel)) next
  arm <- patients$arm[match(panel$id, patients$id)]
  panels[[m]] <- tibble(marker = m, arm = arm, phase = panel$phase, id = panel$id) %>%
    group_by(marker, arm, phase) %>% summarise(n_patients = n_distinct(id), n_measurements = n(), .groups = "drop")
  res[[m]] <- analyse_injury_outcome(patients, panel, m)
  message("  ", m, ": ", nrow(panel), " measurements, ", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")
}
write_out(bind_rows(panels), "panels")
for (tab in c("designs", "rule", "twoterm", "h2h")) write_out(bind_rows(lapply(res, `[[`, tab)), tab)

if ("creatinine" %in% outcomes) {
  states <- illness_death_states(patients, load_injury_times(config, patients, "creatinine"))
  write_out(analyse_aki(patients, states), "aki")
}
message("injury_analysis [", site, "]: done -> ", out_dir)
