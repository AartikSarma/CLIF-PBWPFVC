# injury_sim_decompose.R: where the attenuation of the injury simulation comes from
# (INJURY_SYNTHETIC_READING.md, amendment 2). Diagnostic, synthetic CLIF only.
#
# The 5x grid reads b2 at 0.78-0.86 of each design's own estimand for OSI, CO2 clearance,
# compliance and creatinine, and at 0.99 for platelets. Each design is linear in the
# outcome, so b2 fitted to y is the sum of b2 fitted to each part of y on the same rows:
# the strain part (c_vent, the own estimand when no confounder is planted) and the rest,
# whose b2 is the bias. The generator emits the parts with PBWPFVC_SIM_COMPONENTS=1.
# Also: how follow-up on the ventilator differs by the planted exposure (PFVC tertile).
#
# Runs the strain_pfvc cell on site A, PBWPFVC_DECOMP_REPS replicates (default 6) per
# outcome, at PBWPFVC_INJURY_SIZE (default 5) with acute creatinine rises; honours
# PBWPFVC_SIM_BASE_OVERRIDE. Writes injury_sim_decompose<tag>.csv and
# injury_sim_followup<tag>.csv to results/All sites/surrogate/injury_sim_decompose/.
#   uvr run code/supplement/injury_sim_decompose.R
# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
rm(list = ls())
Sys.setenv(PBWPFVC_SIM_COMPONENTS = "1")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(arrow); library(readr) })
source("utils/config.R")
if (!identical(config$base_site, "synthetic_clif")) stop("injury_sim_decompose.R runs on synthetic CLIF only.")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "dev", "causal_generator.R"))
source(here::here("code", "lib", "surrogate_common.R"))
source(here::here("code", "lib", "injury_common.R"))

REPS <- as.integer(Sys.getenv("PBWPFVC_DECOMP_REPS", "6"))
SIZE <- as.integer(Sys.getenv("PBWPFVC_INJURY_SIZE", "5"))
OUTCOMES <- strsplit(Sys.getenv("PBWPFVC_INJURY_OUTCOMES", "platelets,creatinine,osi,co2,compliance"), ",")[[1]]
OVERRIDE <- Sys.getenv("PBWPFVC_SIM_BASE_OVERRIDE", "")
# a candidate fix, applied to the panel before fitting (the own estimand uses the same rows):
# "all" (as analysed), "window3" (on-ventilator draws to day 3 only), "daily" (one draw per
# patient-phase-day, the first), "window3_daily" (both)
PANEL <- Sys.getenv("PBWPFVC_DECOMP_PANEL", "all"); stopifnot(PANEL %in% c("all", "window3", "daily", "window3_daily"))
CELL <- Sys.getenv("PBWPFVC_DECOMP_CELL", "strain_pfvc"); stopifnot(CELL %in% c("strain_pfvc", "null"))
TAG <- if (nzchar(OVERRIDE)) paste0("_dbg_", gsub("[^a-z0-9]+", "", gsub("=", "", gsub(",", "_", OVERRIDE)))) else ""
TAG <- paste0(TAG, if (PANEL != "all") paste0("_", PANEL), if (CELL != "strain_pfvc") paste0("_", CELL))
shape_panel <- function(panel) {
  if (grepl("window3", PANEL)) panel <- panel[!(panel$phase == "on" & panel$t > 3), , drop = FALSE]
  if (grepl("daily", PANEL)) { panel <- panel[order(panel$id, panel$t), , drop = FALSE]
    panel <- panel[!duplicated(paste(panel$id, panel$phase, floor(panel$t))), , drop = FALSE] }
  complete_phases(panel)
}
EFFECT <- 0.15; SEED <- 20261130L                 # as injury_sim.R
MAIN <- c(platelets = "control_did", creatinine = "control_did", osi = "free_age", co2 = "free_age", compliance = "free_age")
PARTS <- c("y", "y_strain", "c_level", "c_mean", "c_slope", "c_curve", "c_vent", "c_acute", "c_ar", "c_err")
out_dir <- file.path(config$results_directory, "All sites", "surrogate", "injury_sim_decompose")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

base <- as.data.frame(load_causal_patients(config))
site <- base[rep(seq_len(nrow(base)), SIZE), , drop = FALSE]     # site A, as injury_sim.R enlarges it
site$id <- sprintf("synth_A-x%d-%06d", SIZE, seq_len(nrow(site))); site$patient_id <- site$id; rownames(site) <- NULL

dec <- list(); fol <- list()
for (marker in OUTCOMES) {
  m <- INJURY_OUTCOMES[INJURY_OUTCOMES$marker == marker, ]; sign <- m$sign
  panel_raw <- as.data.frame(load_injury_outcome(config, base, marker, complete = FALSE))
  calib <- tune_generator(base, calibrate_site(base, panel_raw, complete_phases(panel_raw)), "realistic", sign, SEED)
  if (marker == "creatinine") {
    nat <- illness_death_states(base, load_injury_times(config, base, "creatinine"), horizon = ON_DAYS)
    target <- vapply(c("ventilated", "no support"), function(a)
      sum(transition_rows(nat[nat$arm == a, , drop = FALSE], "injury")$event) / sum(nat$eligible & nat$arm == a), 0)
    calib <- calibrate_acute(base, calib, target, sign, SEED)
  }
  sc <- if (CELL == "null") scenario() else scenario(beta = sign * EFFECT, denominator = INJURY_GENERATOR[["pfvc"]])
  design <- injury_designs(marker, TRUE, "twoterm") %>% filter(design == MAIN[[marker]])
  P <- site[!is.na(site[[INJURY_CANDIDATES[["pfvc"]]]]), , drop = FALSE]
  for (r in seq_len(REPS)) {
    sim <- simulate_site(P, calib, sc, sign, SEED + 1000L * r)
    panel <- sim$panel
    if (!m$control) panel <- panel[panel$phase == "on" & panel$id %in% sim$patients$id[sim$patients$vent == 1], , drop = FALSE]
    panel <- shape_panel(panel)
    pa <- with_alt(sim$patients, "pfvc")
    dec[[length(dec) + 1]] <- bind_rows(lapply(PARTS, function(col)
      fit_twoterm(design, pa, panel, column = col) %>% transmute(marker, rep = r, part = col, b2)))
    # follow-up on the ventilator by the planted exposure
    v <- pa[pa$vent == 1, , drop = FALSE]
    v$tert <- dplyr::ntile(v$ldisc, 3)
    on <- sim$panel[sim$panel$phase == "on", , drop = FALSE] %>% group_by(id) %>%
      summarise(draws = n(), span = max(t) - min(t), last = max(t), .groups = "drop")
    fol[[length(fol) + 1]] <- v %>% select(id, tert, t_off_d, death_d) %>% left_join(on, by = "id") %>%
      group_by(tert) %>% summarise(marker = marker, rep = r, n = n(), with_on = mean(!is.na(draws)),
        draws = mean(draws, na.rm = TRUE), span = mean(span, na.rm = TRUE), last = mean(last, na.rm = TRUE),
        off_by_7 = mean(!is.na(t_off_d) & t_off_d <= ON_DAYS), died = mean(!is.na(death_d)), .groups = "drop")
    message(marker, " rep ", r, " done")
  }
}
dec <- bind_rows(dec); fol <- bind_rows(fol)
dec_sum <- dec %>% group_by(marker, part) %>% summarise(reps = n(), se = sd(b2) / sqrt(n()), b2 = mean(b2), .groups = "drop")
fol_sum <- fol %>% group_by(marker, tert) %>% summarise(across(c(n, with_on, draws, span, last, off_by_7, died), mean), .groups = "drop")
write_csv(dec, file.path(out_dir, paste0("injury_sim_decompose", TAG, "_reps.csv")))
write_csv(dec_sum, file.path(out_dir, paste0("injury_sim_decompose", TAG, ".csv")))
write_csv(fol_sum, file.path(out_dir, paste0("injury_sim_followup", TAG, ".csv")))
print(as.data.frame(dec_sum %>% mutate(across(c(b2, se), ~ round(.x, 4)))), row.names = FALSE)
print(as.data.frame(fol_sum %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
