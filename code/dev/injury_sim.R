# =============================================================================
# Injury surrogate simulation: planted truths on three synthetic sites
# =============================================================================
# Plan: INJURY_SURROGATE_PLAN.md, section 4. Synthetic CLIF only. PR #52's generator
# (causal_generator.R), calibrated to each outcome's sampling and noise, plants strain
# on one candidate size at a time (PFVC, PFVC at 25, alveolar volume, TLC; PBW is
# never a truth), or one of PR #52's negative and inseparable paths. Each replicate is
# analysed by analyse_injury_outcome(), the code the real-site script runs.
#
# Stages (PBWPFVC_INJURY_STAGES):
#   grid      every scenario at site A, PBWPFVC_INJURY_REPS replicates
#   sites     sites A, B and C: the null and strain on each candidate, the same replicates
#             (B and C reuse A's grid replicates for A)
#   observed  one replicate per site of the PFVC-planted world and of the null world,
#             written as that site's injury_* files (results/<site>_pfvc and _native),
#             masked like a real site's, for the report's per-site and pooled readings
# Sites (as in PR #53): A the base cohort; B older, more Black patients, shorter, VT from
# a fixed menu; C younger, VT at 6 mL/kg PBW drifting with severity. Each is the base
# cohort resampled with weights, with new ids.
#
# Outputs (<results>/All sites/surrogate/injury_sim/):
#   injury_sim_scenarios.csv, injury_sim_operating.csv (each design's injury rate),
#   injury_sim_rule.csv, injury_sim_twoterm.csv, injury_sim_h2h.csv, injury_sim_aki.csv,
#   injury_sim_timing.csv; checkpoints per outcome, site and stage.
# Settings: PBWPFVC_INJURY_REPS (100), PBWPFVC_INJURY_OUTCOMES (the simulated five),
#   PBWPFVC_INJURY_STAGES (grid,sites,observed), PBWPFVC_CAUSAL_WORKERS (4),
#   PBWPFVC_INJURY_RESUME (1).
# Amendment 1 (INJURY_SURROGATE_PLAN.md):
#   PBWPFVC_INJURY_SIZE (1)    every site's patients resampled this many times, new ids;
#                              the generator is still calibrated on the original patients
#   PBWPFVC_INJURY_ACUTE (0)   1: creatinine gets acute rises calibrated to native 7-day
#                              KDIGO-2 incidence per cohort (calibrate_acute)
#   PBWPFVC_INJURY_CELLS (all) "plain": the null and the five plain strain cells only; "pfvc": null and strain_pfvc
#   PBWPFVC_SIM_BASE_OVERRIDE (unset) diagnostic realistic-base parameters, e.g. "ar_share=0"
#   Outputs, checkpoints and observed-site folders carry a suffix (_x<k>, _acute) whenever
#   these differ from the defaults, so earlier runs are kept.
# =============================================================================

# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
rm(list = ls())
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(arrow); library(readr) })
source("utils/config.R")
if (!identical(config$base_site, "synthetic_clif")) stop("injury_sim.R runs on synthetic CLIF only.")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "dev", "causal_generator.R"))
source(here::here("code", "lib", "surrogate_common.R"))
source(here::here("code", "lib", "injury_common.R"))

env_list <- function(v, d) strsplit(Sys.getenv(v, d), ",")[[1]]
REPS <- as.integer(Sys.getenv("PBWPFVC_INJURY_REPS", "100"))
OUTCOMES <- env_list("PBWPFVC_INJURY_OUTCOMES", paste(INJURY_OUTCOMES$marker[INJURY_OUTCOMES$simulate], collapse = ","))
STAGES <- env_list("PBWPFVC_INJURY_STAGES", "grid,sites,observed")
WORKERS <- as.integer(Sys.getenv("PBWPFVC_CAUSAL_WORKERS", "4"))
RESUME <- Sys.getenv("PBWPFVC_INJURY_RESUME", "1") == "1"
EFFECT <- 0.15                 # beta per log unit of VT / true size, in the direction of injury (PR #52's size)
SEED <- 20261130L
ARM_SCALE <- 0.3
SITES <- c("synth_A", "synth_B", "synth_C")
SIZE <- as.integer(Sys.getenv("PBWPFVC_INJURY_SIZE", "1")); stopifnot(SIZE >= 1)
ACUTE <- Sys.getenv("PBWPFVC_INJURY_ACUTE", "0") == "1"
CELLS <- Sys.getenv("PBWPFVC_INJURY_CELLS", "all"); stopifnot(CELLS %in% c("all", "plain", "pfvc"))
OVERRIDE <- Sys.getenv("PBWPFVC_SIM_BASE_OVERRIDE", "")    # diagnostic: realistic-base parameters (causal_generator.R)
RUN_TAG <- paste0(if (SIZE > 1) paste0("_x", SIZE) else "", if (ACUTE) "_acute" else "", if (CELLS != "all") paste0("_", CELLS) else "",
                  if (nzchar(OVERRIDE)) paste0("_dbg_", gsub("[^a-z0-9]+", "", gsub("=", "", gsub(",", "_", OVERRIDE)))) else "")
out_dir <- file.path(config$results_directory, "All sites", "surrogate", paste0("injury_sim", RUN_TAG))
ckpt_dir <- file.path(out_dir, "checkpoints"); dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)
CANDS <- names(INJURY_CANDIDATES)

base <- as.data.frame(load_causal_patients(config))
message("base: ", sum(base$vent == 1), " ventilated, ", sum(base$vent == 0), " no support")

# ---- Sites ---------------------------------------------------------------------------
# SIZE copies of every patient (amendment 1), new ids; outcomes are redrawn per patient,
# so copies share covariates but not trajectories or events
enlarge <- function(q, site) {
  if (SIZE == 1) return(q)
  q <- q[rep(seq_len(nrow(q)), SIZE), , drop = FALSE]
  q$id <- sprintf("%s-x%d-%06d", site, SIZE, seq_len(nrow(q))); q$patient_id <- q$id
  rownames(q) <- NULL; q
}
make_injury_site <- function(p, site, seed) {
  set.seed(seed)
  if (site == "synth_A") return(enlarge(p, site))
  black <- p$race_category == "BLACK"
  w <- switch(site, synth_B = exp(0.3 * (p$age10 - 6.2)) * (1 + 1.5 * black) * exp(-0.04 * (p$height_cm - 170)),
              synth_C = exp(-0.3 * (p$age10 - 6.2)))
  pick <- unlist(lapply(c(1, 0), function(vv) { i <- which(p$vent == vv); i[sample.int(length(i), length(i), TRUE, w[i] / sum(w[i]))] }))
  q <- p[pick, , drop = FALSE]; q$id <- sprintf("%s-%05d", site, seq_len(nrow(q))); q$patient_id <- q$id
  v <- q$vent == 1
  vt <- q$vtpbw * q$pbw
  if (site == "synth_B") vt <- ifelse(q$sex_category == "Male", ifelse(q$height_cm >= 175, 500, 450), ifelse(q$height_cm >= 165, 450, 400))
  if (site == "synth_C") vt <- 10 * round(q$pbw * pmin(pmax(6 - 0.4 * q$sf_z, 5), 8) / 10)
  q$vtpbw <- ifelse(v, vt / q$pbw, NA_real_)
  q$lv0 <- ifelse(v, log(q$vtpbw) - mean(log(q$vtpbw[v])), 0)
  enlarge(q, site)
}
site_patients <- setNames(lapply(seq_along(SITES), function(i) make_injury_site(base, SITES[i], SEED + i)), SITES)

# ---- Scenarios (PR #52's, with the five candidates) ----------------------------------
scenario_table <- function(patients, beta) {
  # sized on the patients the index covers (TLC stops at 80)
  size <- function(index) {
    col <- c(tlc = "ldisc_tlc", va = "ldisc_va")[index]
    pp <- if (is.na(col)) patients else patients[!is.na(patients[[col]]), , drop = FALSE]
    vv <- pp$vent == 1; a <- confounding_index(pp, index)[vv]; l <- pp$ldisc[vv]
    beta * sd(l) / sd(a) * sign(cov(l, a)) }
  rows <- list()
  # range: the candidate whose valid ages the world keeps (TLC: to 80)
  add <- function(name, truth, kind, sc, range = if (truth %in% CANDS) truth else "pva")
    rows[[length(rows) + 1]] <<- tibble(scenario = name, truth = truth, kind = kind, range = range, params = list(sc))
  add("null", "none", "negative", scenario())
  add("age_everywhere", "none", "negative", scenario(d_all = size("age")))
  add("age_sicker", "none", "negative", scenario(d_all = size("age"), arm_scale = ARM_SCALE))
  add("age_ventilation", "none", "negative", scenario(d_vent = size("age")))
  add("sex_ventilation", "none", "negative", scenario(index = "sex", d_vent = size("sex")))
  add("black_ventilation", "none", "negative", scenario(index = "black", d_vent = size("black")))
  add("height_ventilation", "none", "negative", scenario(index = "height", d_vent = size("height")))
  add("vt_by_severity", "none", "negative", scenario(vt_model = "indication"))
  for (a in CANDS) add(paste0(a, "_ventilation"), "none", "inseparable",
                       scenario(index = INJURY_INDEX[[a]], d_vent = size(INJURY_INDEX[[a]])), range = a)
  for (a in CANDS) {
    add(paste0("strain_", a), a, "positive", scenario(beta = beta, denominator = INJURY_GENERATOR[[a]]))
    add(paste0("strain_", a, " + age_everywhere"), a, "positive", scenario(beta = beta, denominator = INJURY_GENERATOR[[a]], d_all = size("age")))
    add(paste0("strain_", a, " + vt_by_severity"), a, "positive", scenario(beta = beta, denominator = INJURY_GENERATOR[[a]], vt_model = "indication"))
  }
  out <- bind_rows(rows) %>% mutate(cell = row_number(), .before = 1)
  if (CELLS == "plain") out <- out %>% filter(scenario == "null" | grepl("^strain_[a-z0-9_]+$", scenario)) %>%
    mutate(cell = row_number())          # jobs index cells by position
  if (CELLS == "pfvc") out <- out %>% filter(scenario %in% c("null", "strain_pfvc")) %>% mutate(cell = row_number())
  out
}

# ---- One replicate ------------------------------------------------------------------------
# The world: a truth undefined for a patient (TLC above 80) leaves them out.
world <- function(patients, range) patients[!is.na(patients[[INJURY_CANDIDATES[[range]]]]), , drop = FALSE]
one_replicate <- function(marker, sc, range, calib, sign, seed, patients, with_aki = FALSE) {
  P <- world(patients, range)
  sim <- simulate_site(P, calib, sc, sign, seed)
  panel <- sim$panel
  if (!INJURY_OUTCOMES$control[INJURY_OUTCOMES$marker == marker]) {     # outcomes that exist on the ventilator only
    vent_ids <- sim$patients$id[sim$patients$vent == 1]
    panel <- panel[panel$phase == "on" & panel$id %in% vent_ids, , drop = FALSE]
  }
  res <- analyse_injury_outcome(sim$patients, panel, marker)
  # each two-term fit's own estimand: the same design fitted to the planted strain alone
  two <- injury_designs(marker, TRUE, "twoterm")
  res$twoterm_truth <- bind_rows(lapply(CANDS, function(a) bind_rows(lapply(seq_len(nrow(two)), function(i)
    fit_twoterm(two[i, ], with_alt(sim$patients, a), panel, column = "y_strain") %>% transmute(alt = a, design, b1_truth = b1, b2_truth = b2)))))
  if (with_aki) {
    values <- rbind(data.frame(id = sim$patients$id, t = 0, value = exp(sim$patients$level0)),
                    data.frame(id = sim$panel$id, t = sim$panel$t, value = exp(sim$panel$y)))
    states <- illness_death_states(sim$patients, load_injury_times(NULL, sim$patients, "creatinine", values = values, rrt = tibble(id = character(), t = numeric())), horizon = ON_DAYS)
    res$aki <- analyse_aki(sim$patients, states) %>% filter(vtpbw == "held", transition == "injury")
  }
  res
}

cluster <- start_workers(WORKERS)
run_jobs <- function(jobs, fun) if (is.null(cluster)) lapply(jobs, fun) else parallel::parLapplyLB(cluster, jobs, fun, chunk.size = 2)
checkpoint <- function(key, expr) {
  path <- file.path(ckpt_dir, paste0(key, ".rds")); settings <- list(reps = REPS, seed = SEED, effect = EFFECT, size = SIZE, acute = ACUTE, cells = CELLS, override = OVERRIDE)
  if (RESUME && file.exists(path)) { s <- readRDS(path); if (identical(s$settings, settings)) { message("  ", key, ": reused"); return(s$value) } }
  value <- force(expr); saveRDS(list(settings = settings, value = value), path); value
}

# ---- Run ------------------------------------------------------------------------------------
z <- qnorm(0.975)
all <- list(operating = list(), rule = list(), twoterm = list(), h2h = list(), aki = list(), scen = list(), timing = list(), acute = list())
for (marker in OUTCOMES) {
  m <- INJURY_OUTCOMES[INJURY_OUTCOMES$marker == marker, ]; sign <- m$sign
  t_start <- Sys.time()
  panel_raw <- as.data.frame(load_injury_outcome(config, base, marker, complete = FALSE))
  calib <- tune_generator(base, calibrate_site(base, panel_raw, complete_phases(panel_raw)), "realistic", sign, SEED)
  if (ACUTE && marker == "creatinine") {
    nat <- illness_death_states(base, load_injury_times(config, base, "creatinine"), horizon = ON_DAYS)
    target <- vapply(c("ventilated", "no support"), function(a)
      sum(transition_rows(nat[nat$arm == a, , drop = FALSE], "injury")$event) / sum(nat$eligible & nat$arm == a), 0)
    calib <- calibrate_acute(base, calib, target, sign, SEED)
    message("creatinine acute rises: chance ", paste(round(calib$acute_p, 3), collapse = " / "), " (ventilated / no support); 7-day KDIGO-2 ",
            paste(sprintf("%.3f", calib$acute_check$with), collapse = " / "), " against native ", paste(sprintf("%.3f", target), collapse = " / "))
    all$acute[[marker]] <- tibble(cohort = c("ventilated", "no support"), acute_p = calib$acute_p, native = target,
                                  simulated_without = unname(calib$acute_check$without), simulated_with = unname(calib$acute_check$with))
  }
  cells <- scenario_table(base, sign * EFFECT)
  all$scen[[marker]] <- cells %>% select(-params) %>% mutate(marker = marker, .before = 1)
  message("\n", marker, ": generator tuned (", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min)")
  if (!is.null(cluster)) parallel::clusterExport(cluster, c("calib", "cells", "sign", "marker", "site_patients"), envir = environment())
  plan <- list()
  if ("grid" %in% STAGES) plan[["grid"]] <- expand.grid(site = "synth_A", cell = cells$cell, rep = seq_len(REPS), stringsAsFactors = FALSE)
  if ("sites" %in% STAGES) plan[["sites"]] <- expand.grid(site = c("synth_B", "synth_C"), cell = cells$cell[cells$scenario == "null" | grepl("^strain_[a-z0-9_]+$", cells$scenario)],
                                                       rep = seq_len(REPS), stringsAsFactors = FALSE)
  for (stage in names(plan)) {
    jobs <- plan[[stage]]
    t0 <- Sys.time()
    out <- checkpoint(paste(marker, stage, sep = "_"), {
      res <- run_jobs(split(jobs, seq_len(nrow(jobs))), function(j) {
        r <- tryCatch(one_replicate(marker, cells$params[[j$cell]], cells$range[j$cell], calib, sign,
                                    SEED + 1000003L * j$cell + 7919L * match(j$site, SITES) + j$rep, site_patients[[j$site]],
                                    with_aki = marker == "creatinine"),
                      error = function(e) list(error = conditionMessage(e)))
        lapply(r, function(x) if (is.data.frame(x)) mutate(x, site = j$site, cell = j$cell, rep = j$rep) else x)
      })
      errs <- unique(unlist(lapply(res, `[[`, "error")))
      if (length(errs)) message("  ", length(errs), " distinct errors; first: ", errs[1])
      list(designs = bind_rows(lapply(res, `[[`, "designs")), rule = bind_rows(lapply(res, `[[`, "rule")),
           twoterm = bind_rows(lapply(res, `[[`, "twoterm")), truth = bind_rows(lapply(res, `[[`, "twoterm_truth")),
           h2h = bind_rows(lapply(res, `[[`, "h2h")), aki = bind_rows(lapply(res, `[[`, "aki")), n_errors = sum(lengths(lapply(res, `[[`, "error"))))
    })
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    all$timing[[paste(marker, stage)]] <- tibble(marker = marker, stage = stage, replicates = nrow(jobs), seconds = secs, errors = out$n_errors)
    message("  ", marker, " ", stage, ": ", nrow(jobs), " replicates, ", round(secs / 60, 1), " min, ", out$n_errors, " errors")
    lab <- function(d) d %>% left_join(cells %>% select(cell, scenario, truth, kind), by = "cell") %>% mutate(marker = marker, stage = stage, .before = 1)
    all$operating[[paste(marker, stage)]] <- lab(out$designs %>% group_by(site, cell, alt, vtpbw, design) %>%
      summarise(reps = n(), injury_rate = mean(sign * estimate / se > z, na.rm = TRUE), harm_opposite_rate = mean(sign * estimate / se < -z, na.rm = TRUE),
                mean_estimate = mean(estimate, na.rm = TRUE), not_estimable = mean(is.na(estimate)), .groups = "drop"))
    if (nrow(out$rule)) all$rule[[paste(marker, stage)]] <- lab(out$rule %>% group_by(site, cell, alt, rule) %>%
      summarise(reps = n(), supports_rate = mean(supports), mcse = sqrt(supports_rate * (1 - supports_rate) / reps), .groups = "drop"))
    tt <- out$twoterm %>% left_join(out$truth, by = c("alt", "design", "site", "cell", "rep")) %>% left_join(cells %>% select(cell, truth), by = "cell")
    all$twoterm[[paste(marker, stage)]] <- lab(tt %>% select(-truth) %>% group_by(site, cell, alt, design, vtpbw) %>%
      summarise(reps = n(), mean_b1 = mean(b1, na.rm = TRUE), sd_b1 = sd(b1, na.rm = TRUE), mean_b2 = mean(b2, na.rm = TRUE), sd_b2 = sd(b2, na.rm = TRUE),
                mean_b1_truth = mean(b1_truth, na.rm = TRUE), mean_b2_truth = mean(b2_truth, na.rm = TRUE),
                cover_b2_own = mean(abs(b2 - b2_truth) <= z * se_b2, na.rm = TRUE),
                reject_b1 = mean(p_b1 < 0.05, na.rm = TRUE), injury_b2 = mean(-sign * b2 / se_b2 > z, na.rm = TRUE), .groups = "drop"))
    hh <- out$h2h %>% left_join(cells %>% select(cell, truth), by = "cell")
    all$h2h[[paste(marker, stage)]] <- lab(hh %>% select(-truth) %>% group_by(site, cell, design, alt_i, alt_j) %>%
      summarise(reps = n(), i_preferred = mean(verdict == "i preferred", na.rm = TRUE), j_preferred = mean(verdict == "j preferred", na.rm = TRUE),
                both_add = mean(verdict == "both add", na.rm = TRUE), not_separable = mean(verdict == "not separable", na.rm = TRUE),
                not_identifiable = mean(verdict == "not identifiable", na.rm = TRUE), .groups = "drop"))
    if (nrow(out$aki)) all$aki[[paste(marker, stage)]] <- lab(out$aki %>% group_by(site, cell, alt, design) %>%
      summarise(reps = n(), mean_b1 = mean(b1, na.rm = TRUE), mean_b2 = mean(b2, na.rm = TRUE), sd_b2 = sd(b2, na.rm = TRUE),
                injury_b2 = mean(-b2 / se_b2 > z, na.rm = TRUE), reject_b1 = mean(abs(b1 / se_b1) > z, na.rm = TRUE),
                mean_events = mean(n_events, na.rm = TRUE), .groups = "drop"))
  }

  # observed: one replicate per site of the PFVC world and of the null world, written as site files
  if ("observed" %in% STAGES) for (s in SITES) for (w in c("pfvc", "native")) {
    cell <- if (w == "pfvc") cells$cell[cells$scenario == "strain_pfvc"] else cells$cell[cells$scenario == "null"]
    r <- one_replicate(marker, cells$params[[cell]], cells$range[cell], calib, sign, SEED + 17L * match(s, SITES) + (w == "pfvc"),
                       site_patients[[s]], with_aki = marker == "creatinine")
    dir <- file.path(config$results_directory, paste0(s, RUN_TAG, "_", w), "surrogate"); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    for (tab in c("designs", "rule", "twoterm", "h2h", "aki")) if (!is.null(r[[tab]]) && nrow(r[[tab]])) {
      f <- file.path(dir, paste0("injury_", tab, "_", marker, "_", s, "_", w, ".csv"))
      x <- assert_export_safe(mask_export(r[[tab]] %>% mutate(site = paste0(s, "_", w), marker = marker, .before = 1)), what = tab)
      write_csv(x, f)
    }
  }
}
if (!is.null(cluster)) parallel::stopCluster(cluster)
for (nm in c("operating", "rule", "twoterm", "h2h", "aki", "timing")) write_csv(bind_rows(all[[nm]]), file.path(out_dir, paste0("injury_sim_", nm, ".csv")))
write_csv(bind_rows(all$scen), file.path(out_dir, "injury_sim_scenarios.csv"))
if (length(all$acute)) write_csv(bind_rows(all$acute), file.path(out_dir, "injury_sim_acute.csv"))
write_csv(tibble(size = SIZE, acute = ACUTE, cells = CELLS, reps = REPS, seed = SEED, effect = EFFECT,
                 ventilated_site_A = sum(site_patients$synth_A$vent == 1), no_support_site_A = sum(site_patients$synth_A$vent == 0)),
          file.path(out_dir, "injury_sim_settings.csv"))
message("injury_sim: done -> ", out_dir)
