# =============================================================================
# The manuscript's tables and figures, assembled from one site's result files
# =============================================================================
#
# MANUSCRIPT_ANALYSIS_PLAN.md lists every table and figure, what it shows and which
# result file it comes from. This script only reads aggregates already written to
# the results folder and lays them out; it reads no patient data and fits nothing,
# so the same code builds the shells from a simulated or synthetic site and the
# manuscript from a real one.
#
# Reads from final/supplement/ (final/ungated/supplement/ with PBWPFVC_VTPBW_GATE=0):
#   causal_triangulation_{cohort, estimates, rule, denominator_comparison,
#     denominator_identifiability, timecourse, pbw_separate, age_mediation, aeration}_<site>.csv
#   causal_denominator_sim_{operating, decision, discrimination, scenarios, realism}_<site>.csv
#   causal_testbed_{operating, decision}_<site>.csv            (optional)
# Writes to final/manuscript/ (final/ungated/manuscript/):
#   table1_cohort, table2_designs, table3_estimates, table4_denominators  (.csv)
#   figure1_estimates, figure2_simulation, figure3_denominators          (.pdf, .png)
#   supplement_s1_identifiability ... supplement_s8_not_simulated         (.csv)
#   manuscript_index_<site>.md   what was built, from which file, and what was missing
# A missing input leaves its table out and is listed in the index; nothing stops.
#
# Usage: uvr run code/supplement/manuscript_tables.R
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

rm(list = ls())
source("utils/config.R")
site_name <- config$site_name
in_dir  <- final_dir_for("supplement")
out_dir <- final_dir_for("manuscript")
PRIMARY_MARKERS <- c("platelets", "creatinine")
DESIGN_ORDER <- c("unadjusted", "adjusted", "fingerprint", "control_did", "within_onoff", "within_triple", "off_reversal",
                  "free_age", "free_age_did", "free_sex", "free_sex_did", "free_race", "free_race_did", "free_height", "free_height_did")
CANDIDATE_LABEL <- c(pfvc = "PFVC (GLI 2012)", pfvc_age25 = "PFVC at age 25", tlc = "TLC (GLI 2021)")

index <- list(); missing <- character()
input <- function(stem) {
  f <- file.path(in_dir, paste0(stem, site_name, ".csv"))
  if (!file.exists(f)) { missing <<- c(missing, basename(f)); return(NULL) }
  readr::read_csv(f, show_col_types = FALSE, progress = FALSE)
}
emit <- function(d, name, what, from) {
  if (is.null(d) || !nrow(d)) return(invisible(NULL))
  f <- file.path(out_dir, paste0(name, "_", site_name, ".csv"))
  readr::write_csv(d, f)
  index[[length(index) + 1]] <<- tibble(item = name, what = what, from = from)
  invisible(f)
}
emit_figure <- function(p, name, what, from, width = 10, height = 7) {
  if (is.null(p)) return(invisible(NULL))
  for (ext in c("pdf", "png"))
    ggsave(file.path(out_dir, paste0(name, "_", site_name, ".", ext)), p, width = width, height = height,
           dpi = if (ext == "png") 200 else 72)
  index[[length(index) + 1]] <<- tibble(item = name, what = what, from = from)
}
num <- function(x, digits = 3) ifelse(is.na(x), "", formatC(signif(x, digits), digits = digits, format = "fg"))
ci  <- function(est, lo, hi, digits = 3) ifelse(is.na(est), "not estimable", paste0(num(est, digits), " (", num(lo, digits), " to ", num(hi, digits), ")"))
pct <- function(x) ifelse(is.na(x), "", sprintf("%.1f%%", 100 * x))

cohort  <- input("causal_triangulation_cohort_")
est     <- input("causal_triangulation_estimates_")
rule    <- input("causal_triangulation_rule_")
dcmp    <- input("causal_triangulation_denominator_comparison_")
ident   <- input("causal_triangulation_denominator_identifiability_")
tcourse <- input("causal_triangulation_timecourse_")
sim_op  <- input("causal_denominator_sim_operating_")
sim_dec <- input("causal_denominator_sim_decision_")
sim_dis <- input("causal_denominator_sim_discrimination_")
sim_sc  <- input("causal_denominator_sim_scenarios_")
sim_re  <- input("causal_denominator_sim_realism_")

# ---- Table 1: the cohort ------------------------------------------------------------------
if (!is.null(cohort)) {
  t1 <- cohort %>% filter(sample == "all") %>%
    mutate(value = case_when(variable == "patients" ~ ifelse(is.na(n), "<10", format(n, big.mark = ",")),
                             !is.na(percent) | grepl(":", variable) ~ ifelse(is.na(n), "<10", paste0(format(n, big.mark = ","), " (", sprintf("%.1f", percent), "%)")),
                             TRUE ~ ifelse(is.na(median), "", paste0(num(median), " (", num(q1), " to ", num(q3), ")")))) %>%
    select(variable, arm, value) %>% pivot_wider(names_from = arm, values_from = value)
  emit(t1, "table1_cohort", "Patients by arm: n (%) or median (quartiles); counts under 10 masked", "causal_triangulation_cohort_")
}

# ---- Table 2: what each design assumes, and how it did in simulation -----------------------
if (!is.null(sim_op)) {
  pf <- sim_op %>% filter(stage == "matrix", analysis_denominator == "pfvc", vtpbw == "held")
  neg <- pf %>% filter(kind == "negative") %>% group_by(marker, design) %>%
    summarise(null_rate = injury_rate[scenario == "null"][1],
              worst_negative_rate = max(injury_rate, na.rm = TRUE),
              worst_negative = scenario[which.max(injury_rate)][1], .groups = "drop")
  pos <- pf %>% filter(scenario == "strain_pfvc") %>%
    transmute(marker, design, power_strain_pfvc = injury_rate, bias_strain_pfvc = bias, coverage_strain_pfvc = coverage)
  assumes <- if (!is.null(est)) est %>% distinct(design, fails_if) else tibble(design = character(), fails_if = character())
  t2 <- neg %>% left_join(pos, by = c("marker", "design")) %>% left_join(assumes, by = "design") %>%
    mutate(design = factor(design, levels = DESIGN_ORDER)) %>% arrange(marker, design) %>%
    transmute(marker, design, fails_if, `false-positive rate, null` = pct(null_rate),
              `worst negative scenario` = worst_negative, `its false-positive rate` = pct(worst_negative_rate),
              `power, strain on PFVC` = pct(power_strain_pfvc), `bias, strain on PFVC` = num(bias_strain_pfvc),
              `coverage, strain on PFVC` = pct(coverage_strain_pfvc))
  emit(t2, "table2_designs", "Each design's assumption, its one-sided false-positive rate under the null and its worst negative scenario, and its power, bias and coverage with strain on PFVC (simulated; PFVC analysis, VT/PBW held)",
       "causal_denominator_sim_operating_, causal_triangulation_estimates_")
}

# ---- Table 3: the site's estimates ---------------------------------------------------------
if (!is.null(est)) {
  t3 <- est %>% filter(marker %in% PRIMARY_MARKERS) %>% mutate(design = factor(design, levels = DESIGN_ORDER)) %>%
    arrange(marker, design) %>%
    transmute(marker, design, vtpbw, cell = ci(estimate, conf_low, conf_high), p = num(p_value, 2)) %>%
    pivot_wider(names_from = vtpbw, values_from = c(cell, p), names_glue = "{.value}, VT/PBW {vtpbw}")
  if (!is.null(rule)) {
    r <- rule %>% filter(marker %in% PRIMARY_MARKERS) %>%
      transmute(marker, design = "decision rule", `cell, VT/PBW held` = ifelse(is.na(supports_vtpbw_held), "cannot be applied", ifelse(supports_vtpbw_held, "supports", "does not support")),
                `cell, VT/PBW dropped` = ifelse(is.na(supports_vtpbw_dropped), "cannot be applied", ifelse(supports_vtpbw_dropped, "supports", "does not support")),
                `p, VT/PBW held` = "", `p, VT/PBW dropped` = ifelse(is.na(supports), "", ifelse(supports, "both: supports", "both: does not support")))
    t3 <- bind_rows(t3 %>% mutate(design = as.character(design)), r) %>% arrange(marker)
  }
  emit(t3, "table3_estimates", "Ventilation-specific change in slope per log unit of PBW/PFVC (95% CI), by design, with the decision rule", "causal_triangulation_estimates_, causal_triangulation_rule_")
}

# ---- Table 4: the denominator comparison -------------------------------------------------------
if (!is.null(dcmp)) {
  sd_l <- if (!is.null(ident)) setNames(ident$sd_lambda, ident$candidate) else NULL
  site_rows <- dcmp %>% filter(marker %in% PRIMARY_MARKERS) %>%
    mutate(per_sd = if (!is.null(sd_l)) estimate * sd_l[candidate] else NA_real_) %>%
    group_by(marker, vtpbw, design) %>%
    mutate(named = joint_ok & sum(p_sufficient >= 0.05, na.rm = TRUE) == 1 & p_sufficient >= 0.05) %>% ungroup()
  sim_rows <- if (!is.null(sim_dis)) sim_dis %>% filter(kind == "positive", stage == "matrix", !grepl("\\+", scenario)) %>%
    transmute(marker, vtpbw, design, candidate, true_denominator, selected_rate) %>%
    filter(candidate == true_denominator) %>% select(-true_denominator) %>%
    left_join(sim_dis %>% filter(kind == "positive", stage == "matrix", !grepl("\\+", scenario)) %>%
                distinct(marker, vtpbw, design, true_denominator, .keep_all = TRUE) %>%
                transmute(marker, vtpbw, design, candidate = true_denominator,
                          named_rate = case_when(true_denominator == "pfvc" ~ survivor_pfvc, true_denominator == "pfvc_age25" ~ survivor_pfvc_age25,
                                                 true_denominator == "tlc" ~ survivor_tlc)),
              by = c("marker", "vtpbw", "design", "candidate")) else NULL
  t4 <- site_rows %>% transmute(marker, vtpbw, design, cand = candidate, candidate = CANDIDATE_LABEL[candidate],
                                `alone, per log unit (95% CI)` = ci(estimate, conf_low, conf_high),
                                `alone, per SD of lambda` = num(per_sd),
                                `joint, per log unit (SE)` = ifelse(joint_ok, paste0(num(joint_estimate), " (", num(joint_se), ")"), "not separable"),
                                `p, the others add nothing` = num(p_sufficient, 2), selected, named)
  if (!is.null(sim_rows)) t4 <- t4 %>% left_join(sim_rows %>% rename(cand = candidate), by = c("marker", "vtpbw", "design", "cand")) %>%
    mutate(`simulated: selected when true` = pct(selected_rate), `simulated: named when true` = pct(named_rate)) %>% select(-selected_rate, -named_rate)
  t4 <- t4 %>% select(-cand) %>% mutate(design = factor(design, levels = DESIGN_ORDER)) %>% arrange(marker, vtpbw, design)
  emit(t4, "table4_denominators", "Each candidate denominator alone and in one model, the selected and named candidate, and how often simulation selects and names it when it is true",
       "causal_triangulation_denominator_comparison_, causal_triangulation_denominator_identifiability_, causal_denominator_sim_discrimination_")
}

# ---- Figure 1: the site's estimates ---------------------------------------------------------
if (!is.null(est)) {
  d <- est %>% filter(marker %in% PRIMARY_MARKERS, status == "ok") %>% mutate(design = factor(design, levels = rev(DESIGN_ORDER)))
  p <- if (nrow(d)) ggplot(d, aes(estimate, design, colour = vtpbw)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(xmin = conf_low, xmax = conf_high), size = 0.25, position = position_dodge(width = 0.6)) +
    facet_wrap(~ marker, scales = "free_x") + scale_colour_brewer(palette = "Dark2", name = "Index VT/PBW") +
    labs(x = "Ventilation-specific change in slope per log unit of PBW/PFVC (95% CI)", y = NULL,
         caption = "Injury is negative for platelets and positive for creatinine.") + theme_bw(base_size = 9) + theme(legend.position = "bottom")
  emit_figure(p, "figure1_estimates", "The site's estimates by design, VT/PBW held and dropped", "causal_triangulation_estimates_")
}

# ---- Figure 2: what the designs do when the truth is known --------------------------------------
if (!is.null(sim_op)) {
  key <- c("unadjusted", "adjusted", "control_did", "within_onoff", "off_reversal", "free_age_did", "free_sex_did", "free_race_did", "free_height_did")
  d <- sim_op %>% filter(stage == "matrix", vtpbw == "held", design %in% key) %>%
    mutate(design = factor(design, levels = key), scenario = factor(scenario, levels = rev(unique(sim_sc$scenario %||% scenario))),
           analysis_denominator = factor(CANDIDATE_LABEL[analysis_denominator], levels = CANDIDATE_LABEL))
  p <- if (nrow(d)) ggplot(d, aes(design, scenario, fill = injury_rate)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * injury_rate)), size = 2) +
    facet_grid(marker ~ analysis_denominator) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 1), labels = scales::percent, name = "Significant,\ndirection of injury") +
    labs(x = NULL, y = NULL, caption = "Share of simulated sites (%). A valid design is near 2.5 in negative scenarios; inseparable scenarios have no target. VT/PBW held. free_age is in S3.") +
    theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  emit_figure(p, "figure2_simulation", "Planted-truth simulation: share of sites significant in the direction of injury, by scenario, design and analysis denominator",
              "causal_denominator_sim_operating_", width = 12, height = 9)
}

# ---- Figure 3: the denominators at the site ---------------------------------------------------
if (!is.null(dcmp) && !is.null(ident)) {
  sd_l <- setNames(ident$sd_lambda, ident$candidate)
  d <- dcmp %>% filter(marker %in% PRIMARY_MARKERS, !is.na(estimate)) %>%
    mutate(across(c(estimate, conf_low, conf_high), ~ .x * sd_l[candidate]),
           candidate = factor(CANDIDATE_LABEL[candidate], levels = rev(CANDIDATE_LABEL)), design = factor(design, levels = DESIGN_ORDER))
  p <- if (nrow(d)) ggplot(d, aes(estimate, candidate, colour = vtpbw, shape = selected)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(xmin = conf_low, xmax = conf_high), size = 0.3, position = position_dodge(width = 0.5)) +
    facet_grid(design ~ marker, scales = "free_x") + scale_colour_brewer(palette = "Dark2", name = "Index VT/PBW") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "Selected") +
    labs(x = "Change in slope per SD of each candidate's lambda (95% CI)", y = NULL) + theme_bw(base_size = 9) + theme(legend.position = "bottom")
  emit_figure(p, "figure3_denominators", "Each candidate denominator at the site, per SD of its lambda", "causal_triangulation_denominator_comparison_, causal_triangulation_denominator_identifiability_")
}

# ---- Supplement ---------------------------------------------------------------------------
emit(ident, "supplement_s1_identifiability", "Each candidate's lambda: SD, correlations, and the share left after each freed input (no outcome read)", "causal_triangulation_denominator_identifiability_")
emit(sim_sc, "supplement_s2_scenarios", "Every simulated scenario and its parameters", "causal_denominator_sim_scenarios_")
emit(sim_op %>% { if (is.null(.)) NULL else select(., marker, stage, scenario, kind, true_denominator, effect_multiple, vtpbw, analysis_denominator, design,
                                                    truth, mean_estimate, bias, bias_mcse, empirical_se, model_se, se_ratio, coverage, coverage_mcse,
                                                    rejection_rate, injury_rate, mde_80, n_reps, n_not_estimable, verdict) },
     "supplement_s3_operating", "Operating characteristics of every design on every analysis denominator, against its own estimand", "causal_denominator_sim_operating_")
emit(sim_dec, "supplement_s4_decision_rule", "How often the decision rule and two single analyses say 'supports', by scenario and analysis denominator", "causal_denominator_sim_decision_")
emit(sim_dis, "supplement_s5_discrimination", "How often each candidate is selected, rejected as the whole denominator, and named", "causal_denominator_sim_discrimination_")
emit(sim_re, "supplement_s6_realism", "The simulated sites against the real one", "causal_denominator_sim_realism_")
emit(tcourse, "supplement_s7_timecourse", "The time course of the effect by segment (simulated in causal_testbed.R)", "causal_triangulation_timecourse_")
# the analyses reported on real data whose error rates have not been simulated
not_sim <- list(pbw_separate = "PBW and PFVC as separate terms, and rho", age_mediation = "lambda's age part against the rest",
                aeration = "compliance over predicted size, with BMI")
s8 <- imap_dfr(not_sim, function(what, stem) {
  d <- input(paste0("causal_triangulation_", stem, "_"))
  if (is.null(d)) return(NULL)
  d %>% mutate(analysis = stem, label = paste0(what, ": NOT SIMULATED; error rates unknown"), .before = 1) %>% mutate(across(everything(), as.character))
})
emit(s8, "supplement_s8_not_simulated", "Analyses reported without simulated operating characteristics", "causal_triangulation_{pbw_separate, age_mediation, aeration}_")

# ---- Index -----------------------------------------------------------------------------------
idx <- bind_rows(index)
lines <- c(paste0("# Manuscript tables and figures: ", site_name), "",
           paste0("Built ", format(Sys.time(), "%Y-%m-%d %H:%M %Z", tz = "UTC"), " from ", in_dir, "."), "",
           "| Item | What it shows | From |", "|---|---|---|",
           if (nrow(idx)) paste0("| ", idx$item, " | ", idx$what, " | ", idx$from, " |"), "",
           if (length(missing)) c("Inputs not found (their tables are left out):", "", paste0("- ", unique(missing))) else "Every input was found.")
writeLines(enc2utf8(lines), file.path(out_dir, paste0("manuscript_index_", site_name, ".md")), useBytes = TRUE)
message("manuscript_tables: ", nrow(idx), " items in ", out_dir, if (length(missing)) paste0("; ", length(unique(missing)), " inputs missing"))
