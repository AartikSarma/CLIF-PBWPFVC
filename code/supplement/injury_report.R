# =============================================================================
# Injury surrogate: the review report (markdown + self-contained HTML)
# =============================================================================
# Reads aggregate files only: injury_sim.R's summaries (<root>/All sites/surrogate/
# injury_sim/), each synthetic site's injury_* files (<root>/<site>_pfvc/surrogate/ and
# _native), and, if present, injury_jm_*.csv. Writes <root>/All sites/surrogate/
# injury_report/injury_report.{md,html} and its figures. A markdown file named by
# PBWPFVC_INJURY_READING is inserted as the "Reading" section.
# Usage: PBWPFVC_RESULTS_ROOT=<root> uvr run code/supplement/injury_report.R
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(readr); library(ggplot2) })
source(file.path("code", "supplement", "surrogate_common.R"))
INJ <- new.env(); sys.source(file.path("code", "supplement", "injury_common.R"), envir = INJ, keep.source = FALSE)
LAB <- INJ$INJURY_LABELS; OUT <- INJ$INJURY_OUTCOMES; CANDS <- names(LAB)
root <- Sys.getenv("PBWPFVC_RESULTS_ROOT", "results")
reading <- Sys.getenv("PBWPFVC_INJURY_READING", "")
SIM_TAG <- Sys.getenv("PBWPFVC_INJURY_SIM_TAG", "")   # a tagged injury_sim.R run, e.g. "_x5_acute_plain"; the
# simulation sections then read that run, but the observed-site sections still read the untagged <site>_<world> folders
sim_dir <- file.path(root, "All sites", "surrogate", paste0("injury_sim", SIM_TAG))
out_dir <- file.path(root, "All sites", "surrogate", paste0("injury_report", SIM_TAG)); dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
SITES <- c("synth_A", "synth_B", "synth_C")
EFFECT <- 0.15
rd <- function(f) if (file.exists(f)) read_csv(f, show_col_types = FALSE, guess_max = 1e5) else NULL
kable <- function(x) paste(knitr::kable(x, format = "pipe"), collapse = "\n")
pct <- function(x) ifelse(is.na(x), "", sprintf("%.0f%%", 100 * x))
f2 <- function(x) ifelse(is.na(x), "", sprintf("%.2f", x))
f3 <- function(x) ifelse(is.na(x), "", sprintf("%.3f", x))
save_fig <- function(p, name, w = 11, h = 7) { f <- file.path(out_dir, "figures", paste0(name, ".png")); ggsave(f, p, width = w, height = h, dpi = 150); file.path("figures", basename(f)) }
mlab <- setNames(OUT$label, OUT$marker)
scen_order <- function(x) factor(x, levels = unique(c("null", "age_everywhere", "age_sicker", "age_ventilation", "sex_ventilation",
  "black_ventilation", "height_ventilation", "vt_by_severity", paste0(CANDS, "_ventilation"),
  unlist(lapply(CANDS, function(a) paste0("strain_", a, c("", " + age_everywhere", " + vt_by_severity")))))))

op <- rd(file.path(sim_dir, "injury_sim_operating.csv")); ru <- rd(file.path(sim_dir, "injury_sim_rule.csv"))
tt <- rd(file.path(sim_dir, "injury_sim_twoterm.csv")); hh <- rd(file.path(sim_dir, "injury_sim_h2h.csv"))
ak <- rd(file.path(sim_dir, "injury_sim_aki.csv")); tm <- rd(file.path(sim_dir, "injury_sim_timing.csv"))
gh <- rd(file.path(sim_dir, "injury_sim_h2h_gated.csv"))     # injury_sim_gated.R
reps <- if (!is.null(tt)) max(tt$reps) else NA

md <- c("# Which lung size predicts organ injury on the ventilator?", "",
        sprintf("Generated %s from aggregate files only. Plan: `code/supplement/INJURY_SURROGATE_PLAN.md`. PBW is the biased surrogate in every simulated world and is never the truth; the planted truths are %s.",
                format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), paste(LAB, collapse = ", ")), "",
        sprintf("The slope model: **slope of the log marker = g log VT + b1 log PBW + b2 log alt** (VT held). If alt is the true size and strain acts as beta per log unit of VT / size, b1 = 0 and b2 = -beta. Tables show b2 in the direction of injury (-sign x b2), so the planted value is %.2f for every outcome; b1 should be 0. Monte Carlo: %s replicates per cell.", EFFECT, reps), "")
if (nzchar(reading) && file.exists(reading)) md <- c(md, "## Reading", "", readLines(reading, encoding = "UTF-8"), "")

# ---- 1. Negative and inseparable scenarios: false positives ----
if (!is.null(op)) {
  neg <- op %>% filter(stage == "grid", kind %in% c("negative", "inseparable"), vtpbw == "held", alt == "pfvc")
  p <- neg %>% mutate(scenario = scen_order(scenario), marker = mlab[marker]) %>%
    ggplot(aes(design, scenario, fill = injury_rate)) + geom_tile(colour = "white") +
    geom_text(aes(label = round(100 * injury_rate)), size = 2.3) + facet_wrap(~ marker, nrow = 1) +
    scale_fill_gradient(low = "#f7fbff", high = "#b2182b", limits = c(0, 1), labels = scales::percent) +
    labs(x = NULL, y = NULL, fill = "Significant,\ndirection of injury", title = "Negative and inseparable scenarios: how often each design reads injury on PFVC (site A, VT held)",
         subtitle = "A valid design is near 2.5% in negative scenarios; inseparable scenarios have no target") +
    theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  md <- c(md, "## 1. False positives by design", "", sprintf("![negative](%s)", save_fig(p, "fig1_negative", 15, 6)), "")
  nul <- op %>% filter(scenario == "null") %>% group_by(marker) %>%
    summarise(cells = n(), `mean rate` = sprintf("%.1f%%", 100 * mean(injury_rate)), `cells above 3 MCSE` = sum(injury_rate > 0.025 + 3 * sqrt(0.025 * 0.975 / reps)),
              `highest cell` = pct(max(injury_rate)), .groups = "drop") %>% mutate(marker = mlab[marker])
  md <- c(md, sprintf("**The null scenario, every design, candidate, VT handling and site.** Target: each design within 3 Monte Carlo SEs of 2.5%% (with %s replicates, at most %.1f%%). Among this many cells a few above the band are expected by chance; the pooled rate is the check.", reps, 100 * (0.025 + 3 * sqrt(0.025 * 0.975 / reps))), "", kable(nul), "")
}
# ---- 2. Decision rule ----
if (!is.null(ru)) {
  r <- ru %>% filter(stage == "grid", rule == "rule_both") %>% mutate(scenario = scen_order(scenario))
  md <- c(md, "## 2. The decision rule (outcomes with a no-support control), held and dropped", "",
          "Share of site-A replicates in which PR #52's rule supports a strain effect, analysed on each candidate. Target: at most 5% in every negative scenario.", "",
          kable(r %>% transmute(marker = mlab[marker], scenario, alt = LAB[alt], cell = pct(supports_rate)) %>%
                  pivot_wider(names_from = alt, values_from = cell) %>% arrange(marker, scenario)), "")
}
# ---- 3. Two-term recovery ----
if (!is.null(tt)) {
  s <- OUT$sign[match(tt$marker, OUT$marker)]
  t3 <- tt %>% mutate(sign = s, b2_inj = -sign * mean_b2, b2_inj_truth = -sign * mean_b2_truth) %>%
    filter(stage == "grid", vtpbw == "held", kind == "positive", alt == truth)
  md <- c(md, "## 3. The two-term slope when the truth is planted (site A, VT held, analysed on the true candidate)", "",
          sprintf("Expected: b2 (injury direction) = %.2f against the generator's nominal effect, b1 = 0. 'Own estimand' is the same design fitted to the planted strain alone (it absorbs curvature, measurement error in height and lung-size noise). Coverage is against the own estimand.", EFFECT), "",
          kable(t3 %>% transmute(marker = mlab[marker], scenario, design, `b1 (mean)` = f3(mean_b1), `b2 injury (mean)` = f3(b2_inj),
                                 `b2 own estimand` = f3(b2_inj_truth), `coverage b2` = pct(cover_b2_own), `b2 detected` = pct(injury_b2),
                                 `b1 rejected` = pct(reject_b1)) %>% arrange(marker, scenario, design)), "")
  p <- tt %>% mutate(sign = s, b2_inj = -sign * mean_b2) %>% filter(stage == "grid", vtpbw == "held", kind == "positive",
                                                                    !grepl("\\+", scenario), design %in% c("control_did", "unadjusted")) %>%
    mutate(truth = LAB[truth], alt = factor(LAB[alt], levels = LAB), marker = mlab[marker]) %>%
    ggplot(aes(alt, b2_inj, ymin = b2_inj - 1.96 * sd_b2, ymax = b2_inj + 1.96 * sd_b2, colour = design)) +
    geom_hline(yintercept = 0, colour = "grey50") + geom_hline(yintercept = EFFECT, linetype = 2, colour = "grey50") +
    geom_pointrange(position = position_dodge(width = 0.5), size = 0.2) + facet_grid(marker ~ truth, labeller = labeller(truth = function(x) paste("truth:", x))) +
    labs(x = "analysis candidate", y = "b2, direction of injury (mean +/- 1.96 SD over replicates)",
         title = "Two-term slope by planted truth: b2 should reach the dashed line on the true candidate only") +
    theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  md <- c(md, sprintf("![twoterm](%s)", save_fig(p, "fig2_twoterm", 15, 10)), "")
}
# ---- 4. Direct comparison ----
if (!is.null(hh)) {
  h <- hh %>% filter(stage == "grid")
  pos <- h %>% filter(kind == "positive", alt_i == truth | alt_j == truth) %>%
    mutate(other = ifelse(alt_i == truth, alt_j, alt_i), truth_pref = ifelse(alt_i == truth, i_preferred, j_preferred),
           other_pref = ifelse(alt_i == truth, j_preferred, i_preferred))
  md <- c(md, "## 4. Direct comparison of the candidates", "",
          "Every pair in one slope model (the first two-term design: control_did where there is a control, else unadjusted). Each cell: truth preferred / other preferred / not separable or not identifiable, share of site-A replicates.", "",
          kable(pos %>% filter(!grepl("\\+", scenario)) %>% group_by(marker, design, truth, other) %>%
                  summarise(cell = sprintf("%s / %s / %s", pct(mean(truth_pref)), pct(mean(other_pref)), pct(mean(not_separable + not_identifiable))), .groups = "drop") %>%
                  mutate(marker = mlab[marker], truth = LAB[truth], other = LAB[other]) %>%
                  pivot_wider(names_from = other, values_from = cell) %>% arrange(marker, design, truth)), "",
          "**Naming a size when nothing is planted.** In negative and inseparable scenarios, the share of pairs in which either candidate is 'preferred' (a false naming), averaged over pairs:", "",
          kable(h %>% filter(kind %in% c("negative", "inseparable")) %>% group_by(marker, design, scenario) %>%
                  summarise(named = pct(mean(i_preferred + j_preferred)), .groups = "drop") %>% mutate(marker = mlab[marker], scenario = scen_order(scenario)) %>%
                  pivot_wider(names_from = scenario, values_from = named)), "")
  ph <- pos %>% filter(!grepl("\\+", scenario)) %>% group_by(marker, truth, other) %>% summarise(tp = mean(truth_pref), op = mean(other_pref), .groups = "drop") %>%
    mutate(marker = mlab[marker], truth = LAB[truth], other = factor(LAB[other], levels = LAB)) %>%
    ggplot(aes(other, truth, fill = tp)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.0f", 100 * tp)), size = 2.5) +
    facet_wrap(~ marker) + scale_fill_gradient(low = "#fff5eb", high = "#08519c", limits = c(0, 1), labels = scales::percent) +
    labs(x = "the other candidate in the pair", y = "planted truth", fill = "Truth\npreferred", title = "Direct comparison: how often the planted size wins its pair (site A)") +
    theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  md <- c(md, sprintf("![h2h](%s)", save_fig(ph, "fig3_h2h", 13, 8)), "")
  if (!is.null(gh)) {
    gp <- gh %>% filter(stage == "grid")
    md <- c(md, "**Gated by the rule (the plan's design C; outcomes with a control).** A size is named only when it is preferred in its pair *and* the rule supports a strain effect on it in the same replicate (control_did pairs, site A). Positive scenarios without a second confounder: the planted size named / a wrong size named, averaged over the pairs containing the truth:", "",
            kable(gp %>% filter(kind == "positive", !grepl("\\+", scenario), alt_i == truth | alt_j == truth) %>% group_by(marker, truth) %>%
                    summarise(`truth named` = pct(mean(named_truth)), `wrong size named` = sprintf("%.1f%%", 100 * mean(named_wrong)), .groups = "drop") %>%
                    mutate(marker = mlab[marker], truth = LAB[truth])), "",
            "Negative and inseparable scenarios: a size named (gated) beside the ungated pairwise rate, averaged over all pairs. Target for negative scenarios: at most 5%. Inseparable scenarios are a ventilation effect aligned with one candidate's lambda by construction, so no design is expected to reject them.", "",
            kable(gp %>% filter(kind != "positive") %>% group_by(marker, kind, scenario) %>%
                    summarise(gated = sprintf("%.1f%%", 100 * mean(named_wrong)), ungated = pct(mean(ungated_named)), .groups = "drop") %>%
                    mutate(marker = mlab[marker], scenario = scen_order(scenario)) %>% arrange(marker, kind, scenario)), "",
            "The ventilator-only outcomes (OSI, CO2 clearance, compliance) have no rule, so their ungated rates above are their operating rates.", "")
  }
  sites <- h %>% filter(kind == "positive", !grepl("\\+", scenario)) %>% bind_rows(hh %>% filter(stage == "sites")) %>%
    filter(alt_i == truth | alt_j == truth) %>% mutate(truth_pref = ifelse(alt_i == truth, i_preferred, j_preferred),
                                                       other_pref = ifelse(alt_i == truth, j_preferred, i_preferred))
  md <- c(md, "**By site.** Share of pairs containing the truth in which the truth is preferred / the other is preferred, averaged over the pairs:", "",
          kable(sites %>% group_by(marker, site, truth) %>% summarise(cell = sprintf("%s / %s", pct(mean(truth_pref)), pct(mean(other_pref))), .groups = "drop") %>%
                  mutate(marker = mlab[marker], truth = LAB[truth]) %>% pivot_wider(names_from = site, values_from = cell) %>% arrange(marker, truth)), "")
}
# ---- 5. AKI ----
if (!is.null(ak)) {
  md <- c(md, "## 5. AKI (KDIGO stage 2 from the simulated creatinine), two-term on the AKI hazard", "",
          "**Not estimable in simulation.** The simulated creatinine gives too few AKI events per replicate for the cause-specific hazards (the transition needs at least 20 events in each arm): the designs with the no-support control are not estimated in almost every replicate, and where the unadjusted fit runs its b2 has a Monte Carlo SD far above the effect. The AKI two-term model is therefore **not validated** by this simulation. Events and estimable share by design (site A, all scenarios):", "",
          kable(ak %>% filter(stage == "grid") %>% group_by(design) %>%
                  summarise(`mean AKI events` = sprintf("%.0f", mean(mean_events, na.rm = TRUE)), `cells estimated` = pct(mean(!is.na(mean_b2))),
                            `SD of b2 where estimated` = f2(median(sd_b2, na.rm = TRUE)), .groups = "drop")), "")
}
# ---- 6. The synthetic sites as observed ----
obs <- function(tab, world) bind_rows(lapply(SITES, function(s) {
  d <- file.path(root, paste0(s, "_", world), "surrogate"); fs <- list.files(d, pattern = paste0("^injury_", tab, "_"), full.names = TRUE)
  bind_rows(lapply(fs, function(f) read_csv(f, show_col_types = FALSE, col_types = cols(.default = "c"))))
})) %>% type_convert(col_types = cols())
two_obs <- obs("twoterm", "pfvc"); h_obs <- obs("h2h", "pfvc")
if (nrow(two_obs)) {
  s <- OUT$sign[match(two_obs$marker, OUT$marker)]
  pooled <- two_obs %>% mutate(sign = s) %>% filter(vtpbw == "held", !is.na(b2)) %>% group_by(marker, design, alt) %>%
    summarise(k = n(), b2_inj = sum(-sign * b2 / se_b2^2) / sum(1 / se_b2^2), se = sqrt(1 / sum(1 / se_b2^2)),
              b1 = sum(b1 / se_b1^2) / sum(1 / se_b1^2), se1 = sqrt(1 / sum(1 / se_b1^2)), .groups = "drop")
  md <- c(md, "## 6. The three synthetic sites, PFVC planted (one replicate each, as a real site would see it)", "",
          "Pooled across sites A, B and C (common effect), VT held. b2 in the direction of injury should be near 0.15 on PFVC; b1 near 0.", "",
          kable(pooled %>% transmute(marker = mlab[marker], design, alt = LAB[alt], sites = k,
                                     `b2 injury (95% CI)` = sprintf("%.3f (%.3f, %.3f)", b2_inj, b2_inj - 1.96 * se, b2_inj + 1.96 * se),
                                     `b1 (95% CI)` = sprintf("%.3f (%.3f, %.3f)", b1, b1 - 1.96 * se1, b1 + 1.96 * se1)) %>% arrange(marker, design, alt)), "")
}
if (nrow(h_obs)) md <- c(md, "**Direct comparison at each synthetic site (PFVC planted):**", "",
                         kable(h_obs %>% transmute(site, marker = mlab[marker], pair = paste(LAB[alt_i], "vs", LAB[alt_j]),
                                                   verdict = case_when(verdict == "i preferred" ~ LAB[alt_i], verdict == "j preferred" ~ LAB[alt_j], TRUE ~ verdict)) %>%
                                 pivot_wider(names_from = site, values_from = verdict) %>% arrange(marker, pair)), "")
# ---- 7. Joint models ----
jm <- bind_rows(lapply(list.files(root, pattern = "^injury_jm_.*\\.csv$", recursive = TRUE, full.names = TRUE), function(f) read_csv(f, show_col_types = FALSE)))
if (nrow(jm)) md <- c(md, "## 7. Joint models (death, extubation and, for creatinine, RRT as competing causes)", "",
                      "Two-term size forms of the figure-4 joint models, unadjusted. On synthetic CLIF with nothing planted, these rows test the plumbing, not a hypothesis: b2 should be near 0 and the chains should mix (R-hat <= 1.1).", "",
                      kable(jm %>% filter(part == "divergence") %>% transmute(site, marker, adjustment, candidate = form, rrt = rrt_cause,
                                         `b1 (95% CrI)` = sprintf("%.3f (%.3f, %.3f)", b1, b1_lo, b1_hi), `b2 (95% CrI)` = sprintf("%.3f (%.3f, %.3f)", b2, b2_lo, b2_hi),
                                         `R-hat b2` = f2(rhat_b2), patients = n_patients)), "")
if (!is.null(tm)) md <- c(md, "## Compute", "", kable(tm %>% transmute(marker = mlab[marker], stage, replicates, minutes = round(seconds / 60, 1), errors)), "")

writeLines(enc2utf8(md), file.path(out_dir, "injury_report.md"), useBytes = TRUE)
old <- setwd(out_dir); markdown::mark_html("injury_report.md", output = "injury_report.html", options = "+embed_resources"); setwd(old)
message("injury_report: ", file.path(out_dir, "injury_report.html"))
