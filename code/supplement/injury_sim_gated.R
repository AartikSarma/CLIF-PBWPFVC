# =============================================================================
# Injury surrogate simulation: the direct comparison gated by the decision rule
# =============================================================================
# Plan: INJURY_SURROGATE_PLAN.md, design C. A size is named only where the rule
# supports a strain effect on it. injury_sim.R scores the pairwise verdicts ungated;
# this script reads its replicate-level checkpoints and scores, for the outcomes with a
# no-support control (platelets, creatinine), each pair in the h2h design (control_did):
#   named_i = (verdict "i preferred") and (rule_both supports alt_i in that replicate)
# Run after injury_sim.R. Synthetic data only (the checkpoints hold simulated replicates).
# Output: <results>/All sites/surrogate/injury_sim/injury_sim_h2h_gated.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source("utils/config.R")
# PBWPFVC_INJURY_SIM_TAG names a tagged run of injury_sim.R (e.g. "_x5_acute_plain"); default the untagged run
sim_dir <- file.path(config$results_directory, "All sites", "surrogate", paste0("injury_sim", Sys.getenv("PBWPFVC_INJURY_SIM_TAG", "")))
scen <- read_csv(file.path(sim_dir, "injury_sim_scenarios.csv"), show_col_types = FALSE) %>% select(marker, cell, scenario, truth, kind)
files <- list.files(file.path(sim_dir, "checkpoints"), pattern = "^(platelets|creatinine)_(grid|sites)\\.rds$", full.names = TRUE)
if (!length(files)) stop("no checkpoints in ", sim_dir, ": run injury_sim.R first")
out <- bind_rows(lapply(files, function(f) {
  stage <- sub(".*_(grid|sites)\\.rds$", "\\1", basename(f))
  x <- readRDS(f)[[2]]
  rule <- x$rule %>% filter(rule == "rule_both") %>% select(marker, alt, site, cell, rep, supports)
  x$h2h %>% filter(design == "control_did") %>%
    left_join(rule %>% rename(alt_i = alt, sup_i = supports), by = c("marker", "alt_i", "site", "cell", "rep")) %>%
    left_join(rule %>% rename(alt_j = alt, sup_j = supports), by = c("marker", "alt_j", "site", "cell", "rep")) %>%
    mutate(stage = stage,
           named_i = verdict %in% "i preferred" & sup_i %in% TRUE,
           named_j = verdict %in% "j preferred" & sup_j %in% TRUE)
})) %>% left_join(scen, by = c("marker", "cell"))
res <- out %>%
  mutate(truth_in = alt_i == truth | alt_j == truth,
         named_truth = ifelse(alt_i == truth, named_i, ifelse(alt_j == truth, named_j, NA)),
         named_other = ifelse(alt_i == truth, named_j, ifelse(alt_j == truth, named_i, named_i | named_j))) %>%
  group_by(marker, stage, site, cell, scenario, truth, kind, alt_i, alt_j) %>%
  summarise(reps = n(), named_truth = mean(named_truth), named_wrong = mean(named_other),
            ungated_named = mean(verdict %in% c("i preferred", "j preferred")), .groups = "drop")
write_csv(res, file.path(sim_dir, "injury_sim_h2h_gated.csv"))
message("injury_sim_gated: ", nrow(res), " rows -> ", sim_dir)
