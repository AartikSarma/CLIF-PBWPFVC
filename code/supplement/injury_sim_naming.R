# =============================================================================
# Injury surrogate simulation: what a site would name, per replicate
# =============================================================================
# INJURY_SYNTHETIC_READING.md, amendment 1 (post hoc). injury_sim_gated.R scores each
# pair on its own. A site compares every pair at once, so this script scores each
# replicate (control_did pairs, gated by rule_both; platelets and creatinine; planted
# and null scenarios without a second confounder, site A):
#   truth_named      the planted size is named in at least one pair
#   any_wrong_named  some other size is named in at least one pair
#   truth_only       the truth is named and nothing else is
#   wins_all_truth   the truth is named against every other candidate
#   wins_all_wrong   another size is named against every other candidate
# The "wins every pair" rule was defined after seeing these results.
# Usage: PBWPFVC_INJURY_SIM_TAG=<tag> uvr run code/supplement/injury_sim_naming.R
# Output: <results>/All sites/surrogate/injury_sim<tag>/injury_sim_naming.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source("utils/config.R")
D <- file.path(config$results_directory, "All sites", "surrogate", paste0("injury_sim", Sys.getenv("PBWPFVC_INJURY_SIM_TAG", "")))
scen <- read_csv(file.path(D, "injury_sim_scenarios.csv"), show_col_types = FALSE) %>% select(marker, cell, scenario, truth)
r <- bind_rows(lapply(c("platelets","creatinine"), function(m) { x <- readRDS(file.path(D, "checkpoints", paste0(m, "_grid.rds")))[[2]]
  rule <- x$rule %>% filter(rule == "rule_both") %>% select(marker, alt, site, cell, rep, supports)
  h <- x$h2h %>% filter(design == "control_did") %>%
    left_join(rule %>% rename(alt_i = alt, sup_i = supports), by = c("marker","alt_i","site","cell","rep")) %>%
    left_join(rule %>% rename(alt_j = alt, sup_j = supports), by = c("marker","alt_j","site","cell","rep"))
  wins <- bind_rows(h %>% filter(verdict %in% "i preferred", sup_i %in% TRUE) %>% transmute(marker, site, cell, rep, size = alt_i, other = alt_j),
                     h %>% filter(verdict %in% "j preferred", sup_j %in% TRUE) %>% transmute(marker, site, cell, rep, size = alt_j, other = alt_i))
  named <- wins %>% distinct(marker, site, cell, rep, size)
  npair <- n_distinct(c(h$alt_i, h$alt_j)) - 1
  winner <- wins %>% count(marker, site, cell, rep, size) %>% filter(n == npair) %>% select(marker, site, cell, rep, winner = size)
  allrep <- h %>% distinct(marker, site, cell, rep)
  allrep %>% left_join(scen, by = c("marker","cell")) %>% filter(!grepl("\\+", scenario), !grepl("_ventilation$|^age_|^vt_", scenario)) %>%
    left_join(named %>% group_by(marker, site, cell, rep) %>% summarise(sizes = list(size), .groups = "drop"), by = c("marker","site","cell","rep")) %>%
    left_join(winner %>% group_by(marker, site, cell, rep) %>% summarise(winner = first(winner), .groups = "drop"), by = c("marker","site","cell","rep")) %>%
    mutate(any_wrong = mapply(function(s, t) any(!is.null(s) & s != t), sizes, truth), truth_named = mapply(function(s, t) t %in% s, sizes, truth))
}))
out <- (r %>% group_by(marker, scenario) %>% summarise(reps = n(), wins_all_truth = round(mean(winner %in% truth), 3), wins_all_wrong = round(mean(!is.na(winner) & winner != truth), 3), truth_only = round(mean(truth_named & !any_wrong), 3), truth_named = round(mean(truth_named), 3), any_wrong_named = round(mean(any_wrong), 3), .groups = "drop"))
write_csv(out, file.path(D, "injury_sim_naming.csv"))
print(as.data.frame(out))
