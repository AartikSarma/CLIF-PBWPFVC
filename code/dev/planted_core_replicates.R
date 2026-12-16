# Summarise planted_core_recovery.R over replicate draws of the worlds.
# Usage: Rscript code/dev/planted_core_replicates.R out.csv draw1.csv [draw2.csv ...]
# Per world x analysis x estimand: draws, mean planted, mean estimate, mean bias, empirical
# SD of the estimate, mean SE, coverage of the planted value and the share excluding 0.
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(trailingOnly = TRUE); out <- a[[1]]
d <- bind_rows(lapply(seq_along(a[-1]), function(i) mutate(read.csv(a[-1][[i]]), draw = i, n = as.character(n))))
s <- d %>% filter(!is.na(planted), !is.na(se)) %>% group_by(world, analysis, estimand) %>%
  summarise(draws = n(), planted = mean(planted), mean_est = mean(est), bias = mean(est - planted),
            emp_sd = if (n() > 1) sd(est) else NA_real_, mean_se = mean(se),
            coverage = mean(covered), excludes_0 = mean(excludes_0), .groups = "drop")
aic <- d %>% filter(estimand == "delta AIC") %>% group_by(world, analysis, estimand) %>%
  summarise(draws = n(), mean_est = mean(est), favours_pfvc = mean(est < -2), .groups = "drop")
write.csv(bind_rows(s, aic), out, row.names = FALSE)
