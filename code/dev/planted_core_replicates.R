# Summarise planted_core_recovery.R over replicate draws of the worlds (ADEMP performance measures).
# Usage: Rscript code/dev/planted_core_replicates.R out.csv draw1.csv [draw2.csv ...]
# Per world x analysis x estimand: draws, planted value, mean estimate, bias, empirical SD of the
# estimate, mean model SE, their ratio, coverage of the planted value, share excluding 0 (rejection),
# each with its Monte Carlo SE (Morris, White and Crowther 2019). Delta AIC rows: mean and share < -2.
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(trailingOnly = TRUE); out <- a[[1]]
d <- bind_rows(lapply(seq_along(a[-1]), function(i) mutate(read.csv(a[-1][[i]]), draw = i, n = as.character(n))))
mcse_p <- function(p, n) sqrt(p * (1 - p) / n)
s <- d %>% filter(!is.na(planted), !is.na(se), is.finite(est)) %>% group_by(world, analysis, estimand) %>%
  summarise(draws = n(), planted = mean(planted), mean_est = mean(est), bias = mean(est - planted),
            emp_sd = if (n() > 1) sd(est) else NA_real_, mean_se = mean(se),
            coverage = mean(covered), excludes_0 = mean(excludes_0), .groups = "drop") %>%
  mutate(mcse_bias = emp_sd / sqrt(draws), mcse_emp_sd = emp_sd / sqrt(2 * (draws - 1)),
         sd_se_ratio = emp_sd / mean_se, mcse_coverage = mcse_p(coverage, draws), mcse_excludes_0 = mcse_p(excludes_0, draws))
aic <- d %>% filter(estimand == "delta AIC") %>% group_by(world, analysis, estimand) %>%
  summarise(draws = n(), mean_est = mean(est), emp_sd = sd(est), favours_pfvc = mean(est < -2), .groups = "drop") %>%
  mutate(mcse_bias = emp_sd / sqrt(draws), mcse_favours = mcse_p(favours_pfvc, draws))
write.csv(bind_rows(s, aic), out, row.names = FALSE)
