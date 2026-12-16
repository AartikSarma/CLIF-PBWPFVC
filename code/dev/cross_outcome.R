# Cross-outcome pattern over pipeline draws (dev; synthetic data only).
# For each world and draw, records whether the unadjusted 95% interval excludes zero in the
# direction a lung-size effect predicts for death (04 gamma), compliance and pressure-support VT
# (05 b2) and the platelet and creatinine slopes (06 gamma, injury direction), and counts draws
# with signals in death, compliance and at least one marker slope ("all three", with a 95%
# Wilson interval) and in death alone. The criterion was set after the first results.
# Usage: Rscript code/dev/cross_outcome.R draws.csv[.gz] [out.csv]
#   draws: rows of planted_core_recovery.R output with a draw column (world, analysis,
#   estimand, lo, draw).
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(trailingOnly = TRUE)
d <- read.csv(a[[1]], stringsAsFactors = FALSE)
keys <- tibble::tribble(~measure, ~analysis, ~estimand,
  "death", "04 death (T7)", "gamma",
  "compliance", "05 compliance (T4)", "b2 (log PFVC)",
  "psv_vt", "05 PS tidal volume (T5)", "b2 (log PFVC)",
  "platelets", "06 platelets slope, ventilated", "gamma (injury direction)",
  "creatinine", "06 creatinine slope, ventilated", "gamma (injury direction)")
wilson <- function(k, n, z = 1.96) { p <- k / n; c <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); c(max(0, c - h), min(1, c + h)) }
sig <- d %>% inner_join(keys, by = c("analysis", "estimand")) %>% mutate(world = ifelse(world == "" | is.na(world), "null", world),
  signal = as.numeric(lo) > 0) %>% select(world, draw, measure, signal) %>%
  tidyr::pivot_wider(names_from = measure, values_from = signal, values_fill = FALSE)
res <- sig %>% mutate(all_three = death & compliance & (platelets | creatinine),
                      death_alone = death & !compliance & !(platelets | creatinine)) %>%
  group_by(world) %>% summarise(draws = n(), across(c(death, compliance, psv_vt, platelets, creatinine, all_three, death_alone), sum), .groups = "drop") %>%
  rowwise() %>% mutate(all_three_lo = 100 * wilson(all_three, draws)[1], all_three_hi = 100 * wilson(all_three, draws)[2]) %>% ungroup()
print(as.data.frame(res))
if (length(a) > 1) write.csv(res, a[[2]], row.names = FALSE)
