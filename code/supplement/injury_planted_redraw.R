# =============================================================================
# Planted synthetic CLIF, null world: is creatinine's excess slope on lambda chance?
# =============================================================================
# INJURY_SYNTHETIC_READING.md, amendment 1. Fits a simple random-slope model of log
# creatinine on day x (log PBW, lambda) to the planted draws (days 0.5-6.5 after
# intubation) of synthetic_clif_x3_null, then redraws the same patients' courses 20 times
# with make_planted_clif.R's procedure (same baseline, draw times, slope SD 0.080, error
# SD 0.106) and refits. Prints the observed coefficient and the redraw distribution.
# Synthetic only. Set PBWPFVC_SITE_NAME and PBWPFVC_TABLES_PATH to the null world. Run after make_planted_clif.R and the null world's 01-03, 21 and 22.
# =============================================================================
suppressPackageStartupMessages({library(dplyr);library(nlme)})
source("utils/config.R"); source(here::here("code", "20_biotrauma_grid.R")); source(here::here("code","supplement","causal_common.R"))
if (!grepl("^synthetic_clif_x[0-9]+_null$", config$site_name)) stop("run on a planted null world (PBWPFVC_SITE_NAME=synthetic_clif_x<k>_null, PBWPFVC_TABLES_PATH=<root>/null)")
P <- as.data.frame(load_causal_patients(config, vent_only = TRUE)) %>% filter(vent == 1)
labs <- read_parquet(file.path(config$output_dir, "cohort_labs_clean.parquet"))
b <- readRDS(list.files(config$output_dir, pattern="^jm_fit_creatinine_main_unadjusted_.*twoterm_pfvc", full.names=TRUE)[1])
pt <- as.data.frame(b$long_data) %>% distinct(hospitalization_id, lpbw_sd, ldisc_sd)
d <- labs %>% filter(lab_category == "creatinine") %>% inner_join(P %>% select(hospitalization_id = id, t0), by="hospitalization_id") %>%
  mutate(day = as.numeric(difftime(lab_collect_dttm, t0, units="days"))) %>% filter(day > -1, day < 6.5) %>% inner_join(pt, by="hospitalization_id") %>%
  mutate(log_y = log(lab_value_numeric)) %>% arrange(hospitalization_id, day)
b0 <- d %>% group_by(hospitalization_id) %>% summarise(b0 = first(log_y))
d <- d %>% left_join(b0, by="hospitalization_id") %>% filter(day > 0.5)
fitc <- function(dd) { f <- lme(log_y ~ day + lpbw_sd + ldisc_sd + lpbw_sd:day + ldisc_sd:day, random=~day|hospitalization_id, data=dd, control=lmeControl(opt="optim")); summary(f)$tTable["day:ldisc_sd",1] }
cat("observed:", round(fitc(d),4), "\n")
# per-patient OLS slope ~ ldisc, observed
ps <- d %>% group_by(hospitalization_id, ldisc_sd, lpbw_sd) %>% filter(n() >= 2) %>% summarise(sl = coef(lm(log_y ~ day))[2], n = n(), .groups="drop")
print(summary(lm(sl ~ ldisc_sd + lpbw_sd, data=ps))$coef)
ids <- unique(d$hospitalization_id)
est <- sapply(1:20, function(r) { set.seed(r); u <- setNames(rnorm(length(ids), 0, 0.080), ids)
  dd <- d %>% mutate(log_y = b0 + (0.022 + u[hospitalization_id]) * day + rnorm(n(), 0, 0.106)); fitc(dd) })
cat("redraws: mean", round(mean(est),4), "sd", round(sd(est),4), "\n"); print(round(est,4))
