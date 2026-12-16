# =============================================================================
# Marker-slope redraw study for the planted-core validation (dev only)
# =============================================================================
# The 06 slope analysis is a least-squares fit on a fixed cohort, so, like death and
# mechanics, it can be redrawn many times. This script keeps the draw-0 null world's
# cohort, panel times and patients, and redraws every platelet and creatinine value
# from the planting model (make_planted_core.R): a patient level, the native median
# course slope plus a patient's own slope (native SD), the planted strain term
# beta x s x (days on the ventilator) in the injury direction, measurement error (native
# SD) and the lab's rounding. It then refits 06's unadjusted design (fit_twoterm, the
# pipeline's own code) and reports gamma in the injury direction.
# Usage: Rscript code/dev/marker_redraw.R <base labs parquet> <out.csv>
#        env MK_DRAWS (default 1000), MK_CORES (4), MK_MODE=concord (refit the draw-0 panel
#        as it stands, to check against the pipeline's own 06 output), MK_DESIGNS (comma list of
#        06 designs, default "unadjusted"; e.g. unadjusted,free_age,free_sex,free_height,free_race;
#        every design refits the same redraws)
# Run with PBWPFVC_SITE_NAME / PBWPFVC_TABLES_PATH set to the draw-0 null world.
# Every number this writes is synthetic.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(parallel) })
source("utils/config.R")
source(here::here("code", "lib", "biotrauma_grid.R")); source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "lib", "surrogate_common.R")); source(here::here("code", "lib", "injury_common.R"))
args <- commandArgs(trailingOnly = TRUE); base_labs <- args[1]; out <- args[2]
R1 <- as.integer(Sys.getenv("MK_DRAWS", "1000")); CORES <- as.integer(Sys.getenv("MK_CORES", "4"))
MODE <- Sys.getenv("MK_MODE", "redraw")
BETA <- c(null = 0, small = 0.05, large = 0.15)
MK <- c(platelets = "platelet_count", creatinine = "creatinine"); DIG <- c(platelets = 0, creatinine = 2)

patients <- as.data.frame(load_causal_patients(config))
pa <- with_alt(patients, "pfvc")
DESIGNS <- strsplit(Sys.getenv("MK_DESIGNS", "unadjusted"), ",")[[1]]
des <- causal_designs(TRUE) %>% filter(design %in% DESIGNS) %>% mutate(arm = "ventilated")
stopifnot(nrow(des) == length(DESIGNS))
xs <- read_parquet(file.path(config$intermediate_site, "analysis_cross_sectional_ungated.parquet")) %>%
  filter(is.finite(pbw), is.finite(pfvc), is.finite(vtpbw), vtpbw > 0) %>%
  mutate(s = log(vtpbw * pbw / pfvc), s = s - mean(s)) %>% select(id = hospitalization_id, s)
vp <- patients %>% filter(vent == 1) %>% select(id, t0, t_off_d) %>% inner_join(xs, by = "id")
labs <- read_parquet(base_labs)
course <- function(cat) {   # make_planted_core.R's native_course
  d <- labs %>% filter(lab_category == cat, !is.na(lab_value_numeric), lab_value_numeric > 0) %>%
    inner_join(vp %>% select(id, t0, t_off_d), by = c("hospitalization_id" = "id")) %>%
    mutate(t = as.numeric(difftime(lab_collect_dttm, lubridate::force_tz(t0, "UTC"), units = "days"))) %>%
    filter(t >= 0, t <= pmin(dplyr::coalesce(t_off_d, 7), 7))
  f <- d %>% group_by(hospitalization_id) %>% filter(n() >= 3, diff(range(t)) >= 1) %>%
    group_modify(function(g, ...) { m <- lm(log(lab_value_numeric) ~ t, data = g); sm <- summary(m)
      tibble(slope = coef(m)[2], se = coef(sm)[2, 2], resid_sd = sm$sigma) })
  list(mean = median(f$slope), sd = sqrt(max(var(f$slope) - mean(f$se^2, na.rm = TRUE), 1e-4)), err = median(f$resid_sd, na.rm = TRUE))
}
fit1 <- function(panel, sign) bind_rows(lapply(seq_len(nrow(des)), function(k) {
  f <- fit_twoterm(des[k, ], pa, panel, "gaussian")
  tibble(design = des$design[k], gamma = -sign * f$b2, se = f$se_b2, n = f$n_patients) }))
res <- list()
for (m in names(MK)) {
  panel <- as.data.frame(load_injury_outcome(config, patients, m)); sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
  if (MODE == "concord") { res[[m]] <- tibble(marker = m, world = "null", draw = 0, fit1(panel, sign)); next }
  cr <- course(MK[[m]]); message(m, ": course ", paste(names(cr), signif(unlist(cr), 3), collapse = " "))
  lev <- panel %>% group_by(id) %>% summarise(lev = first(y))
  pp <- panel %>% left_join(lev, by = "id") %>% left_join(vp %>% select(id, s, t_off_d), by = "id") %>%
    mutate(s = dplyr::coalesce(s, 0), tp = pmax(t, 0), vtd = pmin(tp, dplyr::coalesce(t_off_d, Inf)))
  ids <- unique(pp$id); ix <- match(pp$id, ids)
  for (w in names(BETA)) {
    one <- function(r) { set.seed(20261218 + 10000 * match(w, names(BETA)) + r)
      own <- rnorm(length(ids), 0, cr$sd)[ix]
      y <- pp$lev + (cr$mean + own) * pp$tp + sign * BETA[[w]] * pp$s * pp$vtd + rnorm(nrow(pp), 0, cr$err)
      d <- pp; d$y <- log(pmax(round(exp(y), DIG[[m]]), 10^-DIG[[m]]))
      tibble(marker = m, world = w, draw = r, fit1(d[, c("id", "phase", "t", "y")], sign)) }
    res[[paste(m, w)]] <- bind_rows(mclapply(seq_len(R1), one, mc.cores = CORES))
    message(m, " ", w, ": mean gamma ", signif(mean(res[[paste(m, w)]]$gamma), 3))
  }
}
write.csv(bind_rows(res), out, row.names = FALSE)
