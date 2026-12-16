# =============================================================================
# Mechanics-outcome redraw study for the planted-core validation (dev only)
# =============================================================================
# The 05 mechanics analyses (compliance T4, pressure-support VT T5) are least-squares
# fits on a fixed cohort, so, like death, they can be redrawn many times. This script
# keeps the draw-0 cohort and redraws each patient's index compliance and median
# pressure-support VT from the planting model (make_planted_core.R), passes them
# through the pipeline's row-level quality limits (outlier_thresholds_respiratory_support.csv:
# driving pressure 5-40, compliance 5-150, plateau 5-100 cmH2O; PS VT 200-1000 mL), and
# refits the pipeline's 05 models (unadjusted). It also redraws without the quality
# limits, to test whether they explain the small shortfall in the compliance coefficient.
#
# Simplifications (stated in the manuscript): compliance comes from one index record per
# patient; a patient whose index record fails the limits is dropped (the pipeline may
# fall back to another record in the index window); pressure-support VT is the median of
# as many rows as the patient has in the draw-0 tables.
#
# Usage: Rscript code/dev/mech_redraw.R <intermediate root> <out.csv>
#        env MR_DRAWS (default 1000), MR_CORES (4), MR_MODE=concord (refit on the 20
#        pipeline draws of each world instead of redrawing), MR_MODE=confmech (age and
#        race act on compliance directly; no size effect); MR_LIMITS=0 drops the row-level
#        quality limits in confmech mode (default 1 keeps them)
# Every number this writes is synthetic.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(splines); library(parallel) })
source(file.path("code", "lib", "surrogate_common.R"))

args <- commandArgs(trailingOnly = TRUE)
iroot <- args[1]; out <- args[2]
R1 <- as.integer(Sys.getenv("MR_DRAWS", "1000"))
CORES <- as.integer(Sys.getenv("MR_CORES", "4"))
MODE <- Sys.getenv("MR_MODE", "redraw")
LIMITS <- Sys.getenv("MR_LIMITS", "1") != "0"
C0 <- 34.2; V0 <- 446  # native medians (make_planted_core.R log)
B <- c(null = 0, small = 0.5, large = 1, confnull = 0)

load_vent <- function(dir) read_parquet(file.path(dir, "analysis_surrogate.parquet")) %>% prepare_surrogate() %>%
  valid_cohort() %>% add_severity() %>% filter(cohort == "vent") %>%
  mutate(log_vt = log(tidal_volume_set), log_pfvc = log(pfvc))
f_crs <- log_crs ~ log_pbw + log_pfvc + log_vt + peep_set + zlsf + ns(bmi, 3)
f_psv <- log_psv ~ log_pbw + log_pfvc + psv_ps + psv_peep
fit <- function(f, d) {
  m <- lm(f, data = d); cf <- coef(m); V <- vcov(m)
  c(b2 = cf[["log_pfvc"]], se2 = sqrt(V["log_pfvc", "log_pfvc"]), b1 = cf[["log_pbw"]], se1 = sqrt(V["log_pbw", "log_pbw"]), n = nobs(m))
}

if (MODE == "concord") {
  res <- list()
  for (w in names(B)) for (r in 0:19) {
    dir <- file.path(iroot, paste0("synthetic_core_", w, if (r > 0) paste0("_r", r) else ""))
    v <- load_vent(dir)
    a <- fit(f_crs, v %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs)))
    b <- fit(f_psv, v %>% filter(!is.na(psv_vt), psv_vt > 0) %>% mutate(log_psv = log(psv_vt)))
    res[[length(res) + 1]] <- data.frame(world = w, draw = r, outcome = c("compliance", "psv"), rbind(a, b), row.names = NULL)
  }
  write.csv(bind_rows(res), out, row.names = FALSE); quit(save = "no")
}

# draw-0 cohort; which patients have a compliance value / PS rows in any draw-0 world
d0 <- file.path(iroot, paste0("synthetic_core_", names(B)))
vs <- lapply(d0, load_vent)
v <- vs[[1]]
has_crs <- Reduce(union, lapply(vs, function(x) x$hospitalization_id[!is.na(x$crs)]))
psrows <- bind_rows(lapply(vs, function(x) x %>% filter(!is.na(psv_rows)) %>% select(hospitalization_id, psv_rows, psv_ps, psv_peep))) %>%
  group_by(hospitalization_id) %>% summarise(n_rows = max(psv_rows), psv_ps = first(psv_ps), psv_peep = first(psv_peep), .groups = "drop")
# centring as the planting code does: over the ungated ventilated hospitalizations
xs <- read_parquet(file.path(d0[1], "analysis_cross_sectional_ungated.parquet")) %>% filter(is.finite(pfvc))
lp_mean <- mean(log(xs$pfvc)); gm <- exp(lp_mean)
vc <- v %>% filter(hospitalization_id %in% has_crs, is.finite(tidal_volume_set), is.finite(peep_set))
vp <- v %>% select(-psv_ps, -psv_peep) %>% inner_join(psrows, by = "hospitalization_id")
message(sprintf("mech_redraw: %d patients with compliance, %d with PS rows (%d rows)", nrow(vc), nrow(vp), sum(vp$n_rows)))

one_draw <- function(w, seed, limits) {
  set.seed(seed)
  b <- B[[w]]
  crs_t <- C0 * exp(b * (vc$log_pfvc - lp_mean) + rnorm(nrow(vc), 0, 0.25))
  dp <- vc$tidal_volume_set / crs_t * exp(rnorm(nrow(vc), 0, 0.03))
  plat <- round(pmin(vc$peep_set + pmax(dp, 1), 60), 1)
  dpo <- plat - vc$peep_set; crs_new <- vc$tidal_volume_set / dpo
  ok <- dpo > 0 & (!limits | (dpo >= 5 & dpo <= 40 & crs_new >= 5 & crs_new <= 150 & plat >= 5 & plat <= 100))
  # crs_new, not crs: inside mutate() a bare crs would pick up the cohort's observed column
  a <- fit(f_crs, vc[ok, ] %>% mutate(log_crs = log(crs_new[ok])))
  u <- rnorm(nrow(vp), 0, 0.15)
  med <- vapply(seq_len(nrow(vp)), function(i) {
    x <- round(pmin(pmax(V0 * (vp$pfvc[i] / gm)^b * exp(u[i] + rnorm(vp$n_rows[i], 0, 0.08)), 120), 1400))
    x <- x[x >= 100 & x <= 1500]; if (limits) x <- x[x >= 200 & x <= 1000]
    if (length(x)) median(x) else NA_real_ }, 0)
  okp <- is.finite(med)
  p <- fit(f_psv, vp[okp, ] %>% mutate(log_psv = log(med[okp])))
  data.frame(world = w, seed = seed, limits = limits, outcome = c("compliance", "psv"), rbind(a, p), truth = b, row.names = NULL)
}
# --- MR_MODE=confmech: no size effect on compliance, but age and race act on it directly
# (illustrative strengths), refit with the pipeline model and with age and race added
if (MODE == "confmech") {
  age_c <- vc$age - mean(vc$age); blk <- as.numeric(vc$race3 == "Black"); blk <- blk - mean(blk)
  DC <- -0.005 * age_c + 0.08 * blk
  f_adj <- update(f_crs, . ~ . + ns(age, 4) + race3)
  res <- mclapply(seq_len(R1), function(r) {
    set.seed(9e6 + r)
    crs_t <- C0 * exp(DC + rnorm(nrow(vc), 0, 0.25))
    dp <- vc$tidal_volume_set / crs_t * exp(rnorm(nrow(vc), 0, 0.03))
    plat <- round(pmin(vc$peep_set + pmax(dp, 1), 60), 1)
    dpo <- plat - vc$peep_set; crs_new <- vc$tidal_volume_set / dpo
    ok <- dpo > 0 & (!LIMITS | (dpo >= 5 & dpo <= 40 & crs_new >= 5 & crs_new <= 150 & plat >= 5 & plat <= 100))
    d <- vc[ok, ] %>% mutate(log_crs = log(crs_new[ok]))
    data.frame(draw = r, limits = LIMITS, model = c("pipeline", "age_race"), rbind(fit(f_crs, d), fit(f_adj, d)), truth = 0, row.names = NULL)
  }, mc.cores = CORES)
  write.csv(bind_rows(res), out, row.names = FALSE); quit(save = "no")
}

jobs <- expand.grid(w = c("null", "small", "large"), r = seq_len(R1), limits = c(TRUE, FALSE), stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(jobs)), function(k) {
  j <- jobs[k, ]; one_draw(j$w, 8e6 + 1e4 * match(j$w, names(B)) + j$r, j$limits) }, mc.cores = CORES)
write.csv(bind_rows(res), out, row.names = FALSE)
