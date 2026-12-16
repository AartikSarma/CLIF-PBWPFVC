# =============================================================================
# Compliance redraws with the pipeline's own index-record selection (dev only)
# =============================================================================
# mech_redraw.R redraws one index record per patient and drops a patient whose record
# fails the quality limits. The pipeline instead removes the failing plateau and takes
# the patient's first qualifying record with a driving pressure within 6 h of the first
# ventilator record (tier 1), else the first qualifying record (tier 2), as
# code/cohort/derive_variables.R does. This script redraws the plateau on every
# candidate record (each record's planted noise, the patient's shared compliance),
# applies the limits row by row, repeats that selection, and refits the 05 compliance
# model with the selected record's VT and PEEP. MS_CHECK=1 first applies the selection
# to the draw-0 null world's own plateaus and checks it reproduces the pipeline's index.
#
# Usage: Rscript code/dev/mech_select.R <intermediate root> <out.csv>
#        env MS_DRAWS (1000), MS_CORES (4), MS_MODE=redraw|confmech
# Every number this writes is synthetic.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(splines); library(parallel) })
source(file.path("code", "lib", "surrogate_common.R"))
a <- commandArgs(trailingOnly = TRUE); iroot <- a[1]; out <- a[2]
R1 <- as.integer(Sys.getenv("MS_DRAWS", "1000")); CORES <- as.integer(Sys.getenv("MS_CORES", "4"))
MODE <- Sys.getenv("MS_MODE", "redraw")
C0 <- 34.2; B <- c(null = 0, small = 0.5, large = 1, confnull = 0)
d0 <- file.path(iroot, "synthetic_core_null")
vent <- read_parquet(file.path(d0, "analysis_surrogate.parquet")) %>% prepare_surrogate() %>% valid_cohort() %>%
  add_severity() %>% filter(cohort == "vent") %>% mutate(log_pfvc = log(pfvc))
cols <- c("hospitalization_id", "recorded_offset_s", "has_all_data", "sf_ratio", "tidal_volume_set", "peep_set",
          "plateau_pressure_obs", "dp", "crs")
e0 <- read_parquet(file.path(d0, "analysis_all_eligible_timepoints.parquet"), col_select = all_of(cols))
t0 <- e0 %>% group_by(hospitalization_id) %>% summarise(t0 = min(recorded_offset_s), .groups = "drop")
q <- e0 %>% filter(has_all_data, sf_ratio < 315, hospitalization_id %in% vent$hospitalization_id) %>%
  left_join(t0, by = "hospitalization_id") %>% arrange(hospitalization_id, recorded_offset_s) %>%
  mutate(win = recorded_offset_s <= t0 + 6 * 3600, key = paste(hospitalization_id, recorded_offset_s))
# planted plateau rows: rows carrying a plateau in any of the 80 pipeline cohorts (a row is
# blanked only when it fails the limits, so the union recovers rows blanked in some draws)
dirs <- list.files(iroot, pattern = "^synthetic_core_(null|small|large|confnull)(_r[0-9]+)?$", full.names = TRUE)
pk <- unique(unlist(lapply(dirs, function(d) {
  x <- read_parquet(file.path(d, "analysis_all_eligible_timepoints.parquet"),
                    col_select = c("hospitalization_id", "recorded_offset_s", "plateau_pressure_obs"))
  x <- x[!is.na(x$plateau_pressure_obs), ]; paste(x$hospitalization_id, x$recorded_offset_s) })))
q$cand <- q$key %in% pk
message(sprintf("mech_select: %d cohorts; %d qualifying rows, %d with a planted plateau, %d patients with one",
                length(dirs), nrow(q), sum(q$cand), n_distinct(q$hospitalization_id[q$cand])))
xs <- read_parquet(file.path(d0, "analysis_cross_sectional_ungated.parquet")) %>% filter(is.finite(pfvc))
lp_mean <- mean(log(xs$pfvc))
pid <- match(q$hospitalization_id, vent$hospitalization_id)
# selection: tier 1 = first row in the window with dp; tier 2 = first qualifying row
select_index <- function(dp_ok) {
  ord <- seq_len(nrow(q))
  t1 <- tapply(ifelse(dp_ok & q$win, ord, NA), q$hospitalization_id, function(z) suppressWarnings(min(z, na.rm = TRUE)))
  first <- tapply(ord, q$hospitalization_id, min)
  idx <- ifelse(is.finite(t1), t1, first)[as.character(vent$hospitalization_id)]
  as.integer(idx)
}
f_crs <- log_crs ~ log_pbw + log_pfvc + log_vt + peep_set + zlsf + ns(bmi, 3)
f_adj <- update(f_crs, . ~ . + ns(age, 4) + race3)
fit <- function(f, d) { m <- lm(f, data = d); cf <- coef(m); V <- vcov(m)
  c(b2 = cf[["log_pfvc"]], se2 = sqrt(V["log_pfvc", "log_pfvc"]), b1 = cf[["log_pbw"]], se1 = sqrt(V["log_pbw", "log_pbw"]), n = nobs(m)) }
frame <- function(idx, dpv) {
  d <- vent; d$tidal_volume_set <- q$tidal_volume_set[idx]; d$peep_set <- q$peep_set[idx]
  d$crs_sel <- q$tidal_volume_set[idx] / dpv[idx]; d$log_vt <- log(d$tidal_volume_set)
  d <- d[is.finite(d$crs_sel) & d$crs_sel > 0 & !is.na(dpv[idx]), ]; d$log_crs <- log(d$crs_sel); d }
if (Sys.getenv("MS_CHECK", "1") == "1") {
  idx <- select_index(!is.na(q$dp)); d <- frame(idx, q$dp)
  j <- inner_join(vent %>% select(hospitalization_id, crs), d %>% select(hospitalization_id, crs_sel), by = "hospitalization_id")
  message(sprintf("check on draw-0 null: %d patients with compliance (pipeline %d); max |difference| %.2e",
                  nrow(d), sum(!is.na(vent$crs) & vent$crs > 0), max(abs(j$crs - j$crs_sel), na.rm = TRUE)))
}
redraw_dp <- function(dc, limits) {   # dc: patient-level log-compliance shift + noise
  crs_i <- C0 * exp(dc)[pid]
  dp <- q$tidal_volume_set / crs_i * exp(rnorm(nrow(q), 0, 0.03))
  plat <- round(pmin(q$peep_set + pmax(dp, 1), 60), 1); dpo <- plat - q$peep_set; cr <- q$tidal_volume_set / dpo
  ok <- q$cand & dpo > 0 & (!limits | (dpo >= 5 & dpo <= 40 & cr >= 5 & cr <= 150 & plat >= 5 & plat <= 100))
  ifelse(ok, dpo, NA_real_)
}
if (MODE == "redraw") {
  jobs <- expand.grid(w = c("null", "small", "large"), r = seq_len(R1), limits = c(TRUE, FALSE), stringsAsFactors = FALSE)
  res <- mclapply(seq_len(nrow(jobs)), function(k) {
    j <- jobs[k, ]; set.seed(6e6 + 1e4 * match(j$w, names(B)) + j$r)
    dc <- B[[j$w]] * (vent$log_pfvc - lp_mean) + rnorm(nrow(vent), 0, 0.25)
    dpv <- redraw_dp(dc, j$limits); d <- frame(select_index(!is.na(dpv)), dpv)
    data.frame(world = j$w, draw = j$r, limits = j$limits, model = "pipeline", t(fit(f_crs, d)), truth = B[[j$w]])
  }, mc.cores = CORES)
} else {
  age_c <- vent$age - mean(vent$age); blk <- as.numeric(vent$race3 == "Black"); blk <- blk - mean(blk)
  jobs <- expand.grid(r = seq_len(R1), limits = c(TRUE, FALSE))
  res <- mclapply(seq_len(nrow(jobs)), function(k) {
    j <- jobs[k, ]; set.seed(6.9e6 + j$r)
    dc <- -0.005 * age_c + 0.08 * blk + rnorm(nrow(vent), 0, 0.25)
    dpv <- redraw_dp(dc, j$limits); d <- frame(select_index(!is.na(dpv)), dpv)
    data.frame(world = "confmech", draw = j$r, limits = j$limits, model = c("pipeline", "age_race"),
               rbind(fit(f_crs, d), fit(f_adj, d)), truth = 0, row.names = NULL)
  }, mc.cores = CORES)
}
write.csv(bind_rows(res), out, row.names = FALSE)
