# =============================================================================
# Death-outcome redraw study for the planted-core validation (dev only)
# =============================================================================
# The pipeline's replicate draws rebuild every cohort, so they are few (20). The death
# analyses (03 VT/PFVC vs VT/PBW, 04 T7) need only the death indicator, which the
# planting code draws from fixed covariates. This script keeps the draw-0 cohorts and
# redraws death many times from the planting model, refitting 03 and 04 exactly as the
# pipeline specifies them, plus models the pipeline does not run:
#   04 adjusted for age spline + race, and for age spline + race + sex.
# It adds harder confounded worlds (no strain effect):
#   confnl:  death rises non-linearly with age (hinge at 65) and faster in women, + race
#   confht:  death falls with height, + linear age, + race
# and scales the sample (patients resampled with replacement) to multisite sizes.
#
# Usage: Rscript code/dev/death_redraw.R <intermediate dir of a draw-0 world> <out.csv>
#        env DR_DRAWS (default 1000), DR_SCALE_DRAWS (200), DR_CORES (4)
# Every number this writes is synthetic.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(splines); library(parallel) })
source(file.path("code", "lib", "surrogate_common.R"))

args <- commandArgs(trailingOnly = TRUE)
idir <- args[1]; out <- args[2]
R1 <- as.integer(Sys.getenv("DR_DRAWS", "1000"))
RS <- as.integer(Sys.getenv("DR_SCALE_DRAWS", "200"))
CORES <- as.integer(Sys.getenv("DR_CORES", "4"))
centre <- function(x) x - mean(x, na.rm = TRUE)

# planting covariates: the ungated ventilated cohort, as make_planted_core.R builds them
xs <- read_parquet(file.path(idir, "analysis_cross_sectional_ungated.parquet")) %>%
  select(hospitalization_id, pbw, pfvc, vtpbw, age_at_admission, race_category, sex_category, height_cm) %>%
  filter(is.finite(pbw), is.finite(pfvc), is.finite(vtpbw), vtpbw > 0) %>%
  mutate(s = centre(log(vtpbw * pbw / pfvc)), age_c = centre(age_at_admission),
         black = as.numeric(coalesce(toupper(race_category) == "BLACK", FALSE)),
         fem = as.numeric(coalesce(sex_category == "Female", FALSE)), ht_c = centre(height_cm))
p0 <- 0.193  # native mortality of the planted hospitalizations (make_planted_core.R log)

# 04 frame (surrogate_setup.R) and 03 frame (03_vt_pfvc_vs_vt_pbw.R), death removed
vent <- read_parquet(file.path(idir, "analysis_surrogate.parquet")) %>% prepare_surrogate() %>% valid_cohort() %>%
  add_severity() %>% filter(cohort == "vent") %>% mutate(log_vt = log(tidal_volume_set)) %>% select(-deceased)
cs <- read_parquet(file.path(idir, "analysis_cross_sectional.parquet")) %>%
  mutate(sex_category = factor(sex_category, levels = c("Male", "Female")),
         race_category = factor(race_category, levels = c("WHITE", "BLACK", "OTHER")),
         age10 = age_at_admission / 10, sf10 = sf_ratio / 10) %>%
  select(hospitalization_id, vtpfvc, vtpbw, race_category, age10, sex_category, sofa_total, sf10)

# worlds: log-odds terms beyond qlogis(p0)
lp_world <- function(w, x) {
  switch(w,
    null = 0 * x$s, small = 1 * x$s, large = 3 * x$s,
    confnull = 0.03 * x$age_c + 0.4 * (x$black - mean(x$black)),
    confnl = { h <- pmax(x$age_at_admission - 65, 0); a <- 0.06 * h + 0.03 * h * x$fem
               centre(a) + 0.4 * (x$black - mean(x$black)) },
    confht = -0.03 * x$ht_c + 0.02 * x$age_c + 0.4 * (x$black - mean(x$black)))
}
truth <- c(null = 0, small = 1, large = 3, confnull = 0, confnl = 0, confht = 0)

adj04 <- c(none = "", age = "ns(age, 4)", sex = "female", height = "ns(height_cm, 3)", race = "race3",
           age_race = "ns(age, 4) + race3", age_race_sex = "ns(age, 4) + race3 + female")
cov03 <- c(full = "race_category + ns(age10, 4) + sex_category + sofa_total + sf10", severity = "sofa_total + sf10")

fit04 <- function(d, adj) {
  f <- as.formula(paste("deceased ~ log_pbw + log_alt + log_vt + zlsf", if (nzchar(adj)) paste("+", adj)))
  m <- suppressWarnings(glm(f, data = d, family = binomial()))
  cf <- coef(m); V <- vcov(m)
  c(gamma = -cf[["log_alt"]], se = sqrt(V["log_alt", "log_alt"]), b_vt = cf[["log_vt"]], b_pbw = cf[["log_pbw"]])
}
lam_sd <- function(d, adj) sd(resid(lm(as.formula(paste("lambda ~ log_pbw", if (nzchar(adj)) paste("+", adj))), data = d)))

one_draw <- function(w, seed, scale = 1, firth = FALSE) {
  set.seed(seed)
  x <- xs
  if (scale > 1) x <- x[sample.int(nrow(x), scale * nrow(x), replace = TRUE), ]
  x$deceased <- rbinom(nrow(x), 1, plogis(qlogis(p0) + lp_world(w, x)))
  dv <- inner_join(x[, c("hospitalization_id", "deceased")], vent, by = "hospitalization_id", relationship = "many-to-many")
  dv$log_alt <- log(dv$pfvc); dv$lambda <- dv$log_pbw - dv$log_alt
  r04 <- lapply(names(adj04), function(a) {
    v <- fit04(dv, adj04[[a]])
    data.frame(world = w, seed = seed, scale = scale, analysis = "04", spec = a, est = v[["gamma"]], se = v[["se"]],
               b_vt = v[["b_vt"]], b_pbw = v[["b_pbw"]])
  })
  out <- do.call(rbind, r04)
  if (firth) {
    f <- deceased ~ log_pbw + log_alt + log_vt + zlsf
    m <- glm(f, data = dv, family = binomial(), method = brglm2::brglmFit, type = "AS_mean")
    out <- rbind(out, data.frame(world = w, seed = seed, scale = scale, analysis = "04", spec = "none_firth",
                                 est = -coef(m)[["log_alt"]], se = sqrt(vcov(m)["log_alt", "log_alt"]),
                                 b_vt = coef(m)[["log_vt"]], b_pbw = coef(m)[["log_pbw"]]))
  }
  dc <- inner_join(x[, c("hospitalization_id", "deceased")], cs, by = "hospitalization_id", relationship = "many-to-many")
  r03 <- lapply(names(cov03), function(k) {
    a1 <- AIC(glm(as.formula(paste("deceased ~ vtpfvc +", cov03[[k]])), data = dc, family = binomial()))
    a2 <- AIC(glm(as.formula(paste("deceased ~ vtpbw +", cov03[[k]])), data = dc, family = binomial()))
    data.frame(world = w, seed = seed, scale = scale, analysis = "03", spec = k, est = a1 - a2, se = NA,
               b_vt = NA, b_pbw = NA)
  })
  res <- rbind(out, do.call(rbind, r03)); res$deaths <- sum(dv$deceased); res$n <- nrow(dv); res
}

jobs <- list()
for (w in names(truth)) for (r in seq_len(R1))
  jobs[[length(jobs) + 1]] <- list(w = w, seed = 7e6 + 1e4 * match(w, names(truth)) + r, scale = 1,
                                   firth = w == "large" && r <= RS)
for (sc in c(4, 10)) for (w in c("small", "large", "confnull", "confnl")) for (r in seq_len(RS))
  jobs[[length(jobs) + 1]] <- list(w = w, seed = 8e6 + 1e5 * sc + 1e4 * match(w, names(truth)) + r, scale = sc, firth = FALSE)
message("death redraw: ", length(jobs), " draws on ", CORES, " cores")
res <- mclapply(jobs, function(j) tryCatch(one_draw(j$w, j$seed, j$scale, j$firth),
                                           error = function(e) data.frame(world = j$w, seed = j$seed, scale = j$scale,
                                             analysis = "error", spec = conditionMessage(e), est = NA, se = NA, b_vt = NA, b_pbw = NA, deaths = NA, n = NA)),
                mc.cores = CORES)
res <- do.call(rbind, res)
res$truth <- truth[res$world]
write.csv(res, out, row.names = FALSE)

# residual SD of lambda (given log PBW) after each 04 adjustment, draw-0 cohort
dv0 <- vent; dv0$log_alt <- log(dv0$pfvc); dv0$lambda <- dv0$log_pbw - dv0$log_alt
lsd <- data.frame(spec = names(adj04), lambda_resid_sd = sapply(adj04, function(a) lam_sd(dv0, a)))
write.csv(lsd, sub("\\.csv$", "_lambda_sd.csv", out), row.names = FALSE)
message("death redraw: wrote ", nrow(res), " rows; errors ", sum(res$analysis == "error"))
