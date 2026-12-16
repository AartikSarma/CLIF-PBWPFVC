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
#        DR_MODE=concord <draw-0 null dir> <out.csv>: refit on each pipeline draw (agreement check)
#        DR_MODE=posctl: positive-control models in the nonlinear and height worlds
#        DR_MODE=hinge: hinge-only world (no sex interaction), spline and hinge fits
#        DR_MODE=hingenone: hinge world, unadjusted 04 model on the same seeds
#        DR_MODE=htscale: height world, the unadjusted and the age + race (+ sex) 04 models
#        DR_MODE=confsex: age + race world plus a sex main effect (0.2 log-odds, women), same three 04 models
#        at the site's size and at 10 times it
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
    hinge = centre(0.06 * pmax(x$age_at_admission - 65, 0)) + 0.4 * (x$black - mean(x$black)),
    confht = -0.03 * x$ht_c + 0.02 * x$age_c + 0.4 * (x$black - mean(x$black)),
    confsex = 0.03 * x$age_c + 0.4 * (x$black - mean(x$black)) + 0.2 * (x$fem - mean(x$fem)),
    smallconf = 1 * x$s + 0.03 * x$age_c + 0.4 * (x$black - mean(x$black)),
    largeconf = 3 * x$s + 0.03 * x$age_c + 0.4 * (x$black - mean(x$black)))
}
truth <- c(null = 0, small = 1, large = 3, confnull = 0, confnl = 0, confht = 0, hinge = 0, confsex = 0,
           smallconf = 1, largeconf = 3)

adj04 <- c(none = "", age = "ns(age, 4)", sex = "female", height = "ns(height_cm, 3)", race = "race3",
           age_race = "ns(age, 4) + race3", age_race_sex = "ns(age, 4) + race3 + female")
cov03 <- c(full = "race_category + ns(age10, 4) + sex_category + sofa_total + sf10", severity = "sofa_total + sf10")

fit04 <- function(d, adj) {
  f <- as.formula(paste("deceased ~ log_pbw + log_alt + log_vt + zlsf", if (nzchar(adj)) paste("+", adj)))
  m <- suppressWarnings(glm(f, data = d, family = binomial()))
  cf <- coef(m); V <- vcov(m)
  # convergence record: IRLS converged, no fitted probability on the boundary, all coefficients estimable
  ok <- m$converged && !m$boundary && !anyNA(cf)
  c(gamma = -cf[["log_alt"]], se = sqrt(V["log_alt", "log_alt"]), b_vt = cf[["log_vt"]], b_pbw = cf[["log_pbw"]],
    conv = as.numeric(ok), iter = m$iter, pmin = min(fitted(m), 1 - fitted(m)))
}
lam_sd <- function(d, adj) sd(resid(lm(as.formula(paste("lambda ~ log_pbw", if (nzchar(adj)) paste("+", adj))), data = d)))

one_draw <- function(w, seed, scale = 1, firth = FALSE) {
  if (!is.na(seed)) set.seed(seed)  # NA: the caller has already set the stream (DR_MODE=lecuyer, trueconf)
  x <- xs
  if (scale > 1) x <- x[sample.int(nrow(x), scale * nrow(x), replace = TRUE), ]
  x$deceased <- rbinom(nrow(x), 1, plogis(qlogis(p0) + lp_world(w, x)))
  dv <- inner_join(x[, c("hospitalization_id", "deceased")], vent, by = "hospitalization_id", relationship = "many-to-many")
  dv$log_alt <- log(dv$pfvc); dv$lambda <- dv$log_pbw - dv$log_alt
  r04 <- lapply(names(adj04), function(a) {
    v <- fit04(dv, adj04[[a]])
    data.frame(world = w, seed = seed, scale = scale, analysis = "04", spec = a, est = v[["gamma"]], se = v[["se"]],
               b_vt = v[["b_vt"]], b_pbw = v[["b_pbw"]], conv = v[["conv"]], iter = v[["iter"]], pmin = v[["pmin"]])
  })
  out <- do.call(rbind, r04)
  if (firth) {
    f <- deceased ~ log_pbw + log_alt + log_vt + zlsf
    m <- glm(f, data = dv, family = binomial(), method = brglm2::brglmFit, type = "AS_mean")
    out <- rbind(out, data.frame(world = w, seed = seed, scale = scale, analysis = "04", spec = "none_firth",
                                 est = -coef(m)[["log_alt"]], se = sqrt(vcov(m)["log_alt", "log_alt"]),
                                 b_vt = coef(m)[["log_vt"]], b_pbw = coef(m)[["log_pbw"]],
                                 conv = as.numeric(m$converged), iter = m$iter, pmin = min(fitted(m), 1 - fitted(m))))
  }
  dc <- inner_join(x[, c("hospitalization_id", "deceased")], cs, by = "hospitalization_id", relationship = "many-to-many")
  r03 <- lapply(names(cov03), function(k) {
    m1 <- glm(as.formula(paste("deceased ~ vtpfvc +", cov03[[k]])), data = dc, family = binomial())
    m2 <- glm(as.formula(paste("deceased ~ vtpbw +", cov03[[k]])), data = dc, family = binomial())
    data.frame(world = w, seed = seed, scale = scale, analysis = "03", spec = k, est = AIC(m1) - AIC(m2), se = NA,
               b_vt = NA, b_pbw = NA, conv = as.numeric(m1$converged && m2$converged && !m1$boundary && !m2$boundary),
               iter = max(m1$iter, m2$iter), pmin = min(fitted(m1), 1 - fitted(m1), fitted(m2), 1 - fitted(m2)))
  })
  res <- rbind(out, do.call(rbind, r03)); res$deaths <- sum(dv$deceased); res$n <- nrow(dv); res
}

MODE <- Sys.getenv("DR_MODE", "redraw")
# --- DR_MODE=lecuyer: null, small and large worlds redrawn 1,000 times on independent L'Ecuyer-CMRG
# streams (one stream per redraw), to check the seed-set differences of the Mersenne-Twister redraws.
# --- DR_MODE=trueconf: a true strain effect (THETA 1 or 3) plus the confounded null world's age and race
# terms, so bias and power under adjustment are seen together; also on L'Ecuyer streams.
if (MODE %in% c("lecuyer", "trueconf")) {
  ws <- if (MODE == "lecuyer") c("null", "small", "large") else c("smallconf", "largeconf")
  RNGkind("L'Ecuyer-CMRG"); set.seed(if (MODE == "lecuyer") 20261217 else 20261218)
  st <- .Random.seed; sjobs <- list()
  for (w in ws) for (r in seq_len(R1)) { st <- nextRNGStream(st); sjobs[[length(sjobs) + 1]] <- list(w = w, r = r, st = st) }
  res <- mclapply(sjobs, function(j) {
    RNGkind("L'Ecuyer-CMRG"); assign(".Random.seed", j$st, envir = .GlobalEnv)
    d <- one_draw(j$w, NA); d$seed <- j$r; d }, mc.cores = CORES, mc.set.seed = FALSE)
  res <- do.call(rbind, res); res$truth <- truth[res$world]
  write.csv(res, out, row.names = FALSE); quit(save = "no")
}

# --- DR_MODE=concord: refit 03 and 04 on each pipeline draw's own frame and death, to show that
# this script's formulas reproduce the pipeline's estimates. Draws sit beside args[1].
if (MODE == "concord") {
  res <- list()
  for (w in c("null", "small", "large", "confnull")) for (r in 0:19) {
    d <- file.path(dirname(idir), paste0("synthetic_core_", w, if (r > 0) paste0("_r", r) else ""))
    v <- read_parquet(file.path(d, "analysis_surrogate.parquet")) %>% prepare_surrogate() %>% valid_cohort() %>%
      add_severity() %>% filter(cohort == "vent") %>% mutate(log_vt = log(tidal_volume_set))
    v$log_alt <- log(v$pfvc); v$lambda <- v$log_pbw - v$log_alt
    c3 <- read_parquet(file.path(d, "analysis_cross_sectional.parquet")) %>%
      mutate(sex_category = factor(sex_category, levels = c("Male", "Female")),
             race_category = factor(race_category, levels = c("WHITE", "BLACK", "OTHER")),
             age10 = age_at_admission / 10, sf10 = sf_ratio / 10)
    for (a in c("none", "age", "sex", "height", "race")) {
      g <- fit04(v, adj04[[a]])
      res[[length(res) + 1]] <- data.frame(world = w, draw = r, analysis = "04", spec = a, est = g[["gamma"]], se = g[["se"]],
                                           mean_sofa = mean(v$sofa_total, na.rm = TRUE))
    }
    for (k in names(cov03)) {
      a1 <- AIC(glm(as.formula(paste("deceased ~ vtpfvc +", cov03[[k]])), data = c3, family = binomial()))
      a2 <- AIC(glm(as.formula(paste("deceased ~ vtpbw +", cov03[[k]])), data = c3, family = binomial()))
      res[[length(res) + 1]] <- data.frame(world = w, draw = r, analysis = "03", spec = k, est = a1 - a2, se = NA,
                                           mean_sofa = mean(c3$sofa_total, na.rm = TRUE))
    }
  }
  write.csv(do.call(rbind, res), out, row.names = FALSE)
  quit(save = "no")
}

# --- DR_MODE=posctl: positive controls, models that contain the true demographic term.
# DR_MODE=hinge runs only the hinge world (age hinge at 65, same slope for both sexes, plus race),
# to see whether the spline's failure in confnl comes from the hinge or from the sex interaction.
if (MODE %in% c("posctl", "hinge", "hingenone", "htscale", "confsex")) {
  vent$h65 <- pmax(vent$age - 65, 0)
  pc <- list(hinge = c(spline_race = "ns(age, 4) + race3", hinge_race = "h65 + race3"),
             confnl = c(hinge_sex_race = "h65 + h65:female + female + race3",
                        spline_by_sex_race = "ns(age, 4) * female + race3"),
             confht = c(age_race_height = "age + race3 + height_cm",
                        spline_race_height = "ns(age, 4) + race3 + ns(height_cm, 3)"))
  if (MODE == "hinge") pc <- pc["hinge"] else pc <- pc[names(pc) != "hinge"]
  if (MODE == "htscale") pc <- list(confht = adj04[c("none", "age_race", "age_race_sex")])
  if (MODE == "confsex") pc <- list(confsex = adj04[c("none", "age_race", "age_race_sex")])
  # hingenone: the unadjusted 04 model on the same hinge-world seeds (paired with DR_MODE=hinge)
  if (MODE == "hingenone") pc <- list(hinge = adj04["none"])
  pjobs <- list()
  for (w in names(pc)) for (sc in c(1, 10)) for (r in seq_len(if (sc == 1) R1 else RS))
    pjobs[[length(pjobs) + 1]] <- list(w = w, sc = sc, seed = 9e6 + 1e5 * sc + 1e4 * match(w, names(truth)) + r)
  res <- mclapply(pjobs, function(j) {
    set.seed(j$seed); x <- xs
    if (j$sc > 1) x <- x[sample.int(nrow(x), j$sc * nrow(x), replace = TRUE), ]
    x$deceased <- rbinom(nrow(x), 1, plogis(qlogis(p0) + lp_world(j$w, x)))
    dv <- inner_join(x[, c("hospitalization_id", "deceased")], vent, by = "hospitalization_id", relationship = "many-to-many")
    dv$log_alt <- log(dv$pfvc); dv$lambda <- dv$log_pbw - dv$log_alt
    do.call(rbind, lapply(names(pc[[j$w]]), function(a) { g <- fit04(dv, pc[[j$w]][[a]])
      data.frame(world = j$w, seed = j$seed, scale = j$sc, analysis = "04", spec = a, est = g[["gamma"]], se = g[["se"]],
                 lambda_sd = lam_sd(dv, pc[[j$w]][[a]]), conv = g[["conv"]], iter = g[["iter"]], pmin = g[["pmin"]]) }))
  }, mc.cores = CORES)
  write.csv(do.call(rbind, res), out, row.names = FALSE)
  if (MODE %in% c("hinge", "hingenone", "htscale", "confsex")) quit(save = "no")
  # partial correlation of the two 03 exposures given the full adjustment (gated cohort)
  r1 <- resid(lm(as.formula(paste("vtpfvc ~", cov03[["full"]])), data = cs))
  r2 <- resid(lm(as.formula(paste("vtpbw ~", cov03[["full"]])), data = cs))
  r0a <- resid(lm(as.formula(paste("vtpfvc ~", cov03[["severity"]])), data = cs))
  r0b <- resid(lm(as.formula(paste("vtpbw ~", cov03[["severity"]])), data = cs))
  message("03 partial correlation of VT/PFVC and VT/PBW: full ", round(cor(r1, r2), 4), "; severity only ", round(cor(r0a, r0b), 4))
  quit(save = "no")
}

jobs <- list()
for (w in setdiff(names(truth), c("hinge", "confsex", "smallconf", "largeconf"))) for (r in seq_len(R1))
  jobs[[length(jobs) + 1]] <- list(w = w, seed = 7e6 + 1e4 * match(w, names(truth)) + r, scale = 1,
                                   firth = w == "large" && r <= RS)
for (sc in c(4, 10)) for (w in c("small", "large", "confnull", "confnl")) for (r in seq_len(RS))
  jobs[[length(jobs) + 1]] <- list(w = w, seed = 8e6 + 1e5 * sc + 1e4 * match(w, names(truth)) + r, scale = sc, firth = FALSE)
message("death redraw: ", length(jobs), " draws on ", CORES, " cores")
res <- mclapply(jobs, function(j) tryCatch(one_draw(j$w, j$seed, j$scale, j$firth),
                                           error = function(e) data.frame(world = j$w, seed = j$seed, scale = j$scale,
                                             analysis = "error", spec = conditionMessage(e), est = NA, se = NA, b_vt = NA, b_pbw = NA,
                                             conv = NA, iter = NA, pmin = NA, deaths = NA, n = NA)),
                mc.cores = CORES)
res <- do.call(rbind, res)
res$truth <- truth[res$world]
write.csv(res, out, row.names = FALSE)

# residual SD of lambda (given log PBW) after each 04 adjustment, draw-0 cohort
dv0 <- vent; dv0$log_alt <- log(dv0$pfvc); dv0$lambda <- dv0$log_pbw - dv0$log_alt
lsd <- data.frame(spec = names(adj04), lambda_resid_sd = sapply(adj04, function(a) lam_sd(dv0, a)))
write.csv(lsd, sub("\\.csv$", "_lambda_sd.csv", out), row.names = FALSE)
message("death redraw: wrote ", nrow(res), " rows; errors ", sum(res$analysis == "error"))
