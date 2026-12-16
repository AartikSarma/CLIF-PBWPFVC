# injury_sim_jm.R: does a joint model with informative dropout recover the size of the
# strain effect that the slope designs under-read? (INJURY_SURROGATE_PLAN.md, amendment 2;
# the specification and pass criteria are stated there, before any fit.) Synthetic only.
#
# For each replicate: simulate_site under the realistic base (site A, ventilated patients,
# on-ventilator draws to day ON_DAYS), aggregate to one value per patient-day as script 21
# does (the worst in the injury direction), then fit on the same rows:
#   lme    the two-term free_age slope formula as a mixed model, random intercept and slope
#   jm     the same mixed model joined to cause-specific hazards of death and liberation
#          on the ventilator (SOFA, SF, age; censored at day ON_DAYS), linked by the current
#          value of y on each cause (value(y):strata), as in joint_model/fit.R
#   own    the same fixed-effect slope formula, least squares with a level per patient,
#          fitted to the noise-free strain part (y_strain) on the same rows
# b2 = -coef(day:ldisc) in each (the two-term form: log PBW beside lambda).
#
# Settings:
#   PBWPFVC_SIMJM_CELL      base | nomeasure | null   (nomeasure: info_measure = 0)
#   PBWPFVC_SIMJM_REPS      10
#   PBWPFVC_SIMJM_OUTCOMES  osi,co2,compliance,creatinine
#   PBWPFVC_INJURY_SIZE     1   copies of each patient at site A
#   PBWPFVC_JM_ITER / _BURNIN / _CHAINS / _THIN   3500 / 500 / 3 / 5
#   PBWPFVC_SIMJM_CORES     1
# One checkpoint per replicate and outcome (reused when present); the summary is
# injury_sim_jm_<cell>.csv in results/All sites/surrogate/injury_sim_jm/.
#   uvr run code/supplement/injury_sim_jm.R
# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
rm(list = ls())
suppressPackageStartupMessages({ library(dplyr); library(readr); library(nlme); library(survival); library(JMbayes2) })
source("utils/config.R")
if (!identical(config$base_site, "synthetic_clif")) stop("injury_sim_jm.R runs on synthetic CLIF only.")
CELL <- Sys.getenv("PBWPFVC_SIMJM_CELL", "base"); stopifnot(CELL %in% c("base", "nomeasure", "null"))
if (CELL == "nomeasure") Sys.setenv(PBWPFVC_SIM_BASE_OVERRIDE = "info_measure=0")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "dev", "causal_generator.R"))
source(here::here("code", "lib", "surrogate_common.R"))
source(here::here("code", "lib", "injury_common.R"))

REPS <- as.integer(Sys.getenv("PBWPFVC_SIMJM_REPS", "10"))
SIZE <- as.integer(Sys.getenv("PBWPFVC_INJURY_SIZE", "1"))
OUTCOMES <- strsplit(Sys.getenv("PBWPFVC_SIMJM_OUTCOMES", "osi,co2,compliance,creatinine"), ",")[[1]]
N_ITER <- as.integer(Sys.getenv("PBWPFVC_JM_ITER", "3500")); N_BURNIN <- as.integer(Sys.getenv("PBWPFVC_JM_BURNIN", "500"))
N_CHAINS <- as.integer(Sys.getenv("PBWPFVC_JM_CHAINS", "3")); N_THIN <- as.integer(Sys.getenv("PBWPFVC_JM_THIN", "5"))
CORES <- as.integer(Sys.getenv("PBWPFVC_SIMJM_CORES", "1"))
EFFECT <- 0.15; SEED <- 20261130L                 # as injury_sim.R
out_dir <- file.path(config$results_directory, "All sites", "surrogate", "injury_sim_jm")
ck_dir <- file.path(out_dir, "checkpoints"); dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)

base <- as.data.frame(load_causal_patients(config))
site <- base[rep(seq_len(nrow(base)), SIZE), , drop = FALSE]
if (SIZE > 1) { site$id <- sprintf("synth_A-x%d-%06d", SIZE, seq_len(nrow(site))); site$patient_id <- site$id }
rownames(site) <- NULL

SLOPE_RHS <- "lpbw + ldisc + splines::ns(age10, 4) + sofa_z + sf_z + lv0"   # free_age, two-term, with the index dose
b2_of <- function(cf) { k <- grep("^day:ldisc$|^ldisc:day$", names(cf)); if (length(k) != 1) NA_real_ else -unname(cf[k]) }

# one value per patient-day: the worst in the injury direction, as 21 does (max for markers
# that rise with injury, min for those that fall)
daily_worst <- function(panel, sign) panel %>% mutate(day = floor(t)) %>% filter(day >= 0, day < ON_DAYS) %>%
  group_by(id, day) %>% slice_max(sign * y, n = 1, with_ties = FALSE) %>% ungroup()

fit_rep <- function(marker, calib, sign, r) {
  sc <- if (CELL == "null") scenario() else scenario(beta = sign * EFFECT, denominator = INJURY_GENERATOR[["pfvc"]])
  P <- site[!is.na(site[[INJURY_CANDIDATES[["pfvc"]]]]), , drop = FALSE]
  sim <- simulate_site(P, calib, sc, sign, SEED + 1000L * r)
  pa <- with_alt(sim$patients, "pfvc"); pa <- pa[pa$vent == 1, , drop = FALSE]
  ld <- daily_worst(sim$panel[sim$panel$phase == "on" & sim$panel$id %in% pa$id, , drop = FALSE], sign)
  ld <- ld %>% group_by(id) %>% filter(n() >= 2) %>% ungroup()           # two values to enter, as in 22
  ld <- ld %>% left_join(pa %>% select(id, lpbw, ldisc, age10, sofa_z, sf_z, lv0, t_off_d, death_d), by = "id") %>%
    arrange(id, day) %>% as.data.frame()
  # events on the ventilator: death before liberation, liberation, or censored at ON_DAYS
  sd_ <- ld %>% distinct(id, .keep_all = TRUE) %>% mutate(
    t_d = coalesce(death_d, Inf), t_l = coalesce(t_off_d, Inf),
    event_time = pmin(t_d, t_l, ON_DAYS),
    cause = case_when(t_d <= t_l & t_d <= ON_DAYS ~ "death", t_l < t_d & t_l <= ON_DAYS ~ "liberation", TRUE ~ "censored"),
    event_time = pmax(event_time, max_day_of(id, ld) + 1e-3)) %>% as.data.frame()
  lv <- sd_$id; ld$id <- factor(ld$id, levels = lv); sd_$id <- factor(sd_$id, levels = lv)
  sd_$event_factor <- factor(sd_$cause, levels = c("censored", "death", "liberation"))
  ff <- as.formula(paste("y ~ day * (", SLOPE_RHS, ")"))
  own_fit <- lm(as.formula(paste("y_strain ~ 0 + id + day:(", SLOPE_RHS, ")")), data = ld)
  own <- b2_of(coef(own_fit)[!grepl("^id", names(coef(own_fit)))])
  lme_fit <- lme(ff, random = ~ day | id, data = ld, control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))
  tt <- summary(lme_fit)$tTable; k <- grep("^day:ldisc$", rownames(tt))
  surv_cr <- crisk_setup(sd_, statusVar = "event_factor", censLevel = "censored")
  surv_cr$id <- factor(surv_cr$id, levels = lv)
  cox <- coxph(Surv(event_time, status2) ~ (sofa_z + sf_z + age10):strata(strata), data = surv_cr, x = TRUE)
  t0 <- Sys.time()
  jf <- jm(cox, lme_fit, time_var = "day", data_Surv = surv_cr, id_var = "id",
           functional_forms = list(y = ~ value(y):strata), n_iter = N_ITER, n_burnin = N_BURNIN,
           n_thin = N_THIN, n_chains = N_CHAINS, cores = CORES)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  s <- summary(jf)$Outcome1; kj <- grep("^day:ldisc$", rownames(s))
  assoc <- summary(jf)$Survival; ka <- grep("value\\(y\\)", rownames(assoc))
  tibble(marker, cell = CELL, rep = r, n_patients = length(lv), n_rows = nrow(ld),
         n_death = sum(sd_$cause == "death"), n_lib = sum(sd_$cause == "liberation"),
         own = own, b2_lme = -tt[k, "Value"], se_lme = tt[k, "Std.Error"],
         b2_jm = -s$Mean[kj], b2_jm_lo = -s$`97.5%`[kj], b2_jm_hi = -s$`2.5%`[kj], rhat_b2 = s$Rhat[kj],
         assoc_death = assoc$Mean[ka][1], assoc_lib = assoc$Mean[ka][2], minutes = mins)
}
max_day_of <- function(id, ld) { m <- tapply(ld$day, ld$id, max); unname(m[as.character(id)]) }

rows <- list()
for (marker in OUTCOMES) {
  m <- INJURY_OUTCOMES[INJURY_OUTCOMES$marker == marker, ]; sign <- m$sign
  panel_raw <- as.data.frame(load_injury_outcome(config, base, marker, complete = FALSE))
  calib <- tune_generator(base, calibrate_site(base, panel_raw, complete_phases(panel_raw)), "realistic", sign, SEED)
  if (marker == "creatinine") {
    nat <- illness_death_states(base, load_injury_times(config, base, "creatinine"), horizon = ON_DAYS)
    target <- vapply(c("ventilated", "no support"), function(a)
      sum(transition_rows(nat[nat$arm == a, , drop = FALSE], "injury")$event) / sum(nat$eligible & nat$arm == a), 0)
    calib <- calibrate_acute(base, calib, target, sign, SEED)
  }
  for (r in seq_len(REPS)) {
    ck <- file.path(ck_dir, sprintf("simjm_%s_%s_x%d_r%02d.rds", CELL, marker, SIZE, r))
    if (file.exists(ck)) { rows[[length(rows) + 1]] <- readRDS(ck); next }
    res <- tryCatch(fit_rep(marker, calib, sign, r), error = function(e) {
      message(marker, " rep ", r, " failed: ", conditionMessage(e)); NULL })
    if (is.null(res)) next
    saveRDS(res, ck); rows[[length(rows) + 1]] <- res
    message(sprintf("%s %s rep %d: own %.4f  lme %.4f  jm %.4f [%.4f, %.4f]  rhat %.3f  (%.1f min)",
                    CELL, marker, r, res$own, res$b2_lme, res$b2_jm, res$b2_jm_lo, res$b2_jm_hi, res$rhat_b2, res$minutes))
  }
}
reps <- bind_rows(rows)
write_csv(reps, file.path(out_dir, paste0("injury_sim_jm_", CELL, "_x", SIZE, "_reps.csv")))
summ <- reps %>% group_by(marker, cell) %>% summarise(
  reps = n(), own = mean(own), b2_lme = mean(b2_lme), b2_jm = mean(b2_jm),
  ratio_lme = if (CELL == "null") NA_real_ else mean(b2_lme) / mean(own),
  ratio_jm = if (CELL == "null") NA_real_ else mean(b2_jm) / mean(own),
  mcse_ratio_jm = if (CELL == "null") NA_real_ else sd(b2_jm - own) / sqrt(n()) / mean(own),
  jm_minus_lme = mean(b2_jm - b2_lme), mcse_jm_minus_lme = sd(b2_jm - b2_lme) / sqrt(n()),
  mcse_b2_jm = sd(b2_jm) / sqrt(n()),
  jm_covers_own = mean(b2_jm_lo <= own & own <= b2_jm_hi),
  jm_excludes_0 = mean(b2_jm_lo > 0 | b2_jm_hi < 0), max_rhat = max(rhat_b2), minutes = mean(minutes), .groups = "drop")
write_csv(summ, file.path(out_dir, paste0("injury_sim_jm_", CELL, "_x", SIZE, ".csv")))
print(as.data.frame(summ %>% mutate(across(where(is.double), ~ round(.x, 4)))), row.names = FALSE)
