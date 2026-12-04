# =============================================================================
# Planted synthetic CLIF: a larger CLIF 2.1 dataset with a known strain effect in the labs
# =============================================================================
# INJURY_SURROGATE_PLAN.md, amendment 1, change 3. Synthetic data only: the source must be
# a synthetic CLIF release (config$data_release names it). The joint models of
# 22_biotrauma_fit.R are tested here on data with a planted truth, through the
# unchanged pipeline (scripts 01-03, 21, 22).
#
# Stages (PBWPFVC_PLANT_STAGE):
#   clone  every table of the source copied PBWPFVC_PLANT_K times (3), with new
#          patient_id, hospitalization_id, hospitalization_joined_id and organism_id ("<id>-c<copy>");
#          times are unchanged -> <root>/base/
#   plant  for each world (null; pfvc: strain on PFVC; va: strain on alveolar volume),
#          <root>/<world>/ links every base table except clif_labs, whose platelet and
#          creatinine rows for ventilated hospitalizations, from 12 h before intubation to
#          10.5 days after, are replaced by planted draws:
#            a baseline draw 0.5-6 h before intubation, then one a day at the same hour
#            (+/- 3 h) while the hospitalization lasts, to day 10;
#            log value = native baseline + (cohort mean slope + own slope) x day
#                        + sign x beta x strain x (days on the ventilator) + error,
#            strain = log VT/PBW (centred) + lambda of the world's size (centred), as in
#            causal_generator.R; beta = 0.15 per log unit per day (injury_sim.R's size).
#          The plant stage reads the base clone's ventilated cohort (load_causal_patients,
#          vent_only), so run scripts 01-03 on the base first (site synthetic_clif_x<k>,
#          tables <root>/base). The no-support cohort is not needed: the joint models are
#          fitted in the ventilated cohort, and at 3x its script 03 needs more than 15 GB.
#          It also writes <root>/<world>/planted_truth.csv: for each marker and two-term
#          form, the coefficients the planted slope itself gives on (log PBW, lambda),
#          per log unit (b1_own, b2_own, injury direction), beside the nominal b2 = beta.
# Deaths, extubation and RRT are the cloned native events: duplicated, so the joint
# models' hazard intervals are read for convergence only.
#
# Settings: PBWPFVC_PLANT_STAGE (clone | plant), PBWPFVC_PLANT_K (3),
#   PBWPFVC_PLANT_ROOT (<workspace>/synth_clif_planted_x<k>_v2.1), PBWPFVC_PLANT_WORLDS
#   (null,pfvc,va), PBWPFVC_PLANT_BETA (0.15), PBWPFVC_PLANT_SEED (20261129).
# Run: uvr run code/supplement/make_planted_clif.R  (bash/zsh and PowerShell alike; set
#   the variables with `export X=...` or `$env:X = "..."`).
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow) })
source("utils/config.R")
if (!grepl("synthetic", config$data_release %||% "", ignore.case = TRUE))
  stop("make_planted_clif.R builds from synthetic CLIF only (config$data_release must name a synthetic release).")
STAGE <- Sys.getenv("PBWPFVC_PLANT_STAGE", "clone"); stopifnot(STAGE %in% c("clone", "plant"))
K <- as.integer(Sys.getenv("PBWPFVC_PLANT_K", "3"))
WORKSPACE <- dirname(dirname(config$intermediate_directory))
ROOT <- Sys.getenv("PBWPFVC_PLANT_ROOT", file.path(WORKSPACE, paste0("synth_clif_planted_x", K, "_v2.1")))
WORLDS <- strsplit(Sys.getenv("PBWPFVC_PLANT_WORLDS", "null,pfvc,va"), ",")[[1]]
BETA <- as.numeric(Sys.getenv("PBWPFVC_PLANT_BETA", "0.15"))
SEED <- as.integer(Sys.getenv("PBWPFVC_PLANT_SEED", "20261129"))
WORLD_LAMBDA <- c(null = NA, pfvc = "ldisc", pfvc_age25 = "ldisc25", va = "ldisc_va", tlc = "ldisc_tlc", frc = "ldisc_frc")
FORMS <- c(twoterm_pfvc = "ldisc", twoterm_va = "ldisc_va")
MARKERS <- c(platelet_count = -1, creatinine = 1)          # lab_category -> direction of injury
ID_COLS <- c("patient_id", "hospitalization_id", "hospitalization_joined_id", "organism_id")   # organism_id links culture and susceptibility
stopifnot(all(WORLDS %in% names(WORLD_LAMBDA)))

if (STAGE == "clone") {
  base_dir <- file.path(ROOT, "base"); dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(config$data_directory, pattern = "\\.parquet$", full.names = TRUE)
  for (f in files) {
    x <- read_parquet(f)
    ids <- intersect(ID_COLS, names(x))
    out <- bind_rows(lapply(seq_len(K), function(k) {
      y <- x
      for (c in ids) y[[c]] <- ifelse(is.na(y[[c]]), NA_character_, paste0(y[[c]], "-c", k))
      y
    }))
    write_parquet(out, file.path(base_dir, basename(f)))
    message(sprintf("  %-45s %9d rows x %d -> %9d", basename(f), nrow(x), K, nrow(out)))
  }
  message("clone: ", length(files), " tables x ", K, " -> ", base_dir)
  quit(save = "no")
}

# ---- plant ----------------------------------------------------------------------------
source(here::here("code", "20_biotrauma_grid.R"))
source(here::here("code", "supplement", "causal_common.R"))
base_dir <- file.path(ROOT, "base")
if (!identical(normalizePath(config$data_directory), normalizePath(base_dir)))
  stop("run the plant stage on the base clone: PBWPFVC_TABLES_PATH=", base_dir, " and its own PBWPFVC_SITE_NAME")
pats <- as.data.frame(load_causal_patients(config, vent_only = TRUE)) %>% filter(vent == 1)
labs <- read_parquet(file.path(base_dir, "clif_labs.parquet"))
tz <- attr(labs$lab_collect_dttm, "tzone") %||% "UTC"
pats$t0 <- lubridate::force_tz(pats$t0, tz)
message("plant: ", nrow(pats), " ventilated hospitalizations in the base clone")

# the native course of each marker on the ventilator: cohort mean slope, slope SD, error SD
native_course <- function(cat) {
  d <- labs %>% filter(lab_category == cat, !is.na(lab_value_numeric), lab_value_numeric > 0) %>%
    inner_join(pats %>% select(id, t0, t_off_d), by = c("hospitalization_id" = "id")) %>%
    mutate(t = as.numeric(difftime(lab_collect_dttm, t0, units = "days"))) %>%
    filter(t >= 0, t <= pmin(dplyr::coalesce(t_off_d, 7), 7))
  fits <- d %>% group_by(hospitalization_id) %>% filter(n() >= 3, diff(range(t)) >= 1) %>%
    group_modify(function(g, ...) {
      f <- lm(log(lab_value_numeric) ~ t, data = g); s <- summary(f)
      tibble(slope = coef(f)[2], se = coef(s)[2, 2], resid_sd = s$sigma) })
  list(mean_slope = median(fits$slope), sd_slope = sqrt(max(var(fits$slope) - mean(fits$se^2, na.rm = TRUE), 1e-4)),
       sd_error = median(fits$resid_sd, na.rm = TRUE), n_patients = nrow(fits))
}
# each patient's own baseline: the native value nearest intubation within a day, else a draw
native_baseline <- function(cat) {
  d <- labs %>% filter(lab_category == cat, !is.na(lab_value_numeric), lab_value_numeric > 0) %>%
    inner_join(pats %>% select(id, t0), by = c("hospitalization_id" = "id")) %>%
    mutate(gap = abs(as.numeric(difftime(lab_collect_dttm, t0, units = "hours")))) %>% filter(gap <= 24) %>%
    group_by(hospitalization_id) %>% slice_min(gap, n = 1, with_ties = FALSE) %>% ungroup()
  setNames(log(d$lab_value_numeric), d$hospitalization_id)
}
course <- lapply(setNames(names(MARKERS), names(MARKERS)), native_course)
baseline <- lapply(setNames(names(MARKERS), names(MARKERS)), native_baseline)
template <- lapply(setNames(names(MARKERS), names(MARKERS)), function(cat) labs %>% filter(lab_category == cat) %>% slice(1))
for (cat in names(MARKERS)) message(sprintf("  %s: mean slope %.3f/day, slope SD %.3f, error SD %.3f (%d patients); baseline found for %d of %d",
                                            cat, course[[cat]]$mean_slope, course[[cat]]$sd_slope, course[[cat]]$sd_error, course[[cat]]$n_patients,
                                            length(baseline[[cat]]), nrow(pats)))
centre <- function(x) x - mean(x, na.rm = TRUE)

for (w in WORLDS) {
  set.seed(SEED + match(w, names(WORLD_LAMBDA)))
  lam <- WORLD_LAMBDA[[w]]
  P <- pats
  if (!is.na(lam)) P <- P[is.finite(P[[lam]]), , drop = FALSE]      # TLC and FRC stop at 80: others keep their native labs
  strain <- if (is.na(lam)) rep(0, nrow(P)) else centre(P$lv0) + centre(P[[lam]])
  beta <- if (is.na(lam)) 0 else BETA
  drawn <- list(); truth <- list()
  for (cat in names(MARKERS)) {
    sg <- MARKERS[[cat]]; cr <- course[[cat]]; tp <- template[[cat]]
    b0 <- baseline[[cat]][P$id]
    b0[is.na(b0)] <- sample(baseline[[cat]], sum(is.na(b0)), replace = TRUE)
    own <- rnorm(nrow(P), 0, cr$sd_slope)
    last_day <- pmin(floor(dplyr::coalesce(P$stay_end_d, 10)), 10)
    rows <- bind_rows(lapply(seq_len(nrow(P)), function(i) {
      days <- c(-runif(1, 0.5, 6) / 24, if (last_day[i] >= 1) seq_len(last_day[i]) + runif(last_day[i], -3, 3) / 24)
      vt <- pmin(pmax(days, 0), dplyr::coalesce(P$t_off_d[i], Inf))
      y <- b0[i] + (cr$mean_slope + own[i]) * pmax(days, 0) + sg * beta * strain[i] * vt + rnorm(length(days), 0, cr$sd_error)
      tibble(hospitalization_id = P$id[i], lab_collect_dttm = P$t0[i] + days * 86400, value = exp(y))
    }))
    drawn[[cat]] <- rows %>% mutate(lab_order_dttm = lab_collect_dttm - 20 * 60, lab_result_dttm = lab_collect_dttm + 60 * 60,
                                    lab_order_category = tp$lab_order_category, lab_order_name = tp$lab_order_name, lab_category = cat,
                                    lab_name = tp$lab_name, lab_value_numeric = round(value, if (cat == "creatinine") 2 else 0),
                                    lab_value = as.character(lab_value_numeric), reference_unit = tp$reference_unit,
                                    lab_loinc_code = tp$lab_loinc_code, lab_specimen_name = tp$lab_specimen_name,
                                    lab_specimen_category = tp$lab_specimen_category) %>% select(all_of(names(labs)))
    # the planted slope on each two-term form's exposures (per log unit, patient level)
    for (fm in names(FORMS)) {
      ok <- is.finite(P[[FORMS[[fm]]]])
      lpbw <- log(P$pbw[ok]); lfm <- P[[FORMS[[fm]]]][ok]; s <- sg * beta * strain[ok]
      cf <- if (beta == 0) c(0, 0, 0) else coef(lm(s ~ lpbw + lfm))
      truth[[paste(cat, fm)]] <- tibble(world = w, lab_category = cat, form = fm, beta = beta,
                                        b2_nominal_injury = beta, b2_own_injury = -sg * (-cf[[3]]), b1_own_injury = -sg * (cf[[2]] + cf[[3]]),
                                        n_patients = sum(ok))
    }
  }
  # replace the planted window of the ventilated hospitalizations; keep everything else
  win <- P %>% transmute(hospitalization_id = id, w0 = t0 - 12 * 3600, w1 = t0 + 10.5 * 86400)
  keep <- labs %>% left_join(win, by = "hospitalization_id") %>%
    filter(!(lab_category %in% names(MARKERS) & !is.na(w0) & lab_collect_dttm >= w0 & lab_collect_dttm <= w1)) %>% select(-w0, -w1)
  new_labs <- bind_rows(keep, drawn[[1]], drawn[[2]]) %>% arrange(hospitalization_id, lab_collect_dttm)
  wd <- file.path(ROOT, w); dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  for (f in setdiff(list.files(base_dir, pattern = "\\.parquet$"), "clif_labs.parquet")) {
    dest <- file.path(wd, f); if (file.exists(dest)) file.remove(dest)
    if (!file.symlink(file.path(base_dir, f), dest)) file.copy(file.path(base_dir, f), dest)   # no symlinks (Windows): copy
  }
  write_parquet(new_labs, file.path(wd, "clif_labs.parquet"))
  write.csv(bind_rows(truth), file.path(wd, "planted_truth.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  message(sprintf("  world %-5s: %d hospitalizations planted (beta %.2f); labs %d -> %d rows -> %s", w, nrow(P), beta, nrow(labs), nrow(new_labs), wd))
}
