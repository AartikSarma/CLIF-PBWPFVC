# =============================================================================
# Planted synthetic CLIF for the core pipeline: null, small and large worlds
# =============================================================================
# Synthetic data only: the source must be a synthetic CLIF release (config$data_release
# names it). The worlds test the core scripts 01-08, unchanged, on data with a known
# truth for every outcome the core tests. PBW is never the truth: in every world the
# planted outcome follows predicted FVC (PFVC, GLI 2012), or nothing (null).
#
# Stages (PBWPFVC_PLANT_STAGE):
#   clone  every table of the source copied PBWPFVC_PLANT_K times (2), with new
#          patient_id, hospitalization_id, hospitalization_joined_id and organism_id
#          ("<id>-c<copy>"); times unchanged -> <root>/base/
#   plant  run scripts 01 on the base first (site synthetic_clif_x<k>, tables <root>/base).
#          For each world (null, small, large) <root>/<world>/ links every base table
#          except four, which are rewritten for the ventilated hospitalizations of the
#          ungated cohort (analysis_cross_sectional_ungated.parquet):
#   strain s = log(VT_index / PFVC), centred (= log VT/PBW + log PBW/PFVC)
#   1 death (clif_hospitalization, clif_patient):
#       logit P(death) = logit(p0) + THETA x s;  p0 = the native in-hospital mortality
#       of these hospitalizations. A death is "Expired" at discharge (death_dttm =
#       discharge_dttm); a survivor keeps a native non-death disposition.
#       Truth: in 04's T7 the coefficient on lambda at fixed log VT and log PBW is THETA.
#   2 compliance (clif_respiratory_support, IMV rows with a plateau):
#       log Crs_i = log C0 + B_CRS x (log PFVC_i - mean) + u_i, u_i ~ N(0, 0.25);
#       plateau = PEEP + VT_set / Crs_i x exp(e), e ~ N(0, 0.03).
#       Truth: in 05's T4 b2 (log PFVC) = B_CRS and b1 (log PBW) = 0.
#   3 pressure-support tidal volume (IMV, pressure support rows with an observed VT):
#       VT_obs = V0 x (PFVC_i / geometric mean)^B_PSV x exp(u_i + e), u_i ~ N(0, 0.15),
#       e ~ N(0, 0.08). Truth: in 05's T5 b2 = B_PSV, b1 = 0.
#   4 labs (clif_labs): platelets and creatinine on the ventilator, as
#       make_planted_clif.R: log value = baseline + (mean + own slope) x day
#       + direction x BETA x s x (days on the ventilator) + error.
#       Truth: written per form in planted_truth.csv (b1_own, b2_own per log unit per day).
#   World magnitudes (planted_truth.json):
#              THETA  B_CRS  B_PSV  BETA
#       null     0      0      0     0
#       small    1.0    0.5    0.5   0.05
#       large    3.0    1.0    1.0   0.15
# The no-support controls are never planted: their slopes are the negative control.
#
# Settings: PBWPFVC_PLANT_STAGE (clone | plant), PBWPFVC_PLANT_K (2),
#   PBWPFVC_PLANT_ROOT (<workspace>/synth_clif_core_x<k>_v2.1), PBWPFVC_PLANT_WORLDS
#   (null,small,large), PBWPFVC_PLANT_SEED (20261216).
# Run from the repository root: Rscript code/dev/make_planted_core.R
#   (plant stage with PBWPFVC_TABLES_PATH=<root>/base, PBWPFVC_SITE_NAME=<base site>,
#   PBWPFVC_VTPBW_GATE=0)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(jsonlite) })
source("utils/config.R")
if (!grepl("synth", config$data_release %||% "", ignore.case = TRUE))
  stop("make_planted_core.R builds from synthetic CLIF only (config$data_release must name a synthetic release).")
STAGE <- Sys.getenv("PBWPFVC_PLANT_STAGE", "clone"); stopifnot(STAGE %in% c("clone", "plant"))
K <- as.integer(Sys.getenv("PBWPFVC_PLANT_K", "2"))
WORKSPACE <- dirname(dirname(config$intermediate_directory))
ROOT <- Sys.getenv("PBWPFVC_PLANT_ROOT", file.path(WORKSPACE, paste0("synth_clif_core_x", K, "_v2.1")))
WORLDS <- strsplit(Sys.getenv("PBWPFVC_PLANT_WORLDS", "null,small,large"), ",")[[1]]
SEED <- as.integer(Sys.getenv("PBWPFVC_PLANT_SEED", "20261216"))
# Noise-free labs (dev check of pseudo-true values): no own slope, no measurement error.
NOISEFREE <- Sys.getenv("PBWPFVC_PLANT_NOISEFREE", "0") == "1"
# age and black: direct effects on death (log-odds per year of age above the mean; Black vs other), no strain effect.
# confnull is a confounded null: death depends on age and race, which also move PBW/PFVC, but not on strain.
# confall is a shared-confounder null: age and race act on death (as in confnull), on compliance
# (log Crs per year of age and Black vs other, the strengths of mech_redraw.R's confmech mode) and
# on both marker slopes in the injury direction (log units per day per year of age, set so that the
# false strain effect is about as large as the large world's), with no strain or size effect anywhere.
Z <- c(crs_age = 0, crs_black = 0, mk_age = 0)
MAGNITUDE <- list(
  null     = c(theta = 0, b_crs = 0,   b_psv = 0,   beta = 0,    age = 0,    black = 0,   Z),
  small    = c(theta = 1, b_crs = 0.5, b_psv = 0.5, beta = 0.05, age = 0,    black = 0,   Z),
  large    = c(theta = 3, b_crs = 1,   b_psv = 1,   beta = 0.15, age = 0,    black = 0,   Z),
  confnull = c(theta = 0, b_crs = 0,   b_psv = 0,   beta = 0,    age = 0.03, black = 0.4, Z),
  confall  = c(theta = 0, b_crs = 0,   b_psv = 0,   beta = 0,    age = 0.03, black = 0.4,
               crs_age = -0.005, crs_black = 0.08, mk_age = 0.0016))
stopifnot(all(WORLDS %in% names(MAGNITUDE)))
MARKERS <- c(platelet_count = -1, creatinine = 1)          # lab_category -> direction of injury
ID_COLS <- c("patient_id", "hospitalization_id", "hospitalization_joined_id", "organism_id")
IMV <- "IMV"; MODE_PS <- "Pressure Support/CPAP"          # CLIF 2.1 vocabulary (the source is 2.1)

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
source(file.path("code", "lib", "biotrauma_grid.R"))
source(file.path("code", "lib", "causal_common.R"))
base_dir <- file.path(ROOT, "base")
if (!identical(normalizePath(config$data_directory), normalizePath(base_dir)))
  stop("run the plant stage on the base clone: PBWPFVC_TABLES_PATH=", base_dir, " and its own PBWPFVC_SITE_NAME")
if (config$vtpbw_gate != "0") stop("run the plant stage with PBWPFVC_VTPBW_GATE=0 (the ungated cohort is the superset)")
centre <- function(x) x - mean(x, na.rm = TRUE)

# the planted hospitalizations: ungated ventilated cohort with PBW, PFVC and an index VT
xs <- read_parquet(file.path(config$intermediate_site, "analysis_cross_sectional_ungated.parquet")) %>%
  select(hospitalization_id, patient_id, pbw, pfvc, vtpbw, peep_set, discharge_dttm, age_at_admission, race_category) %>%
  filter(is.finite(pbw), is.finite(pfvc), is.finite(vtpbw), vtpbw > 0) %>%
  mutate(vt = vtpbw * pbw, s = centre(log(vt / pfvc)), lpfvc_c = centre(log(pfvc)),
         lambda = centre(log(pbw / pfvc)), lpbw = log(pbw),
         age_c = centre(age_at_admission), black = as.numeric(dplyr::coalesce(toupper(race_category) == "BLACK", FALSE)))
message("plant: ", nrow(xs), " ventilated hospitalizations (ungated cohort) in the base clone")

# labs use the causal patient table (t0 = start of ventilation)
pats <- as.data.frame(load_causal_patients(config, vent_only = TRUE)) %>% filter(vent == 1)
labs <- read_parquet(file.path(base_dir, "clif_labs.parquet"))
tz <- attr(labs$lab_collect_dttm, "tzone") %||% "UTC"
pats$t0 <- lubridate::force_tz(pats$t0, tz)
pats <- pats %>% inner_join(xs %>% select(id = hospitalization_id, s, age_c), by = "id")

native_course <- function(cat) {
  d <- labs %>% filter(lab_category == cat, !is.na(lab_value_numeric), lab_value_numeric > 0) %>%
    inner_join(pats %>% select(id, t0, t_off_d), by = c("hospitalization_id" = "id")) %>%
    mutate(t = as.numeric(difftime(lab_collect_dttm, t0, units = "days"))) %>%
    filter(t >= 0, t <= pmin(dplyr::coalesce(t_off_d, 7), 7))
  fits <- d %>% group_by(hospitalization_id) %>% filter(n() >= 3, diff(range(t)) >= 1) %>%
    group_modify(function(g, ...) {
      f <- lm(log(lab_value_numeric) ~ t, data = g); sm <- summary(f)
      tibble(slope = coef(f)[2], se = coef(sm)[2, 2], resid_sd = sm$sigma) })
  list(mean_slope = median(fits$slope), sd_slope = sqrt(max(var(fits$slope) - mean(fits$se^2, na.rm = TRUE), 1e-4)),
       sd_error = median(fits$resid_sd, na.rm = TRUE), n_patients = nrow(fits))
}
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

hosp <- read_parquet(file.path(base_dir, "clif_hospitalization.parquet"))
patient <- read_parquet(file.path(base_dir, "clif_patient.parquet"))
rs <- read_parquet(file.path(base_dir, "clif_respiratory_support.parquet"))
p0 <- mean(hosp$discharge_category[hosp$hospitalization_id %in% xs$hospitalization_id] == "Expired", na.rm = TRUE)
alive_cats <- setdiff(unique(hosp$discharge_category), c("Expired", "Hospice", NA))
is_imv <- rs$device_category == IMV & rs$hospitalization_id %in% xs$hospitalization_id
pl_rows <- which(is_imv & !is.na(rs$plateau_pressure_obs))
ps_rows <- which(is_imv & rs$mode_category == MODE_PS & !is.na(rs$tidal_volume_obs))
idx <- xs %>% select(hospitalization_id, vt, peep_idx = peep_set, pfvc, lpfvc_c, age_c, black) %>% mutate(black_c = centre(black))
native_crs <- with(rs[pl_rows, ], tidal_volume_set / (plateau_pressure_obs - peep_set))
C0 <- median(native_crs[is.finite(native_crs) & native_crs > 0], na.rm = TRUE)
V0 <- median(rs$tidal_volume_obs[ps_rows], na.rm = TRUE)
message(sprintf("plant: native mortality %.3f; median compliance %.1f mL/cmH2O over %d plateau rows; median PS VT %.0f mL over %d rows",
                p0, C0, length(pl_rows), V0, length(ps_rows)))

for (w in WORLDS) {
  set.seed(SEED + match(w, names(MAGNITUDE)))
  m <- MAGNITUDE[[w]]
  wd <- file.path(ROOT, w); dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  # 1 death
  lp <- qlogis(p0) + m[["theta"]] * xs$s + m[["age"]] * xs$age_c + m[["black"]] * (xs$black - mean(xs$black))
  died <- rbinom(nrow(xs), 1, plogis(lp))
  dmap <- tibble(hospitalization_id = xs$hospitalization_id, died = died)
  h <- hosp %>% left_join(dmap, by = "hospitalization_id") %>%
    mutate(discharge_category = case_when(
      is.na(died) ~ discharge_category,
      died == 1 ~ "Expired",
      discharge_category %in% c("Expired", "Hospice") ~ sample(alive_cats, n(), replace = TRUE),
      TRUE ~ discharge_category)) %>% select(-died)
  dpat <- xs %>% mutate(died = died) %>% group_by(patient_id) %>%
    summarise(discharge_dttm = max(discharge_dttm[died == 1 | all(died == 0)]), died = max(died), .groups = "drop")
  pt <- patient %>% left_join(dpat, by = "patient_id") %>%
    mutate(death_dttm = case_when(is.na(died) ~ death_dttm,
                                  died == 1 ~ lubridate::force_tz(discharge_dttm, attr(death_dttm, "tzone") %||% "UTC"),
                                  TRUE ~ as.POSIXct(NA))) %>% select(-died, -discharge_dttm)
  # 2 compliance and 3 pressure-support VT
  u_crs <- setNames(rnorm(nrow(idx), 0, 0.25), idx$hospitalization_id)
  u_psv <- setNames(rnorm(nrow(idx), 0, 0.15), idx$hospitalization_id)
  crs_i <- setNames(C0 * exp(m[["b_crs"]] * idx$lpfvc_c + m[["crs_age"]] * idx$age_c + m[["crs_black"]] * idx$black_c) * exp(u_crs),
                    idx$hospitalization_id)
  r <- rs
  hid <- r$hospitalization_id[pl_rows]
  vt_row <- dplyr::coalesce(r$tidal_volume_set[pl_rows], idx$vt[match(hid, idx$hospitalization_id)])
  peep_row <- dplyr::coalesce(r$peep_set[pl_rows], idx$peep_idx[match(hid, idx$hospitalization_id)], 5)
  dp <- vt_row / crs_i[hid] * exp(rnorm(length(pl_rows), 0, 0.03))
  r$plateau_pressure_obs[pl_rows] <- round(pmin(peep_row + pmax(dp, 1), 60), 1)
  hps <- r$hospitalization_id[ps_rows]
  gm <- exp(mean(log(idx$pfvc)))
  r$tidal_volume_obs[ps_rows] <- round(pmin(pmax(V0 * (idx$pfvc[match(hps, idx$hospitalization_id)] / gm)^m[["b_psv"]] *
                                                   exp(u_psv[hps] + rnorm(length(ps_rows), 0, 0.08)), 120), 1400))
  # 4 labs
  P <- pats; beta <- m[["beta"]]; strain <- P$s; mk_conf <- m[["mk_age"]] * P$age_c
  drawn <- list(); truth <- list()
  for (cat in names(MARKERS)) {
    sg <- MARKERS[[cat]]; cr <- course[[cat]]; tp <- template[[cat]]
    b0 <- baseline[[cat]][P$id]
    b0[is.na(b0)] <- sample(baseline[[cat]], sum(is.na(b0)), replace = TRUE)
    own <- rnorm(nrow(P), 0, cr$sd_slope) * !NOISEFREE
    last_day <- pmin(floor(dplyr::coalesce(P$stay_end_d, 10)), 10)
    rows <- bind_rows(lapply(seq_len(nrow(P)), function(i) {
      days <- c(-runif(1, 0.5, 6) / 24, if (last_day[i] >= 1) seq_len(last_day[i]) + runif(last_day[i], -3, 3) / 24)
      vtd <- pmin(pmax(days, 0), dplyr::coalesce(P$t_off_d[i], Inf))
      y <- b0[i] + (cr$mean_slope + own[i]) * pmax(days, 0) + sg * (beta * strain[i] + mk_conf[i]) * vtd + rnorm(length(days), 0, cr$sd_error) * !NOISEFREE
      tibble(hospitalization_id = P$id[i], lab_collect_dttm = P$t0[i] + days * 86400, value = exp(y))
    }))
    drawn[[cat]] <- rows %>% mutate(lab_order_dttm = lab_collect_dttm - 20 * 60, lab_result_dttm = lab_collect_dttm + 60 * 60,
                                    lab_order_category = tp$lab_order_category, lab_order_name = tp$lab_order_name, lab_category = cat,
                                    lab_name = tp$lab_name, lab_value_numeric = round(value, if (cat == "creatinine") 2 else 0),
                                    lab_value = as.character(lab_value_numeric), reference_unit = tp$reference_unit,
                                    lab_loinc_code = tp$lab_loinc_code, lab_specimen_name = tp$lab_specimen_name,
                                    lab_specimen_category = tp$lab_specimen_category) %>% select(all_of(names(labs)))
    lpbw <- log(P$pbw); lfm <- P$ldisc; sl <- sg * beta * strain
    cf <- if (beta == 0) c(0, 0, 0) else coef(lm(sl ~ lpbw + lfm))
    truth[[cat]] <- tibble(world = w, lab_category = cat, form = "twoterm_pfvc", beta = beta,
                           b2_nominal_injury = beta, b2_own_injury = -sg * (-cf[[3]]), b1_own_injury = -sg * (cf[[2]] + cf[[3]]),
                           n_patients = nrow(P))
  }
  win <- P %>% transmute(hospitalization_id = id, w0 = t0 - 12 * 3600, w1 = t0 + 10.5 * 86400)
  keep <- labs %>% left_join(win, by = "hospitalization_id") %>%
    filter(!(lab_category %in% names(MARKERS) & !is.na(w0) & lab_collect_dttm >= w0 & lab_collect_dttm <= w1)) %>% select(-w0, -w1)
  new_labs <- bind_rows(keep, drawn[[1]], drawn[[2]]) %>% arrange(hospitalization_id, lab_collect_dttm)
  rewritten <- c("clif_labs.parquet", "clif_hospitalization.parquet", "clif_patient.parquet", "clif_respiratory_support.parquet")
  for (f in setdiff(list.files(base_dir, pattern = "\\.parquet$"), rewritten)) {
    dest <- file.path(wd, f); if (file.exists(dest)) file.remove(dest)
    if (!file.symlink(file.path(base_dir, f), dest)) file.copy(file.path(base_dir, f), dest)
  }
  write_parquet(new_labs, file.path(wd, "clif_labs.parquet"))
  write_parquet(h, file.path(wd, "clif_hospitalization.parquet"))
  write_parquet(pt, file.path(wd, "clif_patient.parquet"))
  write_parquet(r, file.path(wd, "clif_respiratory_support.parquet"))
  write.csv(bind_rows(truth), file.path(wd, "planted_truth.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write_json(list(world = w, magnitudes = as.list(m), p0 = p0, C0 = C0, V0 = V0, n_planted = nrow(xs),
                  n_labs_planted = nrow(P), deaths = sum(died), strain_sd = sd(xs$s), lambda_sd = sd(xs$lambda),
                  seed = SEED + match(w, names(MAGNITUDE))),
             file.path(wd, "planted_truth.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  message(sprintf("  world %-5s: %d deaths of %d; %d plateau and %d PS rows rewritten; labs %d -> %d rows -> %s",
                  w, sum(died), nrow(xs), length(pl_rows), length(ps_rows), nrow(labs), nrow(new_labs), wd))
}
