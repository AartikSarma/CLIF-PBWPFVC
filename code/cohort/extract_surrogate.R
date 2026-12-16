# =============================================================================
# The per-patient table of the size analyses (01_build_cohorts.R runs it last)
# =============================================================================
# Run after the cohort scripts for the ventilated cohort (with PBWPFVC_VTPBW_GATE=0, so the
# ungated table exists) and for PBWPFVC_COHORT=nosupport. It reads no outcome
# association: it only joins columns.
#
# Inputs (intermediate zone, patient level, never shared):
#   analysis_cross_sectional_ungated.parquet            ventilated, one index row each
#   controls/nosupport/analysis_cross_sectional.parquet the no-support control
#   cohort_labs_clean.parquet                           arterial PaCO2
#   clif_respiratory_support (raw CLIF)                 pressure-support rows, minute ventilation
# Output:
#   analysis_surrogate.parquet   ventilated and control rows (cohort = "vent" / "control"),
#                                with per-patient pressure-support and CO2 summaries
#
# Pressure support: invasive ventilation in the pressure-support mode, at minimal
# support (PS <= 8 and PEEP <= 8 cmH2O), where the patient chooses the tidal volume.
# Per patient: the median observed VT, PS level and PEEP over those rows, and the count.
# The device and mode names differ between CLIF versions, so they are mapped
# explicitly by config$clif_version (never inferred from case).
# CO2 clearance (exploratory): median minute ventilation over invasive-ventilation rows
# and median arterial PaCO2 over the hospitalisation.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(arrow) })
source("utils/config.R")

PS_MAX <- 8; PEEP_MAX <- 8
# Explicit, version-scoped vocabularies (CLIF mCIDE).
MODE_MAP <- list(
  "2.1" = list(device_imv = "IMV", mode_ps = "Pressure Support/CPAP"),
  "3.0" = list(device_imv = "imv", mode_ps = "ps_or_cpap")
)
version <- as.character(config$clif_version %||% "2.1")
if (!version %in% names(MODE_MAP))
  stop("extract_surrogate.R: clif_version '", version, "' has no mode map; supported: ", paste(names(MODE_MAP), collapse = ", "))
vocab <- MODE_MAP[[version]]

if (config$cohort != "imv") stop("Run extract_surrogate.R for the ventilated cohort (unset PBWPFVC_COHORT); it reads the control itself.")
site_dir <- config$intermediate_site
vent_path <- file.path(site_dir, "analysis_cross_sectional_ungated.parquet")
ctrl_path <- file.path(site_dir, "controls", "nosupport", "analysis_cross_sectional.parquet")
for (p in c(vent_path, ctrl_path)) if (!file.exists(p))
  stop("Missing ", p, ". Run scripts 01-03 with PBWPFVC_VTPBW_GATE=0 and with PBWPFVC_COHORT=nosupport first.")

keep <- c("hospitalization_id", "age_at_admission", "sex_category", "race_category", "height_cm", "weight_kg", "bmi",
          "pbw", "pfvc", "pfvc_age25", "pfvc_gl", "pfvc_gl_age25", "pva", "ptlc", "pfrc", "tidal_volume_set", "peep_set", "plateau_pressure_obs",
          "peak_inspiratory_pressure_obs", "dp", "crs", "ers", "sf_ratio", "pf_ratio", "sofa_total", "creatinine",
          "platelet_count", "deceased", "vtpbw")
vent <- arrow::read_parquet(vent_path) %>% select(any_of(keep)) %>% mutate(cohort = "vent")
ctrl <- arrow::read_parquet(ctrl_path) %>% select(any_of(keep)) %>% mutate(cohort = "control")
ctrl <- ctrl[, intersect(names(vent), names(ctrl))]

# ---- pressure support and minute ventilation (raw CLIF) --------------------------
rs_path <- file.path(config$tables_path, paste0("clif_respiratory_support.", config$file_type))
if (!file.exists(rs_path)) stop("Missing ", rs_path)
ids <- vent$hospitalization_id
rs <- (if (config$file_type == "parquet") arrow::open_dataset(rs_path) else
         if (config$file_type == "csv") readr::read_csv(rs_path, show_col_types = FALSE) else fst::read_fst(rs_path)) %>%
  select(hospitalization_id, device_category, mode_category, pressure_support_set, peep_set, tidal_volume_obs, minute_vent_obs) %>%
  filter(hospitalization_id %in% ids) %>% collect()
# Compare on a normalised key (case and whitespace), keep the source values, and report
# the categories seen, so a site whose spelling differs is visible rather than silently empty.
norm_key <- function(x) tolower(trimws(x))
seen <- rs %>% count(device_category, mode_category, name = "rows")
message("extract_surrogate: device x mode categories among the cohort's rows:")
print(as.data.frame(seen), row.names = FALSE)
if (!any(norm_key(rs$device_category) == norm_key(vocab$device_imv), na.rm = TRUE))
  stop("No device_category matches '", vocab$device_imv, "' for CLIF ", version, "; check the categories above.")
if (!any(norm_key(rs$mode_category) == norm_key(vocab$mode_ps), na.rm = TRUE))
  warning("No mode_category matches '", vocab$mode_ps, "' for CLIF ", version, ": no pressure-support rows; check the categories above.")
rs <- rs %>% filter(norm_key(device_category) == norm_key(vocab$device_imv))
psv <- rs %>%
  filter(norm_key(mode_category) == norm_key(vocab$mode_ps), !is.na(tidal_volume_obs), tidal_volume_obs >= 100, tidal_volume_obs <= 1500,
         !is.na(pressure_support_set), pressure_support_set <= PS_MAX, !is.na(peep_set), peep_set <= PEEP_MAX) %>%
  group_by(hospitalization_id) %>%
  summarise(psv_vt = median(tidal_volume_obs), psv_ps = median(pressure_support_set),
            psv_peep = median(peep_set), psv_rows = n(), .groups = "drop")
mv <- rs %>% filter(!is.na(minute_vent_obs), minute_vent_obs > 0, minute_vent_obs < 40) %>%
  group_by(hospitalization_id) %>% summarise(minute_vent = median(minute_vent_obs), .groups = "drop")
labs_path <- file.path(site_dir, "cohort_labs_clean.parquet")
paco2 <- if (file.exists(labs_path)) arrow::read_parquet(labs_path) %>%
  filter(lab_category == "pco2_arterial", hospitalization_id %in% ids, !is.na(lab_value_numeric),
         lab_value_numeric > 10, lab_value_numeric < 150) %>%
  group_by(hospitalization_id) %>% summarise(paco2 = median(lab_value_numeric), .groups = "drop") else
  tibble(hospitalization_id = character(), paco2 = numeric())

vent <- vent %>% left_join(psv, by = "hospitalization_id") %>% left_join(mv, by = "hospitalization_id") %>%
  left_join(paco2, by = "hospitalization_id")
out <- bind_rows(vent, ctrl)
arrow::write_parquet(out, file.path(site_dir, "analysis_surrogate.parquet"))
message("extract_surrogate: ", sum(out$cohort == "vent"), " ventilated (", sum(!is.na(vent$psv_vt)),
        " with pressure support, ", sum(!is.na(vent$crs)), " with compliance), ", sum(out$cohort == "control"),
        " controls -> ", file.path(site_dir, "analysis_surrogate.parquet"), " (CLIF ", version, ")")
