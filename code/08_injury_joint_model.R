# =============================================================================
# 08 Injury biomarkers: joint models
# PBW vs PFVC Replication Using CLIF Data
# =============================================================================
# Do patients with smaller predicted lungs, at the same VT/PBW, have platelets,
# creatinine, vasopressor dose and OSI that are worse over the first 7 days of
# ventilation, once informative dropout (death, extubation, and dialysis for creatinine)
# is modelled? Two exposures, each its own set of fits (FORMS):
#   pfvc          log PFVC alone, at the same VT/PBW (no PBW term): smaller predicted
#                 lungs, whatever their PBW
#   twoterm_pfvc  log PBW/PFVC at a fixed PBW (log PBW in the model beside it): the
#                 mismatch between PBW and predicted lung size, the strain error
# One joint model per marker (JMbayes2), exposure and adjustment, in the ventilated
# cohort on the intubation clock (day 0 = the index). Since Dec 18 the adjustments are
# severity only (the mortality model's set: non-respiratory SOFA less the marker's own
# SOFA component, and day-0 S/F) and that model with one of age (spline), sex or race
# at a time; PFVC alone also has + height (spline), which tests its assumption that
# height has no effect of its own. Twenty fits for PFVC alone and sixteen for PBW/PFVC
# (PBWPFVC_JM_ARMS, joint_model/fit.R). A fit whose lung-size R-hat is above 1.1 is
# refitted once with chains four times longer (PBWPFVC_JM_RETRY_FACTOR). The older
# arms (unadjusted: daily severity; adjusted: + age, sex and race together) are opt-in,
# and their cached fits are kept and never refitted. Creatinine runs with dialysis (continuous or
# intermittent) as a third competing cause, ESRD censored at day 0.
# The markers (joint_model/panel.R builds each day's value; joint_model/fit.R models it):
#   platelets, creatinine  the day's worst lab (log)
#   pressor_dose  the day's highest norepinephrine-equivalent rate (mcg/kg/min of actual
#                 weight), log scale, on the days a pressor runs (from the cohort's
#                 ne_equiv_admin.parquet, which reads CLIF medication_admin_continuous
#                 med_category, med_dose, med_dose_unit and mar_action_category:
#                 norepinephrine and epinephrine 1, dopamine 1/100, phenylephrine 1/10,
#                 vasopressin 2.5 per unit/min). Days off pressors are not in this model,
#                 so its trajectory is that of patients still on one. The dose is per kg
#                 of actual weight, which follows height, so read its size terms beside
#                 any_pressor's, which have no weight in them.
#   any_pressor   (MARKERS only, a sensitivity) any vasopressor that day (peak > 0): a
#                 logistic mixed model (GLMMadaptive), its estimate on the log-odds scale
#   osi           the day's highest OSI, 100 x mean airway pressure x FiO2 / SpO2 (SpO2
#                 clamped 80-97, the last FiO2 within 4 h, the nearest mean airway pressure
#                 within 1 h; CLIF respiratory_support fio2_set and mean_airway_pressure_obs,
#                 vitals spo2), log scale; mean airway pressure is its numerator, so an
#                 effect can be the support the patient needed as well as the lung
#
# Steps, each a child Rscript, logged to <output_directory>/<site>/joint_model_<time>/:
#   panel                joint_model/panel.R: the 7-day daily panel of the ventilated cohort
#   {form}_markers       joint_model/fit.R then joint_model/report.R, for every marker but
#                        creatinine in one run (they share one set of tables, which the run
#                        writes whole), once per exposure form
#   {form}_creatinine    the same, with PBWPFVC_JM_RRT_EVENT=1 (its own rrtcause_ tables)
# Tables (masked like every other output, lib/masking.R) in final/injury/. The figure
# (joint_model/figures.R) is not drawn by default: FIGURE=1 draws it.
#
# The control comparison is in 06_injury_slopes.R (on the ICU-admission clock), not here:
# the joint models compare ventilated patients with each other only.
# Joint models with the other lung sizes (PFVC at 25, alveolar volume, TLC) stay in
# code/dev/injury_jm.R, off the site run.
#
# Fits already on disk are reused (joint_model/fit.R), so a rerun after a failure, or
# after a marker is added, costs only the fits not yet on disk; PBWPFVC_JM_FRESH=1 refits.
# A failed step is reported and the run continues; the script exits with an error at
# the end if any step failed.
#
# Knobs (environment): ITER BURNIN CHAINS THIN (5000 / 1000 / 3 / 5), PAR (fits at a
#   time, 4; a 7-day fit at a 7,000-patient site needs about 15-25 GB, so four at once
#   can need 60-100 GB: lower PAR on a smaller machine), FIGURE (0; the site figure is
#   drawn for PFVC alone), FORMS (pfvc,twoterm_pfvc: either or both),
#   MARKERS (platelets,creatinine,pressor_dose,osi: any of these, in any order; also
#   any_pressor, the hurdle's on/off part, two more fits).
# Usage: uvr run code/08_injury_joint_model.R   [-- --dry-run]
# =============================================================================

get_script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) != 1) stop("Run this script with: uvr run code/08_injury_joint_model.R")
  normalizePath(sub("^--file=", "", file_arg))
}
setwd(normalizePath(file.path(dirname(get_script_path()), "..")))

knob <- function(name, default) { value <- Sys.getenv(name, unset = ""); if (nzchar(value)) value else default }
ITER   <- knob("ITER", "5000"); BURNIN <- knob("BURNIN", "1000"); CHAINS <- knob("CHAINS", "3")
THIN   <- knob("THIN", "5");    PAR    <- knob("PAR", "4")
FIGURE <- knob("FIGURE", "0") == "1"
DRY <- "--dry-run" %in% commandArgs(trailingOnly = TRUE)
JM_FORMS <- c("pfvc", "twoterm_pfvc")
FORMS <- unique(trimws(strsplit(knob("FORMS", paste(JM_FORMS, collapse = ",")), ",")[[1]]))
if (!length(FORMS) || !all(FORMS %in% JM_FORMS))
  stop("[08] FORMS: unknown form(s) ", paste(setdiff(FORMS, JM_FORMS), collapse = ", "),
       "; choose from ", paste(JM_FORMS, collapse = ", "))
JM_MARKERS <- c("platelets", "creatinine", "any_pressor", "osi", "pressor_dose")
MARKERS <- unique(trimws(strsplit(knob("MARKERS", "platelets,creatinine,pressor_dose,osi"), ",")[[1]]))
if (!length(MARKERS) || !all(MARKERS %in% JM_MARKERS))
  stop("[08] MARKERS: unknown marker(s) ", paste(setdiff(MARKERS, JM_MARKERS), collapse = ", "),
       "; choose from ", paste(JM_MARKERS, collapse = ", "))

# the ventilated cohort, gated: the paper's cohort
Sys.unsetenv(c("PBWPFVC_COHORT", "PBWPFVC_VTPBW_GATE"))
cfg_env <- new.env()
source(file.path("utils", "config.R"), local = cfg_env)
site <- cfg_env$config$site_name
LOG_DIR <- file.path(cfg_env$config$output_directory, site, paste0("joint_model_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (!DRY) dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
if (!DRY && !file.exists(file.path(cfg_env$config$intermediate_site, "analysis_cross_sectional.parquet")))
  stop("The ventilated cohort is not built; run the cohorts stage first (code/01_build_cohorts.R).")

# settings every step shares
Sys.setenv(PBWPFVC_JM_CLOCK = "index", PBWPFVC_JM_GRID = "daily", PBWPFVC_JM_HORIZON = "7",
           PBWPFVC_JM_REPLACE_TABLES = "1",   # each marker writes its tables whole: no stale rows
           PBWPFVC_JM_ITER = ITER, PBWPFVC_JM_BURNIN = BURNIN, PBWPFVC_JM_CHAINS = CHAINS,
           PBWPFVC_JM_THIN = THIN, PBWPFVC_JM_PAR = PAR)
message("[08] site ", site, "; ", paste(MARKERS, collapse = ", "), "; exposures ", paste(FORMS, collapse = ", "), "; chains ", ITER, "/", BURNIN, " x ", CHAINS, ", ", PAR, " at a time")

rscript_bin <- file.path(R.home("bin"), "Rscript")
FAILED <- character(0)
run_step <- function(step_name, script, step_env = character(0)) {
  if (DRY) {
    message("[dry] ", step_name, ": ", paste(c(if (length(step_env)) paste0(names(step_env), "=", step_env), script), collapse = " "))
    return(invisible(TRUE))
  }
  message("[", format(Sys.time(), "%H:%M:%S"), "] ", step_name)
  previous <- if (length(step_env)) Sys.getenv(names(step_env), unset = NA, names = TRUE) else character(0)
  if (length(step_env)) do.call(Sys.setenv, as.list(step_env))
  log_file <- file.path(LOG_DIR, paste0(step_name, ".log"))
  status <- system2(rscript_bin, shQuote(script), stdout = log_file, stderr = log_file)
  for (name in names(previous))
    if (is.na(previous[[name]])) Sys.unsetenv(name) else do.call(Sys.setenv, as.list(previous[name]))
  if (identical(status, 0L)) message("    ok") else {
    FAILED <<- c(FAILED, step_name)
    message("    FAILED, see ", log_file)
    message(paste0("    | ", tail(readLines(log_file, warn = FALSE), 5), collapse = "\n"))
  }
  invisible(identical(status, 0L))
}

if (run_step("panel", "code/joint_model/panel.R")) {
  # every marker but creatinine shares one tag, so one run fits and reports them
  # together (the tables are written whole); creatinine has its own rrtcause_ tag
  # (each exposure form has its own file tags, so the two never share a cached fit)
  groups <- list(markers = setdiff(MARKERS, "creatinine"), creatinine = intersect(MARKERS, "creatinine"))
  for (form in FORMS) for (g in names(groups)) {
    if (!length(groups[[g]])) next
    env <- c(PBWPFVC_JM_MODIFIER = form, PBWPFVC_JM_MARKERS = paste(groups[[g]], collapse = ","),
             if (g == "creatinine") c(PBWPFVC_JM_RRT_EVENT = "1"))
    if (run_step(paste0(form, "_", g, "_fit"), "code/joint_model/fit.R", env))
      run_step(paste0(form, "_", g, "_report"), "code/joint_model/report.R", env)
  }
  if (FIGURE) run_step("figure", "code/joint_model/figures.R",
                       c(PBWPFVC_JM_MODIFIER = "pfvc", PBWPFVC_JM_WITH_RRT = "1", PBWPFVC_FIG_MARKERS = paste(MARKERS, collapse = ",")))
}

if (length(FAILED)) stop("[08] failed: ", paste(FAILED, collapse = ", "), " (logs in ", LOG_DIR, ")")
if (!DRY) message("[08] joint models complete; tables in ", cfg_env$config$final_root, "/injury/; logs in ", LOG_DIR)
