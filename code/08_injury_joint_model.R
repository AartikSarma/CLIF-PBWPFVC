# =============================================================================
# 08 Injury biomarkers: joint models
# PBW vs PFVC Replication Using CLIF Data
# =============================================================================
# Does a larger PBW relative to predicted FVC (log PBW/PFVC), at the same VT/PBW, go with
# platelets and creatinine that worsen faster over the first 7 days of ventilation, once
# informative dropout (death, extubation, and dialysis for creatinine) is modelled?
# One joint model per marker (JMbayes2), each fitted adjusted (age spline, sex, race)
# and unadjusted, in the ventilated cohort on the intubation clock (day 0 = the index):
# four fits. Creatinine runs with dialysis (continuous or intermittent) as a third
# competing cause, ESRD censored at day 0.
#
# Steps, each a child Rscript, logged to <output_directory>/<site>/joint_model_<time>/:
#   panel                joint_model/panel.R: the 7-day daily panel of the ventilated cohort
#   platelets            joint_model/fit.R then joint_model/report.R
#   creatinine           the same, with PBWPFVC_JM_RRT_EVENT=1
# Tables (masked like every other output, lib/masking.R) in final/injury/. The figure
# (joint_model/figures.R) is not drawn by default: FIGURE=1 draws it.
#
# The control comparison is in 06_injury_slopes.R (on the ICU-admission clock), not here:
# the joint models compare ventilated patients with each other only.
# Joint models with the other lung sizes (PFVC at 25, alveolar volume, TLC) stay in
# code/dev/injury_jm.R, off the site run.
#
# Fits already on disk with the same chain settings are reused (joint_model/fit.R), so
# a rerun after a failure costs only what failed; PBWPFVC_JM_FRESH=1 refits.
# A failed step is reported and the run continues; the script exits with an error at
# the end if any step failed.
#
# Knobs (environment): ITER BURNIN CHAINS THIN (5000 / 1000 / 3 / 5), PAR (fits at a
#   time, 4; a 7-day fit at a 7,000-patient site needs about 15-25 GB, so four at once
#   can need 60-100 GB: lower PAR on a smaller machine), FIGURE (0).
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
           PBWPFVC_JM_MODIFIER = "pfvc",
           PBWPFVC_JM_REPLACE_TABLES = "1",   # each marker writes its tables whole: no stale rows
           PBWPFVC_JM_ITER = ITER, PBWPFVC_JM_BURNIN = BURNIN, PBWPFVC_JM_CHAINS = CHAINS,
           PBWPFVC_JM_THIN = THIN, PBWPFVC_JM_PAR = PAR)
message("[08] site ", site, "; platelets and creatinine; chains ", ITER, "/", BURNIN, " x ", CHAINS, ", ", PAR, " at a time")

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
  for (m in c("platelets", "creatinine")) {
    env <- c(PBWPFVC_JM_MARKERS = m, if (m == "creatinine") c(PBWPFVC_JM_RRT_EVENT = "1"))
    if (run_step(paste0(m, "_fit"), "code/joint_model/fit.R", env))
      run_step(paste0(m, "_report"), "code/joint_model/report.R", env)
  }
  if (FIGURE) run_step("figure", "code/joint_model/figures.R",
                       c(PBWPFVC_JM_WITH_RRT = "1", PBWPFVC_FIG_MARKERS = "platelets,creatinine"))
}

if (length(FAILED)) stop("[08] failed: ", paste(FAILED, collapse = ", "), " (logs in ", LOG_DIR, ")")
if (!DRY) message("[08] joint models complete; tables in ", cfg_env$config$final_root, "/injury/; logs in ", LOG_DIR)
