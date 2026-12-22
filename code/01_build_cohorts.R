# =============================================================================
# 01 Build the cohorts
# PBW vs PFVC Replication Using CLIF Data
# =============================================================================
# Builds every cohort the analyses read, from the CLIF tables, into the site's
# intermediate zone (row-level, never shared):
#
#   ventilated, gated     cohort/identify.R, cohort/quality_checks.R, cohort/derive_variables.R
#                         (the paper's cohort: hypoxemic, VT/PBW 6-8 mL/kg at the index)
#   ventilated, ungated   cohort/derive_variables.R again with PBWPFVC_VTPBW_GATE=0
#                         (the same rule without the VT/PBW band)
#   no-support control    the three cohort scripts with PBWPFVC_COHORT=nosupport
#                         (hypoxemic, never intubated; intermediates in controls/nosupport/)
#   surrogate table       cohort/extract_surrogate.R: one row per patient of the ungated
#                         ventilated cohort and the control, read by scripts 02, 04, 05, 06
#
# The runner (00_run_pipeline.R) calls this script as its "cohorts" stage. It can also be
# run on its own: uvr run code/01_build_cohorts.R
#
# Cached: a cohort step is skipped when its output exists and is current. A stamp beside
# the output records a hash of the step's script, the utils/ code, this site's effective
# settings (site name, CLIF version, tables path, file type, timezone, min cell size;
# not config.json as a whole), the cohort and gate, the CLIF tables (names, sizes,
# modification times) and the step before it. Anything changed, or an earlier step rerun,
# and the step runs again; the log says which part changed. An output with no stamp is
# used as it is and stamped. The stamps keep the names the earlier numbered scripts
# (01-03) used, so a cohort built by an earlier version of the code is checked against
# its stamp, not adopted unseen. extract_surrogate.R takes seconds and always runs.
#
# Environment (set by the runner, or by hand):
#   PBWPFVC_REBUILD=1  rerun every step regardless of the stamps (--rebuild)
#   PBWPFVC_PLAN=1     say which steps would run or be skipped, and why; run nothing (--plan)
#   PBWPFVC_SITE_NAME, PBWPFVC_TABLES_PATH, PBWPFVC_FILE_TYPE: as for every script (utils/config.R)
# =============================================================================

get_script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) != 1) stop("Run this script with: uvr run code/01_build_cohorts.R")
  normalizePath(sub("^--file=", "", file_arg))
}
setwd(normalizePath(file.path(dirname(get_script_path()), "..")))

rebuild   <- identical(Sys.getenv("PBWPFVC_REBUILD"), "1")
plan_only <- identical(Sys.getenv("PBWPFVC_PLAN"), "1")
`%||%` <- function(a, b) if (is.null(a)) b else a

# The steps, in order. id: the stamp's name (the earlier scripts' names); output: the file
# whose existence and stamp decide whether the step is current.
COHORT_SCRIPTS <- c(identify = "cohort/identify.R", quality = "cohort/quality_checks.R",
                    derive = "cohort/derive_variables.R")
STAMP_ID <- c("cohort/identify.R" = "01_cohort_identification", "cohort/quality_checks.R" = "02_quality_checks",
              "cohort/derive_variables.R" = "03_variable_derivation")
STEP_OUTPUT <- c("cohort/identify.R" = "cohort_hospitalization_ids.rds",
                 "cohort/quality_checks.R" = "cohort_labs_clean.parquet",
                 "cohort/derive_variables.R" = "analysis_cross_sectional.parquet")
step <- function(scripts, gate, cohort) data.frame(script = scripts, gate = gate, cohort = cohort, stringsAsFactors = FALSE)
steps <- rbind(step(COHORT_SCRIPTS, "1", "imv"),
               step("cohort/derive_variables.R", "0", "imv"),
               step(COHORT_SCRIPTS, "1", "nosupport"),
               step("cohort/extract_surrogate.R", "1", "imv"))

# the site's folders, from the same configuration every script reads (utils/config.R)
Sys.unsetenv(c("PBWPFVC_COHORT", "PBWPFVC_VTPBW_GATE"))
cfg_env <- new.env()
source(file.path("utils", "config.R"), local = cfg_env)
paths <- cfg_env$config
# The cohort steps match CLIF 2.1's mixed-case category values (race "White", sex "Male",
# ...). On 3.0's lowercase codes no patient has a sex or race, so none has a PBW or PFVC,
# and the build dies inside the GLI equations. Stop here with the reason instead.
COHORT_CLIF_VERSIONS <- "2.1"
if (!as.character(paths$clif_version %||% "2.1") %in% COHORT_CLIF_VERSIONS)
  stop("01_build_cohorts.R: clif_version '", paths$clif_version, "' is not supported by the cohort steps (supported: ",
       paste(COHORT_CLIF_VERSIONS, collapse = ", "), "). Their category values have no map for it yet.", call. = FALSE)
step_dir <- function(cohort) if (cohort == "imv") paths$intermediate_site else
  file.path(paths$intermediate_site, "controls", cohort)

source(file.path("code", "lib", "cohort_cache.R"))   # foreign_ids(): built from other CLIF tables?

# --- The cache key ------------------------------------------------------------------
md5_of <- function(files) unname(tools::md5sum(files[file.exists(files)]))
md5_text <- function(txt) { f <- tempfile(); on.exit(unlink(f)); writeLines(txt, f, useBytes = TRUE); unname(tools::md5sum(f)) }
SETTING_KEYS <- c("site_name", "clif_version", "tables_path", "file_type", "timezone", "min_cell_size")
settings_txt <- vapply(SETTING_KEYS, function(k) {
  v <- paths[[k]] %||% ""
  if (k == "tables_path" && nzchar(v) && dir.exists(v)) v <- normalizePath(v)
  paste0(k, "=", paste(v, collapse = ","))
}, "")
data_files <- sort(list.files(paths$data_directory, pattern = "^clif_", full.names = TRUE))
data_info <- file.info(data_files)
# The shared code a cohort step sources: utils/ and the masking writer (lib/masking.R)
shared_code <- c(sort(list.files("utils", pattern = "\\.R$", full.names = TRUE)), file.path("code", "lib", "masking.R"))
KEY_PARTS <- list(
  utils = md5_text(md5_of(shared_code)),
  settings = md5_text(settings_txt),
  data = md5_text(paste(basename(data_files), data_info$size, format(data_info$mtime, "%Y-%m-%d %H:%M:%OS3"))))
PART_LABEL <- c(script = "the step's own script", utils = "utils/*.R and lib/masking.R", settings = "the site settings",
                data = "the CLIF tables (names, sizes, modification times)", cohort_gate = "cohort or gate",
                previous = "an earlier step in its chain")
step_parts <- function(script, cohort, gate, previous)
  c(script = md5_of(file.path("code", script)), unlist(KEY_PARTS), cohort_gate = paste(cohort, gate), previous = previous)
read_stamp <- function(stamp) {
  if (!file.exists(stamp)) return(NULL)
  l <- readLines(stamp, warn = FALSE)
  parts <- strsplit(l[-1], "\t"); parts <- parts[lengths(parts) == 2]
  list(key = l[1], parts = stats::setNames(vapply(parts, `[`, "", 2), vapply(parts, `[`, "", 1)))
}
write_stamp <- function(stamp, key, parts) {
  dir.create(dirname(stamp), recursive = TRUE, showWarnings = FALSE)
  writeLines(c(key, paste(names(parts), parts, sep = "\t")), stamp)
}

# --- Which steps are current ----------------------------------------------------------
steps$skip <- FALSE; steps$key <- NA_character_; steps$stamp <- NA_character_
steps$why <- NA_character_; steps$legacy <- FALSE
parts_list <- list(); prev_key <- list(); ran <- list()
for (i in seq_len(nrow(steps))) {
  s <- steps$script[i]; if (!s %in% names(STEP_OUTPUT)) next     # extract_surrogate always runs
  coh <- steps$cohort[i]; g <- steps$gate[i]
  parts <- step_parts(s, coh, g, prev_key[[coh]] %||% "")
  key <- md5_text(paste(names(parts), parts, sep = "=", collapse = "\n"))
  dir <- step_dir(coh)
  out <- file.path(dir, if (s == "cohort/derive_variables.R" && g == "0") "analysis_cross_sectional_ungated.parquet" else STEP_OUTPUT[[s]])
  stamp <- file.path(dir, ".pbwpfvc_stamps", paste0(STAMP_ID[[s]], "_gate", g, ".txt"))
  st <- read_stamp(stamp)
  # a stamp without its parts was written by an early runner: adopted and restamped
  legacy <- !is.null(st) && !length(st$parts)
  current <- file.exists(out) && (is.null(st) || legacy || identical(st$key, key))
  n_foreign <- if (current && !rebuild && !isTRUE(ran[[coh]])) foreign_ids(out, paths) else 0L
  if (n_foreign) current <- FALSE
  why <- if (!file.exists(out)) "its output is missing" else if (rebuild) "--rebuild" else
    if (isTRUE(ran[[coh]])) "an earlier step in its chain runs" else if (n_foreign)
      paste0("its output holds ", n_foreign, " hospitalization(s) not in the current CLIF tables: built from other data") else if (!current) {
      changed <- names(parts)[!names(parts) %in% names(st$parts) | parts != st$parts[names(parts)]]
      changed <- setdiff(changed, "previous")
      paste("changed:", if (length(changed)) paste(PART_LABEL[changed], collapse = ", ") else PART_LABEL[["previous"]])
    } else NA_character_
  # the control is built without the ventilated cohort's ICU-admission arm
  # (derive_variables.R drops it), so a rebuilt ventilated cohort rebuilds the control
  if (coh == "nosupport" && s == "cohort/identify.R" && isTRUE(ran[["imv"]]) && !rebuild && file.exists(out)) {
    current <- FALSE; why <- "the ventilated cohort was rebuilt"
  }
  steps$skip[i] <- !rebuild && current && !isTRUE(ran[[coh]])
  steps$key[i] <- key; steps$stamp[i] <- stamp; steps$why[i] <- why; steps$legacy[i] <- legacy
  parts_list[[i]] <- parts
  if (!steps$skip[i]) ran[[coh]] <- TRUE
  prev_key[[coh]] <- key
}
label <- function(i) paste0(steps$script[i], if (steps$gate[i] == "0") " (ungated)" else "",
                            if (steps$cohort[i] != "imv") paste0(" (", steps$cohort[i], ")") else "")
if (plan_only) {
  for (i in seq_len(nrow(steps))) message(sprintf("[plan] %-6s %s%s", if (steps$skip[i]) "skip" else "run", label(i),
    if (!steps$skip[i] && !is.na(steps$why[i])) paste0(": ", steps$why[i]) else ""))
  quit(save = "no", status = 0)
}
n_skip <- sum(steps$skip)
if (n_skip) message("[01] ", n_skip, " cohort step(s) are current and will be skipped (--rebuild to rerun them)")

# --- Run ------------------------------------------------------------------------------
# Each step is a child Rscript: the cohort scripts start with rm(list = ls()), and each
# reads its inputs from disk. PBWPFVC_COHORT and PBWPFVC_VTPBW_GATE are set for that
# step only and removed afterwards (utils/config.R stops if a gate meets a control cohort).
rscript_bin <- file.path(R.home("bin"), "Rscript")
for (i in seq_len(nrow(steps))) {
  if (steps$skip[i]) {
    if (!file.exists(steps$stamp[i]) || steps$legacy[i]) {
      write_stamp(steps$stamp[i], steps$key[i], parts_list[[i]])
      message("[01] Skipping ", label(i), ": its output exists (no stamp, or an early one; now stamped). --rebuild to rerun.")
    } else message("[01] Skipping ", label(i), ": output current (code, site settings and data unchanged).")
    next
  }
  message("=============================================================")
  message("[01] Running ", label(i), " ...", if (!is.na(steps$why[i])) paste0(" (", steps$why[i], ")") else "")
  message("=============================================================")
  if (steps$gate[i] == "0") Sys.setenv(PBWPFVC_VTPBW_GATE = "0") else Sys.unsetenv("PBWPFVC_VTPBW_GATE")
  if (steps$cohort[i] != "imv") Sys.setenv(PBWPFVC_COHORT = steps$cohort[i]) else Sys.unsetenv("PBWPFVC_COHORT")
  status <- system2(rscript_bin, shQuote(file.path("code", steps$script[i])))
  Sys.unsetenv(c("PBWPFVC_VTPBW_GATE", "PBWPFVC_COHORT"))
  if (!identical(status, 0L))
    stop("Cohort building halted: ", label(i), " exited with status ", status, ". Fix the error above before re-running.")
  if (!is.na(steps$stamp[i])) write_stamp(steps$stamp[i], steps$key[i], parts_list[[i]])
  message("[01] ", label(i), " completed.\n")
}
message("[01] Cohorts built: ", paths$intermediate_site)
