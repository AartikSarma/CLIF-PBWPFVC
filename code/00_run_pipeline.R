# =============================================================================
# Script 00: Run the full pipeline
# PBW vs PFVC Replication Using CLIF Data
# =============================================================================
# Single entry point for running this project at a CLIF consortium site.
#
#   1. Installs the packages pinned in uvr.lock (uvr sync).
#   2. Runs the requested stages in order, each script as a clean subprocess.
#
# Everything a stage writes for sharing goes to the site's results folder
# (<results_directory>/<site>/, outside the project; SOP.md), which holds aggregates
# only. A person reviews it and releases files to output/final_no_phi/ with
# release_result(). Re-running a stage updates
# that folder in place. Stages, by the manuscript figure they feed:
#
#   prep             01-03   cohort, quality checks, derived variables; then 03 again
#                            for the ungated cohort (below)
#   cross_sectional  04-05   figures 1-3: PBW bias by demographics, respiratory
#                            mechanics, mortality; then three supplement scripts, all
#                            written to final/supplement/: xsec_crs_channels.R (does
#                            measured compliance scale like PFVC or PBW; figure 3C),
#                            xsec_dp_vtpfvc_additive.R (driving pressure and VT/PFVC
#                            as additive mortality risks) and xsec_mortality_prediction.R
#                            (which dose or mechanics measure predicts death best);
#                            then, gated pass only, the gate check
#                            (xsec_vtpbw_gate_collider.R) and what precedes a tidal-volume
#                            reduction (xsec_vt_reduction_timing.R)
#   injury           20-29   figure 4: organ-injury markers over 7 days in the ventilated
#                            cohort and the no-support controls (all, and hypoxemic with
#                            SF < 315), each control standardised to the ventilated
#                            cohort's severity rather than matched (29_run_figure4.R:
#                            builds the control cohort, runs the ventilated-vs-control
#                            mortality contrasts, fits, draws)
#   surrogate        PR #53  is PBW a biased surrogate for lung size? (supplement/SURROGATE_PLAN.md)
#                            builds the no-support control cohort (01-03 with
#                            PBWPFVC_COHORT=nosupport), then surrogate_extract.R and
#                            surrogate_analysis.R; masked tables and figures in
#                            final/surrogate/. Needs the prep stage's ungated table.
#   injury_quick     PR #54  organ-injury markers without joint models (minutes): marker
#                            slopes and AKI on log PBW + log alternative, unadjusted and
#                            adjusted for age, sex, race, height; E-values; masked table and
#                            figure in final/surrogate/. Needs the prep and surrogate stages.
#   injury_lag       PR #54  the same markers day by day on controlled-mode days (minutes):
#                            does VT/PBW act differently when PBW is large relative to the
#                            predicted lung size (lambda, VT/PBW x lambda), 1-3 days later?
#                            Lag-response and trajectory figures in final/surrogate/.
#   --markers m1,m2  the injury markers for injury_quick and injury_lag (injury_lag
#                    defaults to platelets for now; any of platelets, creatinine, osi,
#                    co2, compliance; injury_quick also takes aki)
#   --workers N      model fits of injury_quick and injury_lag in N separate R processes
#                    (default min(4, physical cores - 1))
#   --thread_limit G which libraries run on one thread INSIDE each step's own R process:
#                    datatable (R_DATATABLE_NUM_THREADS), omp (OMP_NUM_THREADS and
#                    OMP_THREAD_LIMIT: every OpenMP library and arrow's thread pool), blas
#                    (VECLIB/OPENBLAS/MKL), comma-separated, or all, or none (default).
#                    Worker processes are not affected: --workers fits, JMbayes2 chains
#                    and other separate R processes still use many cores. The Mac
#                    segfaults it was added for came from a second OpenMP runtime, which
#                    the runner now checks for instead (code/README.md).
#
# Two cohorts, both reported. The paper's cohort enters a ventilated patient at a
# hypoxemic timepoint with VT/PBW 6-8 mL/kg. VT/PBW follows both predicted lung size
# (a round-number volume is more mL/kg in a small patient) and illness (clinicians turn
# the volume down in sicker patients), so selecting on it can link the two
# (supplement/xsec_vtpbw_gate_collider.R). Every cross-sectional script therefore runs
# twice: on the gated cohort (final/<block>/) and on the ungated one, the same rule
# without the band (PBWPFVC_VTPBW_GATE=0; final/ungated/<block>/, same file names).
# The runner sets the variable itself; a site never sets it by hand. The ungated pass of
# 03 repeats its derivation (sections 3a-3d) and writes only its cross-sectional table.
#
# The default is "prep,cross_sectional". The injury stage takes hours; ask for it by
# name, or --stages all. The surrogate stage takes minutes: --stages prep,surrogate.
#
# Cohort switch: PBWPFVC_COHORT=imv (default; the paper's cohort) | nosupport
# (negative control) | niv (built on request only). Environment variable only; it
# selects the cohort that scripts 01-03 build, e.g.
#   PBWPFVC_COHORT=nosupport uvr run code/01_cohort_identification.R
#
# Cross-cohort pooling (code/pooling/) is a separate, centrally-run step and is
# intentionally not invoked here.
#
# Usage (from anywhere inside the repository, where uvr finds uvr.toml):
#   uvr run code/00_run_pipeline.R
#   uvr run code/00_run_pipeline.R -- --site_name my_site --site_path /data/clif [--file_type parquet]
#   uvr run code/00_run_pipeline.R -- --stages injury
#   uvr run code/00_run_pipeline.R -- --stages prep,surrogate
#   uvr run code/00_run_pipeline.R -- --stages injury_quick
#   uvr run code/00_run_pipeline.R -- --stages all
#   uvr run code/00_run_pipeline.R -- --analysis_only          (the same as --stages cross_sectional)
#
# Cached cohort building: a data-preparation step (01, 02 or 03, for any cohort) is
# skipped when its outputs already exist and are current: a stamp beside them records a
# hash of the script, the utils/ code, this site's effective settings (site name, CLIF
# version, tables path, file type, timezone, min cell size, after any overrides; not
# config.json as a whole, so editing it for another site leaves this one current), the
# cohort and gate, the CLIF tables (names, sizes, modification times) and the step
# before it. Anything changed, or an earlier step rerun, and the step runs again; the log
# says which part changed. Outputs with no stamp, or a stamp from an earlier runner, are
# used as they are and restamped.
# To skip cohort building outright, leave prep out:
#   uvr run code/00_run_pipeline.R -- --stages surrogate,injury_quick,injury_lag
# (the surrogate stage still checks the no-support control's 01-03 against its stamps).
# --rebuild (or --force) reruns every requested step regardless.
#
# --analysis_only skips the data-preparation scripts (01 cohort, 02 QC, 03 variables)
# and runs only the analyses (04, 05) against the script-03 outputs already on disk
# for the site -- for re-running the analyses after a code change without rebuilding
# the cohort. It fails loudly if those outputs are missing.
#
# The optional arguments override the matching fields of config/config.json for
# this run only (config.json is not edited): --site_name sets config$site_name,
# which names the site's folders in the intermediate and results zones; --site_path
# sets data_directory, the folder holding the clif_*.<filetype> tables; --file_type
# sets filetype (parquet, csv or fst). Both `--flag value`
# and `--flag=value` forms are accepted. The overrides reach every numbered
# script through environment variables read by utils/config.R
# (PBWPFVC_SITE_NAME, PBWPFVC_TABLES_PATH, PBWPFVC_FILE_TYPE), so a single script
# can be re-run by hand with the same override, e.g.
#   PBWPFVC_SITE_NAME=my_site uvr run code/04_analysis.R
#
# Each numbered script is standalone: it reads its inputs from disk and writes
# its outputs back to disk, so they are run as separate subprocesses rather than
# sourced. This isolates package namespaces and means script 01's
# `rm(list = ls())` cannot wipe state belonging to this runner. If any script
# exits with an error, the pipeline stops and reports which one failed.
# =============================================================================

# --- Locate the repository root ----------------------------------------------
# Find this file's path from the R invocation so the pipeline can be
# launched from any working directory.
get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) {
    return(normalizePath(sub("^--file=", "", file_arg)))
  }
  # Fallback for interactive source()
  if (!is.null(sys.frames()[[1]]$ofile)) {
    return(normalizePath(sys.frames()[[1]]$ofile))
  }
  stop("Unable to determine the path to 00_run_pipeline.R. ",
       "Run it with: uvr run code/00_run_pipeline.R")
}

script_path <- get_script_path()
repo_root   <- normalizePath(file.path(dirname(script_path), ".."))
setwd(repo_root)

# --- Command-line overrides of config.json -----------------------------------
parse_pipeline_args <- function(args) {
  known <- c(site_name = "PBWPFVC_SITE_NAME", site_path = "PBWPFVC_TABLES_PATH",
             file_type = "PBWPFVC_FILE_TYPE", stages = "stages",
             workers = "PBWPFVC_WORKERS", markers = "PBWPFVC_INJURY_MARKERS",
             thread_limit = "PBWPFVC_THREAD_LIMIT")
  flags <- c("analysis_only", "rebuild", "force", "plan")
  usage <- paste0("Usage: uvr run code/00_run_pipeline.R -- [--site_name NAME] [--site_path DIR] ",
                  "[--file_type parquet|csv|fst] [--stages prep,cross_sectional,injury,surrogate,injury_quick,injury_lag|all] ",
                  "[--analysis_only] [--rebuild] [--plan] [--workers N] [--markers platelets,creatinine,osi,co2,compliance] ",
                  "[--thread_limit datatable,omp,blas|all|none]")
  out <- list(); i <- 1L
  while (i <= length(args)) {
    a <- args[[i]]
    if (a %in% paste0("--", flags)) {                    # boolean flag
      out[[sub("^--", "", a)]] <- TRUE; i <- i + 1L; next
    }
    if (grepl("^--[a-z_]+=", a)) {                       # --flag=value
      key <- sub("^--([a-z_]+)=.*$", "\\1", a); val <- sub("^--[a-z_]+=", "", a); i <- i + 1L
    } else if (grepl("^--[a-z_]+$", a)) {                # --flag value
      key <- sub("^--", "", a)
      if (i == length(args) || grepl("^--", args[[i + 1L]]))
        stop("Missing value for --", key, "\n", usage)
      val <- args[[i + 1L]]; i <- i + 2L
    } else stop("Unrecognized argument: ", a, "\n", usage)
    if (!key %in% names(known)) stop("Unknown option --", key, "\n", usage)
    if (!nzchar(val)) stop("Empty value for --", key, "\n", usage)
    out[[known[[key]]]] <- val
  }
  out
}
cli_args <- parse_pipeline_args(commandArgs(trailingOnly = TRUE))
analysis_only <- isTRUE(cli_args$analysis_only); cli_args$analysis_only <- NULL
# --rebuild (or --force): rerun the cohort-building steps even when their outputs are current
rebuild <- isTRUE(cli_args$rebuild) || isTRUE(cli_args$force); cli_args$rebuild <- NULL; cli_args$force <- NULL
# --plan: say which steps would run or be skipped, and why, then stop (nothing is run)
plan_only <- isTRUE(cli_args$plan); cli_args$plan <- NULL
ALL_STAGES <- c("prep", "cross_sectional", "injury", "surrogate", "injury_quick", "injury_lag")
stages <- if (!is.null(cli_args$stages)) trimws(strsplit(cli_args$stages, ",")[[1]]) else
  if (analysis_only) "cross_sectional" else c("prep", "cross_sectional")
if (identical(stages, "all")) stages <- ALL_STAGES
if (!all(stages %in% ALL_STAGES))
  stop("Unknown stage: ", paste(setdiff(stages, ALL_STAGES), collapse = ", "), "; stages are ", paste(ALL_STAGES, collapse = ", "))
stages <- ALL_STAGES[ALL_STAGES %in% stages]            # always in pipeline order
analysis_only <- !("prep" %in% stages)
cli_args$stages <- NULL
cli_overrides <- cli_args
if (length(cli_overrides)) {
  if (!is.null(cli_overrides$PBWPFVC_TABLES_PATH)) {
    p <- path.expand(cli_overrides$PBWPFVC_TABLES_PATH)
    if (!dir.exists(p)) stop("--site_path does not exist: ", p)
    cli_overrides$PBWPFVC_TABLES_PATH <- normalizePath(p)
  }
  if (!is.null(cli_overrides$PBWPFVC_FILE_TYPE) &&
      !cli_overrides$PBWPFVC_FILE_TYPE %in% c("parquet", "csv", "fst"))
    stop("--file_type must be parquet, csv or fst")
  if (!is.null(cli_overrides$PBWPFVC_WORKERS) && !grepl("^[1-9][0-9]*$", cli_overrides$PBWPFVC_WORKERS))
    stop("--workers must be a whole number of 1 or more")
  # Child Rscript processes inherit the environment, and utils/config.R applies these.
  do.call(Sys.setenv, cli_overrides)
}
# --workers and --markers change how the analysis stages run, not the cohort: they are
# kept out of the cohort-building cache key below
RUN_ONLY_OVERRIDES <- c("PBWPFVC_WORKERS", "PBWPFVC_INJURY_MARKERS", "PBWPFVC_THREAD_LIMIT")

# --- In-process thread limits (--thread_limit) --------------------------------
# Off by default: each step's own process uses as many threads as its libraries choose.
# The Apple silicon segfaults in threaded steps ("caught segfault ... address 0x8") came
# from two OpenMP runtimes in one session, not from threads as such (section 1b checks
# for that). The limit stays available as a fallback. Each step is a separate Rscript,
# so it is set in that step's environment before it starts; worker processes get one
# thread each anyway (supplement/parallel_common.R).
THREAD_GROUPS <- list(datatable = "R_DATATABLE_NUM_THREADS",
                      omp  = c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT"),    # arrow's pool reads these too
                      blas = c("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"))
THREAD_ENV <- unlist(THREAD_GROUPS, use.names = FALSE)
on_mac <- Sys.info()[["sysname"]] == "Darwin"
thread_limit <- trimws(strsplit(Sys.getenv("PBWPFVC_THREAD_LIMIT", "none"), ",")[[1]])
if (!all(thread_limit %in% c(names(THREAD_GROUPS), "all", "none")))
  stop("--thread_limit takes ", paste(names(THREAD_GROUPS), collapse = ", "), " (comma-separated), all or none; got ",
       paste(thread_limit, collapse = ","))
limited_groups <- if ("all" %in% thread_limit) names(THREAD_GROUPS) else setdiff(thread_limit, "none")
STEP_THREAD_ENV <- unlist(THREAD_GROUPS[limited_groups], use.names = FALSE)

message("=============================================================")
message("PBW vs PFVC pipeline runner")
message("Repository root: ", repo_root)
if (length(cli_overrides)) {
  for (k in names(cli_overrides)) message("Override ", k, " = ", cli_overrides[[k]])
} else message("Config: config/config.json (no command-line overrides)")
message("Stages: ", paste(stages, collapse = ", "))
message("One thread inside each step for: ", if (length(limited_groups)) paste(limited_groups, collapse = ", ") else "nothing",
        " (--thread_limit). Worker processes are unaffected.")
if (analysis_only) message("No prep stage: running on the script-03 outputs already on disk")
message("=============================================================")

# --- 1. Sync the project environment -----------------------------------------
# uvr (https://github.com/nbafrank/uvr) installs the packages pinned in uvr.lock
# into .uvr/library/. `uvr run` puts that library first on this process's library
# path through R_LIBS_USER, which every script started below inherits, so the
# runner must be launched with `uvr run`, not bare Rscript.
message("\n[00] Syncing packages from uvr.lock ...")
if (identical(Sys.getenv("PBWPFVC_SKIP_SYNC"), "1")) {
  # offline machines whose project library is already installed (uvr sync run earlier)
  message("[00] PBWPFVC_SKIP_SYNC=1: using the installed packages without syncing.\n")
} else {
if (!nzchar(Sys.which("uvr")))
  stop("uvr is not installed; see https://github.com/nbafrank/uvr#installation")
if (!identical(system2("uvr", "sync"), 0L))
  stop("uvr sync failed; fix the error above before re-running.")
uvr_library <- normalizePath(file.path(repo_root, ".uvr", "library"))
if (!uvr_library %in% normalizePath(.libPaths()))
  stop("The project library ", uvr_library, " is not on the library path. ",
       "Launch the runner with: uvr run code/00_run_pipeline.R")
message("[00] Packages synced.\n")
}

# --- 1a. rspiro must be the GitHub build pinned in uvr.lock ---------------------
# CRAN's rspiro carries the same version number (0.5) as the GitHub commit uvr.lock pins
# (thlytras/rspiro 8d22e84) but has no GLI lung-volume equations, so a CRAN copy in the
# project library passes a version check and only fails mid-run, at the first
# pred_GLIvol() call ("'pred_GLIvol' is not an exported object from 'namespace:rspiro'";
# seen Dec 2026 in supplement/xsec_crs_channels.R). Scripts 03, 20 and the supplement use
# pred_GLI, pred_GLIdiff and pred_GLIvol. uvr before 0.4.7 caused it (Dec 2026): sync replaced
# a GitHub-pinned package with a same-version Posit Package Manager binary (uvr issue #300).
# Stop here, with the fix, rather than mid-run.
gli_needed <- c("pred_GLI", "pred_GLIdiff", "pred_GLIvol")
gli_missing <- if (requireNamespace("rspiro", quietly = TRUE))
  setdiff(gli_needed, getNamespaceExports("rspiro")) else gli_needed
if (length(gli_missing)) {
  rspiro_dir <- tryCatch(find.package("rspiro"), error = function(e) NA_character_)
  rspiro_from <- if (is.na(rspiro_dir)) "not installed" else {
    d <- packageDescription("rspiro", lib.loc = dirname(rspiro_dir))
    paste0("version ", d$Version, ", from ",
           if (!is.null(d$RemoteSha)) paste0("GitHub ", substr(d$RemoteSha, 1, 7))
           else if (!is.null(d$Repository)) d$Repository else "an unknown source",
           ", at ", rspiro_dir)
  }
  uvr_version <- tryCatch(suppressWarnings(system2("uvr", "--version", stdout = TRUE, stderr = FALSE))[1],
                          error = function(e) NA_character_)
  stop("rspiro (", rspiro_from, ") lacks ", paste(gli_missing, collapse = ", "),
       ". uvr.lock pins the GitHub build thlytras/rspiro 8d22e84, which has the GLI lung-volume ",
       "equations; the CRAN release of the same version does not. uvr before 0.4.7 installs a ",
       "same-version binary from Posit Package Manager in place of a GitHub-pinned package (this is ",
       if (is.na(uvr_version)) "an unknown uvr" else uvr_version, "). Upgrade uvr and reinstall: ",
       "uvr upgrade && rm -rf .uvr/library/rspiro && uvr sync")
}
message("[00] rspiro: GLI spirometry, diffusion and lung-volume equations available.\n")

# --- 1b. macOS: one OpenMP runtime per R session ------------------------------
# uvr's R site profile (R.home("etc")/Rprofile.site, and the one uvr run points R_PROFILE
# at) loads the running R's own lib/libomp.dylib into every session that reads site files,
# which is every step below. Packages compiled under another R (data.table, collapse, TMB,
# glmmTMB, JMbayes2, ...) link that R's libomp by absolute path instead, so the step ends
# up with two OpenMP runtimes and segfaults ("address 0x8") at its first threaded call.
# Seen Dec 2026: R 4.6.1 running packages built under R 4.6.0. Stop here, with the fix,
# rather than in the middle of the run.
if (on_mac && !identical(Sys.getenv("PBWPFVC_SKIP_OPENMP_CHECK"), "1") && nzchar(Sys.which("otool"))) {
  own_omp <- normalizePath(file.path(R.home("lib"), "libomp.dylib"), mustWork = FALSE)
  so_files <- Sys.glob(file.path(.libPaths()[1], "*", "libs", "*.so"))
  foreign <- character()
  for (so in so_files) {
    links <- suppressWarnings(system2("otool", c("-L", shQuote(so)), stdout = TRUE, stderr = FALSE))
    omp <- trimws(sub(" \\(compat.*$", "", grep("libomp\\.dylib", links, value = TRUE)))
    omp <- omp[!startsWith(omp, "@") & file.exists(omp)]
    omp <- omp[normalizePath(omp, mustWork = FALSE) != own_omp]
    if (length(omp)) foreign[basename(dirname(dirname(so)))] <- omp[1]
  }
  if (length(foreign)) {
    built_with <- unique(sub("^.*/r-versions/([^/]+)/lib/.*$", "\\1", foreign))
    stop("This is R ", getRversion(), ", but ", length(foreign), " packages in the project library link another R's ",
         "OpenMP runtime (", paste(unique(foreign), collapse = ", "), "): ", paste(names(foreign), collapse = ", "),
         ". R's site profile loads this R's own copy as well, and two OpenMP runtimes in one session segfault ",
         "(\"caught segfault ... address 0x8\"). Run the pipeline on the R they were built with",
         if (length(built_with) == 1 && grepl("^[0-9.]+$", built_with)) paste0(": uvr r pin ", built_with) else "",
         " (or reinstall those packages under this R). PBWPFVC_SKIP_OPENMP_CHECK=1 skips this check.")
  }
  message("[00] OpenMP: every compiled package uses this R's runtime (", length(so_files), " libraries checked).\n")
}

# --- 2. Run the numbered pipeline scripts in order ---------------------------
# Each step is an R script in code/ and the cohort it runs on: gate "1" is the paper's
# cohort, "0" the ungated one (PBWPFVC_VTPBW_GATE, set for that step only).
cross_sectional_scripts <- c(
  "04_analysis.R",                             # bias, mechanics, mortality (figures 1-3)
  "05_normalization_analysis.R",               # PBW vs PFVC normalization of the injury metrics
  "supplement/xsec_crs_channels.R",            # compliance against PFVC and PBW (figure 3C)
  "supplement/xsec_dp_vtpfvc_additive.R",      # driving pressure and VT/PFVC, additive risks
  "supplement/xsec_mortality_prediction.R")    # which measure predicts death best
gate_check_scripts <- c(                       # read both cohorts themselves; gated pass only
  "supplement/xsec_vtpbw_gate_collider.R",     # does the 6-8 gate link predicted size to illness?
  "supplement/xsec_vt_reduction_timing.R")     # what precedes a tidal-volume reduction
step <- function(scripts, gate, cohort = "imv") data.frame(script = scripts, gate = gate, cohort = cohort, stringsAsFactors = FALSE)
stage_steps <- list(
  prep = rbind(step(c("01_cohort_identification.R", "02_quality_checks.R", "03_variable_derivation.R"), "1"),
               step("03_variable_derivation.R", "0")),
  cross_sectional = rbind(step(c(cross_sectional_scripts, gate_check_scripts), "1"),
                          step(cross_sectional_scripts, "0")),
  injury = step("29_run_figure4.R", "1"),     # sets the gate for each of its own steps
  surrogate = rbind(step(c("01_cohort_identification.R", "02_quality_checks.R", "03_variable_derivation.R"), "1", "nosupport"),
                    step(c("supplement/surrogate_extract.R", "supplement/surrogate_analysis.R"), "1")),
  injury_quick = step("supplement/injury_quick.R", "1"),
  injury_lag = step("supplement/injury_lag.R", "1")
)
pipeline_steps <- do.call(rbind, stage_steps[stages])
# the site's folders, from the same configuration every script reads (utils/config.R):
# intermediates and results both live outside the project folder (SOP.md)
cfg_env <- new.env()
source(file.path("utils", "config.R"), local = cfg_env)
paths <- cfg_env$config
if ("surrogate" %in% stages && !("prep" %in% stages) &&
    !file.exists(file.path(paths$intermediate_site, "analysis_cross_sectional_ungated.parquet")))
  stop("The surrogate stage needs the prep stage's ungated table (analysis_cross_sectional_ungated.parquet); ",
       "run --stages prep,surrogate.")
# Hospitalizations in a cached output that the current CLIF tables do not have: the
# output was built from other CLIF tables (another extract, or another site's data under
# the same site name). Such outputs are never reused, and the analyses refuse to read them.
.clif_ids_env <- new.env()
current_clif_ids <- function() {
  if (is.null(.clif_ids_env$ids)) {
    f <- file.path(paths$tables_path, paste0("clif_hospitalization.", paths$file_type))
    .clif_ids_env$ids <- if (!file.exists(f)) NULL else as.character(switch(paths$file_type,
      parquet = arrow::read_parquet(f, col_select = "hospitalization_id")$hospitalization_id,
      csv = readr::read_csv(f, col_select = "hospitalization_id", col_types = readr::cols(.default = "c"), show_col_types = FALSE)$hospitalization_id,
      fst = fst::read_fst(f, columns = "hospitalization_id")$hospitalization_id))
  }
  .clif_ids_env$ids
}
foreign_ids <- function(out) {
  ids <- tryCatch(if (grepl("\\.rds$", out)) { x <- readRDS(out); if (is.data.frame(x)) x$hospitalization_id else x } else
    arrow::read_parquet(out, col_select = "hospitalization_id")$hospitalization_id, error = function(e) NULL)
  clif <- current_clif_ids()
  if (is.null(ids) || is.null(clif)) return(0L)
  ids <- unique(as.character(ids[!is.na(ids)]))
  sum(!ids %in% clif)
}
if (!("prep" %in% stages) && any(c("surrogate", "injury_quick", "injury_lag", "cross_sectional", "injury") %in% stages)) {
  cached <- c(file.path(paths$intermediate_site, "analysis_cross_sectional.parquet"),
              if (!"surrogate" %in% stages) file.path(paths$intermediate_site, "controls", "nosupport", "analysis_cross_sectional.parquet"))
  for (f in cached[file.exists(cached)]) {
    n_bad <- foreign_ids(f)
    if (n_bad) stop("The cached cohort file ", f, " holds ", n_bad, " hospitalization(s) that are not in ", paths$tables_path,
                    ": it was built from other CLIF tables. Rebuild it: add prep (and surrogate) to --stages, with --rebuild.")
  }
}
if (any(c("injury_quick", "injury_lag") %in% stages) && !("surrogate" %in% stages) &&
    !file.exists(file.path(paths$intermediate_site, "controls", "nosupport", "analysis_cross_sectional.parquet")))
  stop("The injury_quick and injury_lag stages need the no-support control that the surrogate stage builds; run --stages prep,surrogate,injury_quick.")
if (analysis_only && "cross_sectional" %in% stages) {
  # the analyses read script 03's outputs; refuse to start if they are not on disk
  stage_dir <- paths$intermediate_site
  needed <- file.path(stage_dir, c("analysis_cross_sectional.parquet", "analysis_cross_sectional_ungated.parquet",
                                   "analysis_ungated_index.parquet", "analysis_negative_control.parquet"))
  missing <- needed[!file.exists(needed)]
  if (length(missing))
    stop("--analysis_only needs the script-03 outputs, which are missing:\n  ",
         paste(missing, collapse = "\n  "), "\nRun the full pipeline first.")
}
# NOTE: cross-cohort pooling (code/pooling/) is NOT part of the per-site pipeline. It is
# run centrally by the study coordinator after every site returns its `final/` outputs.

# --- Clear the cross-sectional block before it is rewritten --------------------
# Scripts 03-05 rewrite final/cross_sectional/ whole, so a file an older version of
# the code wrote there (and this one no longer does) would otherwise travel with the
# site's return. Cleared: everything when prep runs; everything but script 03's own
# tables when only the analyses run. final/injury/ is never cleared: its tables are
# merged on write and cache the joint-model fits. The control cohorts' folder
# (final/controls/) is not touched. The ungated cohort's block
# (final/ungated/cross_sectional/) is cleared whole: 03 writes nothing there.
# --- Which cohort-building steps are current (skipped) -------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a
PREP_OUTPUT <- c("01_cohort_identification.R" = "cohort_hospitalization_ids.rds",
                 "02_quality_checks.R" = "cohort_labs_clean.parquet",
                 "03_variable_derivation.R" = "analysis_cross_sectional.parquet")
env_cohort <- Sys.getenv("PBWPFVC_COHORT", "imv")
step_dir <- function(cohort) if (cohort == "imv" || cohort == env_cohort) paths$intermediate_site else
  file.path(paths$intermediate_site, "controls", cohort)
md5_of <- function(files) unname(tools::md5sum(files[file.exists(files)]))
md5_text <- function(txt) { f <- tempfile(); on.exit(unlink(f)); writeLines(txt, f, useBytes = TRUE); unname(tools::md5sum(f)) }
# The cache key's parts. The settings are this site's effective values (config.json after
# the command-line and environment overrides, as utils/config.R resolves them), not the
# file itself, so editing config.json for another site does not make this site's cohort
# look stale. Folder locations are not in the key: the stamp lives with the outputs.
SETTING_KEYS <- c("site_name", "clif_version", "tables_path", "file_type", "timezone", "min_cell_size")
settings_txt <- vapply(SETTING_KEYS, function(k) {
  v <- paths[[k]] %||% ""
  if (k == "tables_path" && nzchar(v) && dir.exists(v)) v <- normalizePath(v)
  paste0(k, "=", paste(v, collapse = ","))
}, "")
data_files <- sort(list.files(paths$data_directory, pattern = "^clif_", full.names = TRUE))
data_info <- file.info(data_files)
KEY_PARTS <- list(
  utils = md5_text(md5_of(sort(list.files("utils", pattern = "\\.R$", full.names = TRUE)))),
  settings = md5_text(settings_txt),
  data = md5_text(paste(basename(data_files), data_info$size, format(data_info$mtime, "%Y-%m-%d %H:%M:%OS3"))))
PART_LABEL <- c(script = "the step's own script", utils = "utils/*.R", settings = "the site settings",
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
pipeline_steps$skip <- FALSE; pipeline_steps$key <- NA_character_; pipeline_steps$stamp <- NA_character_
pipeline_steps$why <- NA_character_; pipeline_steps$legacy <- FALSE
step_parts_list <- list()
prev_key <- list(); ran <- list()
for (i in seq_len(nrow(pipeline_steps))) {
  s <- pipeline_steps$script[i]; if (!s %in% names(PREP_OUTPUT)) next
  coh <- if (pipeline_steps$cohort[i] == "imv") env_cohort else pipeline_steps$cohort[i]
  g <- pipeline_steps$gate[i]; chain <- coh
  parts <- step_parts(s, coh, g, prev_key[[chain]] %||% "")
  key <- md5_text(paste(names(parts), parts, sep = "=", collapse = "\n"))
  dir <- step_dir(coh)
  out <- file.path(dir, if (s == "03_variable_derivation.R" && g == "0") "analysis_cross_sectional_ungated.parquet" else PREP_OUTPUT[[s]])
  stamp <- file.path(dir, ".pbwpfvc_stamps", paste0(sub("\\.R$", "", s), "_gate", g, ".txt"))
  st <- read_stamp(stamp)
  # a stamp without its parts was written by an earlier runner: its outputs are adopted
  # and restamped, as unstamped ones are (the reason cannot be checked)
  legacy <- !is.null(st) && !length(st$parts)
  current <- file.exists(out) && (is.null(st) || legacy || identical(st$key, key))
  # whatever the stamp says, an output holding hospitalizations the current CLIF tables
  # lack was built from other tables (checked only where the step would be skipped)
  n_foreign <- if (current && !rebuild && !isTRUE(ran[[chain]])) foreign_ids(out) else 0L
  if (n_foreign) current <- FALSE
  why <- if (!file.exists(out)) "its output is missing" else if (rebuild) "--rebuild" else
    if (isTRUE(ran[[chain]])) "an earlier step in its chain runs" else if (n_foreign)
      paste0("its output holds ", n_foreign, " hospitalization(s) not in the current CLIF tables: built from other data") else if (!current) {
      changed <- names(parts)[!names(parts) %in% names(st$parts) | parts != st$parts[names(parts)]]
      changed <- setdiff(changed, "previous")      # an earlier step's change is reported at that step
      paste("changed:", if (length(changed)) paste(PART_LABEL[changed], collapse = ", ") else PART_LABEL[["previous"]])
    } else NA_character_
  pipeline_steps$skip[i] <- !rebuild && current && !isTRUE(ran[[chain]])
  pipeline_steps$key[i] <- key; pipeline_steps$stamp[i] <- stamp; pipeline_steps$why[i] <- why
  pipeline_steps$legacy[i] <- legacy
  step_parts_list[[i]] <- parts
  if (!pipeline_steps$skip[i]) ran[[chain]] <- TRUE
  prev_key[[chain]] <- key
}
n_skip <- sum(pipeline_steps$skip)
if (plan_only) {
  for (i in seq_len(nrow(pipeline_steps))) message(sprintf("[plan] %-6s %s%s%s%s", if (pipeline_steps$skip[i]) "skip" else "run",
    pipeline_steps$script[i], if (pipeline_steps$gate[i] == "0") " (ungated)" else "",
    if (pipeline_steps$cohort[i] != "imv") paste0(" (", pipeline_steps$cohort[i], ")") else "",
    if (!pipeline_steps$skip[i] && !is.na(pipeline_steps$why[i])) paste0(": ", pipeline_steps$why[i]) else ""))
  message("[plan] nothing was run (--plan)")
  quit(save = "no", status = 0)
}
if (n_skip) message("[00] ", n_skip, " cohort-building step(s) are current and will be skipped (--rebuild to rerun them)")
gated03_skipped <- any(pipeline_steps$skip & pipeline_steps$script == "03_variable_derivation.R" &
                         pipeline_steps$gate == "1" & pipeline_steps$cohort == "imv")

if (Sys.getenv("PBWPFVC_COHORT", "imv") == "imv" && any(c("prep", "cross_sectional") %in% stages)) {
  final_root <- paths$final_root
  block_dir <- file.path(final_root, "cross_sectional")
  old_files <- list.files(block_dir, full.names = TRUE)
  # script 03's own tables stay when 03 does not run (only the analyses, or 03 is current)
  if (!("prep" %in% stages) || gated03_skipped) old_files <- old_files[!grepl("^(attrition_log_|dist_)", basename(old_files))]
  old_files <- c(old_files, list.files(file.path(final_root, "ungated", "cross_sectional"), full.names = TRUE))
  if (length(old_files)) {
    message("[00] Clearing ", length(old_files), " file(s) from ", block_dir, " and its ungated twin before the rerun")
    unlink(old_files)
  }
}

rscript_bin <- file.path(R.home("bin"), "Rscript")
# Every step gets --thread_limit's groups (THREAD_GROUPS, above; none by default). The
# analysis stages also run separate R worker processes (--workers;
# supplement/parallel_common.R), which the limit does not touch.

# PBWPFVC_VTPBW_GATE is set for each child and removed afterwards, so it never leaks
# into a later step (utils/config.R stops if it meets a control cohort)
for (i in seq_len(nrow(pipeline_steps))) {
  script_name <- pipeline_steps$script[i]
  gate <- pipeline_steps$gate[i]
  cohort <- pipeline_steps$cohort[i]
  step_label <- paste0(script_name, if (gate == "0") " (ungated cohort)" else "", if (cohort != "imv") paste0(" (", cohort, " cohort)") else "")
  if (pipeline_steps$skip[i]) {
    stamp <- pipeline_steps$stamp[i]
    if (!file.exists(stamp) || pipeline_steps$legacy[i]) {   # built before these stamps: use, and stamp
      write_stamp(stamp, pipeline_steps$key[i], step_parts_list[[i]])
      message("[00] Skipping ", step_label, ": its outputs exist (stamped by an earlier runner or none; now restamped). --rebuild to rerun.")
    } else message("[00] Skipping ", step_label, ": outputs current (code, site settings and data unchanged).")
    next
  }
  message("=============================================================")
  message("[00] Running ", step_label, " ...", if (!is.na(pipeline_steps$why[i])) paste0(" (", pipeline_steps$why[i], ")") else "")
  message("=============================================================")

  if (gate == "0") Sys.setenv(PBWPFVC_VTPBW_GATE = "0") else Sys.unsetenv("PBWPFVC_VTPBW_GATE")
  # a step's own cohort (the surrogate stage's control) is set for that step only; other
  # steps keep whatever PBWPFVC_COHORT the runner was started with
  cohort_before <- Sys.getenv("PBWPFVC_COHORT", unset = NA)
  if (cohort != "imv") Sys.setenv(PBWPFVC_COHORT = cohort)
  threads_before <- Sys.getenv(THREAD_ENV, unset = NA)
  if (length(STEP_THREAD_ENV)) do.call(Sys.setenv, as.list(setNames(rep("1", length(STEP_THREAD_ENV)), STEP_THREAD_ENV)))
  status <- system2(rscript_bin, shQuote(file.path("code", script_name)))
  for (v in THREAD_ENV) if (is.na(threads_before[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, setNames(list(threads_before[[v]]), v))
  Sys.unsetenv("PBWPFVC_VTPBW_GATE")
  if (is.na(cohort_before)) Sys.unsetenv("PBWPFVC_COHORT") else Sys.setenv(PBWPFVC_COHORT = cohort_before)

  if (!identical(status, 0L)) {
    stop("Pipeline halted: ", step_label, " exited with status ", status,
         ". Fix the error above before re-running.")
  }
  if (!is.na(pipeline_steps$stamp[i])) {
    write_stamp(pipeline_steps$stamp[i], pipeline_steps$key[i], step_parts_list[[i]])
  }
  message("[00] ", step_label, " completed successfully.\n")
}

message("=============================================================")
message("[00] Pipeline complete. All scripts ran successfully.")
# utils/config.R sources clif_paths.R into the global environment, so look it up from cfg_env outward
manifest <- get("write_manifest", envir = cfg_env, mode = "function")(paths, counts = list(stages = paste(stages, collapse = ","), steps = nrow(pipeline_steps)))
message("Results (aggregates, for review): ", paths$final_root, ", sorted into cross_sectional/, injury/, supplement/ and controls/, with the ungated cohort's twins in ungated/.")
message("Run manifest: ", manifest)
message("Intermediates (row-level, never shared): ", paths$intermediate_site)
message("Release reviewed aggregates to output/final_no_phi/ by hand with release_result() (SOP.md).")
message("=============================================================")
