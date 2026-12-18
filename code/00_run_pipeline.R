# =============================================================================
# 00 Run the pipeline
# PBW vs PFVC Replication Using CLIF Data
# =============================================================================
# Single entry point for running this project at a CLIF consortium site.
#
#   1. Installs the packages pinned in uvr.lock (uvr sync) and checks them.
#   2. Runs the requested stages in order, each script as a clean subprocess.
#
# Everything a stage writes for sharing goes to the site's results folder
# (<results_directory>/<site>/, outside the project; SOP.md), which holds masked
# aggregates only: every table goes through one writer (code/lib/masking.R), so a count
# from 1 to 9 reads "<10" and an estimate for so small a group is left blank. A person
# reviews the folder and releases files to output/final_no_phi/ with release_result().
#
# Stages, one script each, in this order:
#   cohorts        01_build_cohorts.R        the ventilated cohort (gated and ungated), the
#                                            hypoxemic never-intubated control, and the
#                                            per-patient table the size analyses read
#   size           02_size_comparison.R      PBW against predicted FVC: cohort table, where
#                                            the two disagree, identifiability (final/surrogate/)
#   vt             03_vt_pfvc_vs_vt_pbw.R    VT/PFVC against VT/PBW, as in the original paper:
#                                            Table 1, mortality, AIC, E-values, CONSORT
#                                            (final/cross_sectional/), on the gated and then the
#                                            ungated cohort (final/ungated/cross_sectional/)
#   outcomes       04_outcomes.R             mortality on log PBW + log PFVC (final/surrogate/)
#   mechanics      05_mechanics.R            compliance, calibration, tidal volume
#                                            chosen on pressure support (final/surrogate/)
#   injury_slopes  06_injury_slopes.R        platelet, creatinine, vasopressor and OSI slopes and
#                                            AKI, with the no-support control as negative control
#                                            (not for OSI, which needs a ventilator), both arms
#                                            on the ICU-admission clock (final/surrogate/)
#   injury_lag     07_injury_lag.R           the same markers day by day on controlled-mode
#                                            days: VT/PBW x log PBW/PFVC (final/surrogate/)
#   joint_model    08_injury_joint_model.R   one joint model per marker for informative
#                                            dropout (hours; final/injury/)
#   supplement     supplement/xsec_dp_vtpfvc_additive.R (both cohorts)
#                  and xsec_vtpbw_gate_collider.R (final/supplement/); not run by default
#   joint_model_age25  08_injury_joint_model.R --age25: the same joint models with
#                  predicted FVC at age 25 (GLI at the patient's sex, height and race),
#                  for Figure S4 and Table S4 (final/injury/, tagged pfvc25). Opt-in: run
#                  only when named, never by default or by "all" (eight more fits, hours);
#                  the primary fits on disk are not touched or refitted
#
# The default is every stage but the supplement. Name stages to run fewer, e.g.
#   --stages size,vt,outcomes,mechanics,injury_slopes,injury_lag   (all but cohorts and JM)
#
# Options:
#   --stages a,b     the stages to run (above), or all (with the supplement, not
#                    joint_model_age25, which runs only when named)
#   --sensitivity    add the other estimates of lung size (PFVC at age 25, alveolar
#                    volume, TLC) to 02, 04, 05, 06 and 07 (PBWPFVC_SIZES=all; needs the
#                    GitHub rspiro pinned in uvr.lock). PFVC alone by default.
#   --supplement     run the supplement stage and the supplement blocks inside 02 and 03
#                    (PBWPFVC_SUPPLEMENT=1)
#   --markers m1,m2  the injury markers for 06 and 07 (default
#                    platelets,creatinine,pressor_dose,pressor_any,osi,aki; 07 skips aki; co2 and
#                    compliance can be added). The joint models' markers: MARKERS (08)
#   --workers N      model fits of 06 and 07 in N separate R processes
#                    (default min(4, physical cores - 1))
#   --rebuild        rebuild the cohorts even when they are current (--force too)
#   --plan           say which cohort steps would run or be skipped, and why, and which
#                    analyses would run; run nothing
#   --analysis_only  every requested stage but cohorts (the cohorts already on disk)
#   --thread_limit G which libraries run on one thread INSIDE each step's own R process:
#                    datatable, omp, blas (comma-separated), all, or none (default).
#                    A fallback for the Mac segfaults, which came from a second OpenMP
#                    runtime that the runner now checks for (code/README.md).
#   --site_name NAME, --site_path DIR, --file_type parquet|csv|fst
#                    override config/config.json for this run only (not edited); they
#                    reach every script through PBWPFVC_SITE_NAME, PBWPFVC_TABLES_PATH and
#                    PBWPFVC_FILE_TYPE (utils/config.R), so one script can be rerun by hand
#                    with the same override, e.g.
#                    PBWPFVC_SITE_NAME=my_site uvr run code/04_outcomes.R
#   Both `--flag value` and `--flag=value` forms are accepted.
#
# Two ventilated cohorts. The paper's enters a patient at a hypoxemic timepoint with
# VT/PBW 6-8 mL/kg. VT/PBW follows both predicted lung size and illness, so selecting on
# it can link the two (supplement/xsec_vtpbw_gate_collider.R). 03 therefore runs on the
# gated cohort and on the ungated one (PBWPFVC_VTPBW_GATE=0; the runner sets it, a site
# never does), and the size analyses read the ungated cohort (01_build_cohorts.R).
#
# Cohorts are cached: 01_build_cohorts.R skips a step whose output is current and says
# why it reruns one (its header). Leave cohorts out of --stages to skip the check.
#
# Cross-site pooling (code/pooling/) is run centrally and is not invoked here.
#
# Usage (from anywhere inside the repository, where uvr finds uvr.toml):
#   uvr run code/00_run_pipeline.R
#   uvr run code/00_run_pipeline.R -- --site_name my_site --site_path /data/clif [--file_type parquet]
#   uvr run code/00_run_pipeline.R -- --stages vt
#   uvr run code/00_run_pipeline.R -- --sensitivity --supplement
#   uvr run code/00_run_pipeline.R -- --stages joint_model_age25   (opt-in: Figure S4)
#   uvr run code/00_run_pipeline.R -- --plan
#
# Each script is standalone: it reads its inputs from disk and writes its outputs back,
# so it runs as a separate subprocess rather than being sourced. If one exits with an
# error the pipeline stops and says which.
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


# --- Command-line options ----------------------------------------------------
parse_pipeline_args <- function(args) {
  known <- c(site_name = "PBWPFVC_SITE_NAME", site_path = "PBWPFVC_TABLES_PATH",
             file_type = "PBWPFVC_FILE_TYPE", stages = "stages",
             workers = "PBWPFVC_WORKERS", markers = "PBWPFVC_INJURY_MARKERS",
             thread_limit = "PBWPFVC_THREAD_LIMIT")
  flags <- c("analysis_only", "rebuild", "force", "plan", "sensitivity", "supplement")
  usage <- paste0("Usage: uvr run code/00_run_pipeline.R -- [--stages ", paste(ALL_STAGES, collapse = ","), "|all] ",
                  "[--sensitivity] [--supplement] [--markers platelets,creatinine,pressor_dose,pressor_any,osi,aki] [--workers N] ",
                  "[--rebuild] [--plan] [--analysis_only] [--thread_limit datatable,omp,blas|all|none] ",
                  "[--site_name NAME] [--site_path DIR] [--file_type parquet|csv|fst]")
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
ALL_STAGES  <- c("cohorts", "size", "vt", "outcomes", "mechanics", "injury_slopes", "injury_lag", "joint_model",
                 "joint_model_age25", "supplement")
OPT_IN_STAGES <- "joint_model_age25"                    # run only when named in --stages
CORE_STAGES <- setdiff(ALL_STAGES, c("supplement", OPT_IN_STAGES))
cli_args <- parse_pipeline_args(commandArgs(trailingOnly = TRUE))
take_flag <- function(name) { v <- isTRUE(cli_args[[name]]); cli_args[[name]] <<- NULL; v }
analysis_only <- take_flag("analysis_only")
rebuild       <- take_flag("rebuild") | take_flag("force")
plan_only     <- take_flag("plan")
sensitivity   <- take_flag("sensitivity")
supplement    <- take_flag("supplement")
stages <- if (!is.null(cli_args$stages)) trimws(strsplit(cli_args$stages, ",")[[1]]) else
  c(CORE_STAGES, if (supplement) "supplement")
if (identical(stages, "all")) stages <- setdiff(ALL_STAGES, OPT_IN_STAGES)
if (!all(stages %in% ALL_STAGES))
  stop("Unknown stage: ", paste(setdiff(stages, ALL_STAGES), collapse = ", "), "; stages are ", paste(ALL_STAGES, collapse = ", "))
if (analysis_only) stages <- setdiff(stages, "cohorts")
stages <- ALL_STAGES[ALL_STAGES %in% stages]            # always in pipeline order
if ("supplement" %in% stages) supplement <- TRUE
cli_args$stages <- NULL
cli_overrides <- cli_args
if (!is.null(cli_overrides$PBWPFVC_TABLES_PATH)) {
  p <- path.expand(cli_overrides$PBWPFVC_TABLES_PATH)
  if (!dir.exists(p)) stop("--site_path does not exist: ", p)
  cli_overrides$PBWPFVC_TABLES_PATH <- normalizePath(p)
}
if (!is.null(cli_overrides$PBWPFVC_FILE_TYPE) && !cli_overrides$PBWPFVC_FILE_TYPE %in% c("parquet", "csv", "fst"))
  stop("--file_type must be parquet, csv or fst")
if (!is.null(cli_overrides$PBWPFVC_WORKERS) && !grepl("^[1-9][0-9]*$", cli_overrides$PBWPFVC_WORKERS))
  stop("--workers must be a whole number of 1 or more")
# the switches every script reads (lib/sizes.R, the SUPPLEMENT blocks); --sensitivity
# and --supplement set them, otherwise an unset variable keeps each script's default
if (sensitivity) cli_overrides$PBWPFVC_SIZES <- "all"
if (supplement)  cli_overrides$PBWPFVC_SUPPLEMENT <- "1"
if (rebuild)     cli_overrides$PBWPFVC_REBUILD <- "1"
# Child Rscript processes inherit the environment, and utils/config.R applies these.
if (length(cli_overrides)) do.call(Sys.setenv, cli_overrides)

# --- In-process thread limits (--thread_limit) --------------------------------
# Off by default: each step's own process uses as many threads as its libraries choose.
# The Apple silicon segfaults in threaded steps ("caught segfault ... address 0x8") came
# from two OpenMP runtimes in one session, not from threads as such (section 1b checks
# for that). The limit stays available as a fallback. Each step is a separate Rscript,
# so it is set in that step's environment before it starts; worker processes get one
# thread each anyway (lib/parallel_common.R).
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

# a PBWPFVC_SIZES set by hand to more than pfvc counts as --sensitivity for the checks below
if (!sensitivity && !Sys.getenv("PBWPFVC_SIZES", "pfvc") %in% c("", "pfvc")) sensitivity <- TRUE

message("=============================================================")
message("PBW vs PFVC pipeline runner")
message("Repository root: ", repo_root)
for (k in setdiff(names(cli_overrides), c("PBWPFVC_SIZES", "PBWPFVC_SUPPLEMENT", "PBWPFVC_REBUILD")))
  message("Override ", k, " = ", cli_overrides[[k]])
message("Stages: ", paste(stages, collapse = ", "))
message("Lung sizes: ", if (sensitivity) "PFVC and the sensitivity sizes (--sensitivity)" else "PFVC")
message("Supplement: ", if (supplement) "on" else "off (--supplement)")
message("One thread inside each step for: ", if (length(limited_groups)) paste(limited_groups, collapse = ", ") else "nothing",
        " (--thread_limit). Worker processes are unaffected.")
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
# seen Dec 2026 in a supplement script). uvr before 0.4.7 caused it (Dec 2026): sync replaced
# a GitHub-pinned package with a same-version Posit Package Manager binary (uvr issue #300).
# Stop here, with the fix, rather than mid-run.
# The core needs only pred_GLI (predicted FVC). The sensitivity sizes (alveolar volume,
# TLC; --sensitivity) and the supplement need pred_GLIdiff and pred_GLIvol, which only the
# GitHub build has, so the CRAN release is enough for the core.
gli_needed <- c("pred_GLI", if (sensitivity || "supplement" %in% stages) c("pred_GLIdiff", "pred_GLIvol"))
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
message("[00] rspiro: ", paste(gli_needed, collapse = ", "), " available.\n")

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


# --- 2. The steps -------------------------------------------------------------------
# Each step is an R script in code/ and the gate it runs with: "1" the paper's cohort,
# "0" the ungated one (PBWPFVC_VTPBW_GATE, set for that step only).
# `args` are passed to the script after its path (e.g. 08's --age25).
step <- function(scripts, gate = "1", args = "") data.frame(script = scripts, gate = gate, args = args, stringsAsFactors = FALSE)
SUPPLEMENT_BOTH <- c("supplement/xsec_dp_vtpfvc_additive.R")
stage_steps <- list(
  cohorts       = step("01_build_cohorts.R"),
  size          = step("02_size_comparison.R"),
  vt            = rbind(step("03_vt_pfvc_vs_vt_pbw.R", "1"), step("03_vt_pfvc_vs_vt_pbw.R", "0")),
  outcomes      = step("04_outcomes.R"),
  mechanics     = step("05_mechanics.R"),
  injury_slopes = step("06_injury_slopes.R"),
  injury_lag    = step("07_injury_lag.R"),
  joint_model   = step("08_injury_joint_model.R"),
  joint_model_age25 = step("08_injury_joint_model.R", args = "--age25"),
  supplement    = rbind(step(c(SUPPLEMENT_BOTH, "supplement/xsec_vtpbw_gate_collider.R"), "1"),
                        step(SUPPLEMENT_BOTH, "0")))
pipeline_steps <- do.call(rbind, stage_steps[stages])
rownames(pipeline_steps) <- NULL
step_label <- function(i) paste0(pipeline_steps$script[i], if (nzchar(pipeline_steps$args[i])) paste0(" ", pipeline_steps$args[i]) else "",
                                  if (pipeline_steps$gate[i] == "0") " (ungated cohort)" else "")

# the site's folders, from the same configuration every script reads (utils/config.R)
cfg_env <- new.env()
source(file.path("utils", "config.R"), local = cfg_env)
paths <- cfg_env$config
rscript_bin <- file.path(R.home("bin"), "Rscript")

# --plan: the cohort steps' plan (01 decides them), then the analyses; nothing is run
if (plan_only) {
  if ("cohorts" %in% stages) {
    Sys.setenv(PBWPFVC_PLAN = "1")
    status <- system2(rscript_bin, shQuote(file.path("code", "01_build_cohorts.R")))
    Sys.unsetenv("PBWPFVC_PLAN")
    if (!identical(status, 0L)) stop("01_build_cohorts.R --plan failed")
  }
  for (i in which(pipeline_steps$script != "01_build_cohorts.R")) message("[plan] run    ", step_label(i))
  message("[plan] nothing was run (--plan)")
  quit(save = "no", status = 0)
}

# Without the cohorts stage, the analyses read the cohorts already on disk: refuse to
# start if one is missing or was built from other CLIF tables.
if (!"cohorts" %in% stages) {
  site_dir <- paths$intermediate_site
  needs <- c(file.path(site_dir, c("analysis_cross_sectional.parquet", "analysis_cross_sectional_ungated.parquet",
                                   "analysis_surrogate.parquet")),
             file.path(site_dir, "controls", "nosupport", "analysis_cross_sectional.parquet"))
  missing <- needs[!file.exists(needs)]
  if (length(missing))
    stop("These cohort files are missing; add cohorts to --stages:\n  ", paste(missing, collapse = "\n  "))
  source(file.path("code", "lib", "cohort_cache.R"))
  for (f in needs[c(1, 4)]) {
    n_bad <- foreign_ids(f, paths)
    if (n_bad) stop("The cached cohort file ", f, " holds ", n_bad, " hospitalization(s) that are not in ", paths$tables_path,
                    ": it was built from other CLIF tables. Rebuild it: add cohorts to --stages, with --rebuild.")
  }
}

# --- Clear a results block before it is rewritten -------------------------------------
# A file that an older version of the code wrote (and this one no longer does) would
# otherwise travel with the site's return. A block is cleared only when every stage that
# writes to it runs in this pass. Cleared just before its first writer runs:
#   final/cross_sectional/ and final/ungated/cross_sectional/  before 03 (the vt stage),
#     keeping the cohort build's own tables (attrition_log_*, dist_*)
#   final/surrogate/   before 02, when size, outcomes, mechanics, injury_slopes and
#     injury_lag all run (02, 04, 05, 06 and 07 write there)
#   final/supplement/ and final/ungated/supplement/   before the supplement stage
# final/injury/ is never cleared: the joint models cache their fits and write each
# marker's tables whole (PBWPFVC_JM_REPLACE_TABLES=1). The control's own folder
# (final/controls/) is not touched.
clear_block <- function(dirs, keep = NULL) {
  old <- unlist(lapply(dirs, list.files, full.names = TRUE))
  if (!is.null(keep)) old <- old[!grepl(keep, basename(old))]
  if (length(old)) {
    message("[00] Clearing ", length(old), " file(s) from ", paste(dirs, collapse = " and "), " before the rerun")
    unlink(old, recursive = TRUE)
  }
}
fr <- paths$final_root
clear_before <- list(
  "03_vt_pfvc_vs_vt_pbw.R" = function() clear_block(file.path(fr, c("cross_sectional", "ungated/cross_sectional")),
                                                     keep = "^(attrition_log_|dist_)"),
  "02_size_comparison.R" = function()
    if (all(c("size", "outcomes", "mechanics", "injury_slopes", "injury_lag") %in% stages))
      clear_block(file.path(fr, "surrogate")),
  "supplement/xsec_dp_vtpfvc_additive.R" = function() clear_block(file.path(fr, c("supplement", "ungated/supplement"))))

# --- 3. Run ---------------------------------------------------------------------------
# Every step gets --thread_limit's groups (THREAD_GROUPS, above; none by default). 06 and
# 07 also run separate R worker processes (--workers; lib/parallel_common.R), and 08
# runs JMbayes2 chains in parallel; the limit does not touch those.
# PBWPFVC_VTPBW_GATE is set for each child and removed afterwards, so it never leaks
# into a later step (utils/config.R stops if it meets a control cohort).
Sys.unsetenv(c("PBWPFVC_VTPBW_GATE", "PBWPFVC_COHORT"))
cleared <- character(0)
for (i in seq_len(nrow(pipeline_steps))) {
  script_name <- pipeline_steps$script[i]
  if (script_name %in% names(clear_before) && !script_name %in% cleared) {
    clear_before[[script_name]](); cleared <- c(cleared, script_name)
  }
  message("=============================================================")
  message("[00] Running ", step_label(i), " ...")
  message("=============================================================")
  if (pipeline_steps$gate[i] == "0") Sys.setenv(PBWPFVC_VTPBW_GATE = "0")
  threads_before <- Sys.getenv(THREAD_ENV, unset = NA)
  if (length(STEP_THREAD_ENV)) do.call(Sys.setenv, as.list(setNames(rep("1", length(STEP_THREAD_ENV)), STEP_THREAD_ENV)))
  status <- system2(rscript_bin, c(shQuote(file.path("code", script_name)),
                                   if (nzchar(pipeline_steps$args[i])) strsplit(pipeline_steps$args[i], " ")[[1]]))
  for (v in THREAD_ENV) if (is.na(threads_before[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, setNames(list(threads_before[[v]]), v))
  Sys.unsetenv("PBWPFVC_VTPBW_GATE")
  if (!identical(status, 0L))
    stop("Pipeline halted: ", step_label(i), " exited with status ", status, ". Fix the error above before re-running.")
  message("[00] ", step_label(i), " completed successfully.\n")
}

message("=============================================================")
message("[00] Pipeline complete. All scripts ran successfully.")
# utils/config.R sources clif_paths.R into the global environment, so look it up from cfg_env outward
manifest <- get("write_manifest", envir = cfg_env, mode = "function")(paths, counts = list(stages = paste(stages, collapse = ","), steps = nrow(pipeline_steps)))
message("Results (masked aggregates, for review): ", paths$final_root, ", sorted into cross_sectional/, surrogate/, injury/",
        if (supplement) " and supplement/" else "", ", with the ungated cohort's twins in ungated/.")
message("Run manifest: ", manifest)
message("Intermediates (row-level, never shared): ", paths$intermediate_site)
message("Release reviewed aggregates to output/final_no_phi/ by hand with release_result() (SOP.md).")
message("=============================================================")
