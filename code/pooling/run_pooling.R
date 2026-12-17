# =============================================================================
# Pool every returned site: one command for the coordinator
# =============================================================================
# Put each site's returned results folder under one results root, one folder per
# site (any name; the site name is read from the file names), then run from the
# repository root:
#
#   uvr run code/pooling/run_pooling.R
#
# The root is PBWPFVC_RESULTS_ROOT, else config/config.json's results_directory (the
# folder your own run writes <site>/ into, so your site is already there), else
# results/. The steps, in order, each a separate Rscript like the site pipeline:
#   surrogate_pool.R     size, outcome, mechanics and slope models (needs two or more sites)
#   surrogate_report.R   the surrogate review report (markdown + HTML)
#   pooled_biotrauma.R   the joint models (per 0.1 log units of PFVC)
#   pooled_injury.R      the injury slopes (06) and day-by-day changes (07), and the
#                        slopes' ventilated-minus-control contrast
#   pooled_displays.R    Figures 1, 2 and S1
#   manuscript_set.R     the numbered tables, Figure 3 and All sites/INDEX.md, from what
#                        the steps above wrote and the sites' own tables (lib/manuscript_items.R)
# Each step finds its own sites (lib/pooling_sites.R): every folder except All sites/
# that holds the block it reads. This script first prints, for each step, which
# folders it will use and which it skips and why, then runs the steps and stops at the
# first that fails. Nothing here refits a model: the joint models are read from the
# tables each site returned.
#
# Settings (all optional):
#   PBWPFVC_RESULTS_ROOT   the results root
#   PBWPFVC_POOL_SITES     a comma-separated list of folders, in place of discovery
#   PBWPFVC_POOL_LABEL     the pooled surrogate label (default all)
#   PBWPFVC_POOL_STEPS     a comma-separated subset of: surrogate_pool, surrogate_report,
#                          biotrauma, injury, displays, manuscript (default all six)
# Output: <root>/All sites/: the numbered figures and tables and INDEX.md, which maps
# each to what it shows and the script that makes it; the pooled estimates behind them in
# All sites/estimates/; the surrogate pool and its review report in All sites/surrogate/.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(purrr) })
source(file.path("code", "lib", "pooling_sites.R"))

root <- normalizePath(pooling_results_root(), mustWork = FALSE)
if (!dir.exists(root)) stop("results root not found: ", root, ". Set PBWPFVC_RESULTS_ROOT to the folder that holds one folder per site.")
override <- pooling_env_list("PBWPFVC_POOL_SITES")
label <- Sys.getenv("PBWPFVC_POOL_LABEL", "all")
ALL_STEPS <- c(surrogate_pool = "surrogate_pool.R", surrogate_report = "surrogate_report.R",
               biotrauma = "pooled_biotrauma.R", injury = "pooled_injury.R", displays = "pooled_displays.R",
               manuscript = "manuscript_set.R")
NEED <- c(surrogate_pool = "surrogate_pool", surrogate_report = "surrogate", biotrauma = "attrition", injury = "attrition", displays = "attrition",
          manuscript = "attrition")
MIN_SITES <- c(surrogate_pool = 2, surrogate_report = 1, biotrauma = 1, injury = 1, displays = 1, manuscript = 1)
steps <- pooling_env_list("PBWPFVC_POOL_STEPS")
if (!length(steps)) steps <- names(ALL_STEPS)
if (length(bad <- setdiff(steps, names(ALL_STEPS))))
  stop("PBWPFVC_POOL_STEPS: unknown step(s) ", paste(bad, collapse = ", "), "; choose from ", paste(names(ALL_STEPS), collapse = ", "))

message("=============================================================")
message("Pooling the sites under ", root)
folders <- if (length(override)) override else {
  f <- list.dirs(root, recursive = FALSE, full.names = FALSE); sort(f[f != POOLED_FOLDER & !startsWith(f, ".")]) }
message(length(folders), " folder(s)", if (length(override)) " (PBWPFVC_POOL_SITES)" else "", ": ", paste(folders, collapse = ", "))
message("=============================================================")

# which folders each step will read, and why the others are skipped
plan <- lapply(steps, function(st) {
  found <- pooling_sites(root, NEED[[st]], override)
  pooling_report_sites(found, st)
  n <- sum(found$use)
  run <- n >= MIN_SITES[[st]]
  if (!run) message("  -> ", st, " not run: it needs ", MIN_SITES[[st]], " site(s) and found ", n)
  list(step = st, run = run)
})
message("=============================================================")

rscript_bin <- file.path(R.home("bin"), "Rscript")
Sys.setenv(PBWPFVC_RESULTS_ROOT = root, PBWPFVC_POOL_LABEL = label)
# the report reads the pooled label written here, or none when the pool was not run
pooled_now <- any(map_lgl(plan, ~ .x$step == "surrogate_pool" && .x$run))
if (!nzchar(Sys.getenv("PBWPFVC_REPORT_POOLS"))) Sys.setenv(PBWPFVC_REPORT_POOLS = if (pooled_now) label else "none")
ran <- character()
to_run <- map_chr(Filter(function(p) p$run, plan), "step")
for (p in plan) {
  if (!p$run) next
  message("[pool] Running ", ALL_STEPS[[p$step]], " ...")
  status <- system2(rscript_bin, shQuote(file.path("code", "pooling", ALL_STEPS[[p$step]])))
  if (!identical(status, 0L))
    stop("Pooling halted: ", ALL_STEPS[[p$step]], " exited with status ", status, ". Fix the error above, then re-run ",
         "(PBWPFVC_POOL_STEPS=", paste(setdiff(to_run, ran), collapse = ","),
         " runs only the steps from here on).")
  ran <- c(ran, p$step)
  message("[pool] ", ALL_STEPS[[p$step]], " done.\n")
}
message("=============================================================")
message("Pooling complete: ", if (length(ran)) paste(ran, collapse = ", ") else "no step had enough sites", ".")
message("Output: ", file.path(root, POOLED_FOLDER), if ("manuscript" %in% ran) paste0("; index: ", file.path(root, POOLED_FOLDER, "INDEX.md")) else "", if ("surrogate_report" %in% ran)
  paste0("; report: ", file.path(root, POOLED_FOLDER, "surrogate", "report", "surrogate_report.html")) else "")
message("=============================================================")
