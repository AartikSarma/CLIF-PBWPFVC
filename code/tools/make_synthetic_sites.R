# =============================================================================
# Build three synthetic sites for the surrogate analysis (synthetic CLIF only)
# =============================================================================
# Reads synthetic CLIF's analysis_surrogate.parquet (code/supplement/surrogate_extract.R)
# and writes, for each of synth_A, synth_B, synth_C:
#   <intermediate>/<site>_native/analysis_surrogate.parquet   native world (nothing planted)
#   <intermediate>/<site>_<truth>/analysis_surrogate.parquet  planted world, one per truth
#   <intermediate>/<site>_<truth>/surrogate_truth.json        its truth manifest (read only by
#                                                              surrogate_recovery.R and the report's
#                                                              synthetic section)
# It refuses any base site but synthetic CLIF, so it can never resample real patients.
#
# Settings: PBWPFVC_SURROGATE_TRUTHS (default pfvc,pfvc_age25,pva,ptlc,pfrc; PBW is never a truth),
#           PBWPFVC_SURROGATE_SEED (default 20261128).
# Run from the repository root:  uvr run code/tools/make_synthetic_sites.R
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(arrow); library(jsonlite) })
source("utils/config.R")
source(file.path("code", "supplement", "surrogate_common.R"))
source(file.path("code", "supplement", "surrogate_generator.R"))

if (!identical(config$base_site, "synthetic_clif") || !grepl("synth", config$tables_path, ignore.case = TRUE))
  stop("make_synthetic_sites.R resamples synthetic CLIF only; site '", config$base_site, "' at '", config$tables_path, "' is refused.")
truths <- strsplit(Sys.getenv("PBWPFVC_SURROGATE_TRUTHS", "pfvc,pfvc_age25,pva,ptlc,pfrc"), ",")[[1]]
seed0 <- as.integer(Sys.getenv("PBWPFVC_SURROGATE_SEED", "20261128"))

src <- file.path(config$intermediate_site, "analysis_surrogate.parquet")
if (!file.exists(src)) stop("Missing ", src, "; run code/supplement/surrogate_extract.R first.")
base <- valid_cohort(prepare_surrogate(arrow::read_parquet(src)))
message("base: ", sum(base$cohort == "vent"), " ventilated and ", sum(base$cohort == "control"),
        " controls with PBW and PFVC defined (ages ", min(base$age), "-", max(base$age), ")")

write_world <- function(name, d, manifest = NULL) {
  dir <- file.path(config$intermediate_directory, name)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  attr(d, "truth") <- NULL; d$death_prob_true <- NULL
  arrow::write_parquet(d, file.path(dir, "analysis_surrogate.parquet"))
  if (!is.null(manifest)) jsonlite::write_json(manifest, file.path(dir, "surrogate_truth.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
}
for (i in seq_along(SITE_SPECS)) {
  site <- names(SITE_SPECS)[i]
  native <- make_site(base, site, seed0 + i)
  write_world(paste0(site, "_native"), native)
  for (k in seq_along(truths)) {
    planted <- plant(native, site, truths[k], seed0 + 100 * k + i)
    write_world(paste0(site, "_", truths[k]), planted, attr(planted, "truth"))
  }
  message(site, ": ", SITE_SPECS[[site]]$label, "; native and ", length(truths), " planted worlds (", paste(truths, collapse = ", "),
          "); ", sum(native$cohort == "vent"), " ventilated, ", sum(native$cohort == "control"), " controls")
}
