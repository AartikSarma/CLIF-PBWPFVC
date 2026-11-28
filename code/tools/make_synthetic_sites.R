# =============================================================================
# Build three synthetic sites for the surrogate analysis (synthetic CLIF only)
# =============================================================================
# Reads synthetic CLIF's analysis_surrogate.parquet (code/supplement/surrogate_extract.R)
# and writes, for each of synth_A, synth_B, synth_C:
#   <intermediate>/<site>/analysis_surrogate.parquet          planted world (truth: PFVC)
#   <intermediate>/<site>/surrogate_truth.json                the truth manifest; read only by
#                                                              surrogate_recovery.R
#   <intermediate>/<site>_native/analysis_surrogate.parquet   native world (nothing planted)
# It refuses any base site but synthetic CLIF, so it can never resample real patients.
#
# Settings: PBWPFVC_SURROGATE_TRUTH (default pfvc), PBWPFVC_SURROGATE_SEED (default 20261128).
# Run from the repository root:  uvr run code/tools/make_synthetic_sites.R
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(arrow); library(jsonlite) })
source("utils/config.R")
source(file.path("code", "supplement", "surrogate_common.R"))
source(file.path("code", "supplement", "surrogate_generator.R"))

if (!identical(config$base_site, "synthetic_clif") || !grepl("synth", config$tables_path, ignore.case = TRUE))
  stop("make_synthetic_sites.R resamples synthetic CLIF only; site '", config$base_site, "' at '", config$tables_path, "' is refused.")
truth <- Sys.getenv("PBWPFVC_SURROGATE_TRUTH", "pfvc")
seed0 <- as.integer(Sys.getenv("PBWPFVC_SURROGATE_SEED", "20261128"))

src <- file.path(config$intermediate_site, "analysis_surrogate.parquet")
if (!file.exists(src)) stop("Missing ", src, "; run code/supplement/surrogate_extract.R first.")
base <- common_sample(prepare_surrogate(arrow::read_parquet(src)))
message("base: ", sum(base$cohort == "vent"), " ventilated and ", sum(base$cohort == "control"),
        " controls in the common sample (every size defined, age <= 80)")

for (i in seq_along(SITE_SPECS)) {
  site <- names(SITE_SPECS)[i]
  native <- make_site(base, site, seed0 + i)
  planted <- plant(native, site, truth, seed0 + 100 + i)
  manifest <- attr(planted, "truth")
  for (pair in list(list(name = paste0(site, "_native"), d = native), list(name = site, d = planted))) {
    dir <- file.path(config$intermediate_directory, pair$name)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    out <- pair$d; attr(out, "truth") <- NULL
    out$death_prob_true <- NULL
    arrow::write_parquet(out, file.path(dir, "analysis_surrogate.parquet"))
  }
  jsonlite::write_json(manifest, file.path(config$intermediate_directory, site, "surrogate_truth.json"),
                       auto_unbox = TRUE, pretty = TRUE, digits = NA)
  message(site, ": ", SITE_SPECS[[site]]$label, "; truth ", truth, "; ",
          sum(planted$cohort == "vent"), " ventilated, ", sum(planted$cohort == "control"), " controls")
}
