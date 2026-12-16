# =============================================================================
# lib/cohort_cache.R: is a cached cohort file from the current CLIF tables?
# =============================================================================
# Used by 00_run_pipeline.R and 01_build_cohorts.R. A cached output that holds
# hospitalizations the current CLIF tables lack was built from other tables (another
# extract, or another site's data under the same site name) and is never reused.
#   foreign_ids(out, paths)  the number of such hospitalizations in out (0 when either
#                            side cannot be read); paths is utils/config.R's config
# =============================================================================

.clif_ids_env <- new.env()
current_clif_ids <- function(paths) {
  if (is.null(.clif_ids_env$ids)) {
    f <- file.path(paths$tables_path, paste0("clif_hospitalization.", paths$file_type))
    .clif_ids_env$ids <- if (!file.exists(f)) NULL else as.character(switch(paths$file_type,
      parquet = arrow::read_parquet(f, col_select = "hospitalization_id")$hospitalization_id,
      csv = readr::read_csv(f, col_select = "hospitalization_id", col_types = readr::cols(.default = "c"), show_col_types = FALSE)$hospitalization_id,
      fst = fst::read_fst(f, columns = "hospitalization_id")$hospitalization_id))
  }
  .clif_ids_env$ids
}
foreign_ids <- function(out, paths) {
  ids <- tryCatch(if (grepl("\\.rds$", out)) { x <- readRDS(out); if (is.data.frame(x)) x$hospitalization_id else x } else
    arrow::read_parquet(out, col_select = "hospitalization_id")$hospitalization_id, error = function(e) NULL)
  clif <- current_clif_ids(paths)
  if (is.null(ids) || is.null(clif)) return(0L)
  ids <- unique(as.character(ids[!is.na(ids)]))
  sum(!ids %in% clif)
}
