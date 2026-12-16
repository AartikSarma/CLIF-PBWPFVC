# =============================================================================
# Masking: one rule for every table that leaves a site
# =============================================================================
# Every analysis script writes its tables through write_masked_csv(), so the same
# rule applies everywhere: a count from 1 to MIN_CELL - 1 reads "<MIN_CELL", estimates
# for a group smaller than MIN_CELL are blanked, and a table that still holds a small
# count is refused rather than written. A count column is any column whose name
# matches COUNT_COLUMNS; a script names any other count columns in extra_counts.
# The site's config$min_cell_size overrides MIN_CELL (site_min_cell()).
# =============================================================================

MIN_CELL <- 10
COUNT_COLUMNS <- "(^n$|_n$|^n_|^n[A-Z]|^rows$|^count$|_count$|^deaths|_deaths$|^events$|_events$|^extubations|^patients|_patients$)"
mask_small <- function(x, threshold = MIN_CELL) {
  # a count column can arrive as text (a table merged with rows read back from a masked
  # CSV), so test the numbers inside it rather than its type
  v <- suppressWarnings(as.numeric(x))
  small <- !is.na(v) & v > 0 & v < threshold
  if (is.numeric(x) || any(small)) { x <- as.character(x); x[small] <- paste0("<", threshold) }
  x
}
# Mask count columns; where a row describes a group (subgroup rows of the distribution
# table), blank its estimates when the group is smaller than the threshold.
mask_export <- function(x, threshold = MIN_CELL, group_estimates = character(), extra_counts = character()) {
  cnt <- union(grep(COUNT_COLUMNS, names(x), value = TRUE), intersect(extra_counts, names(x)))
  if (length(group_estimates) && "n" %in% names(x) && is.numeric(x$n)) {
    small <- !is.na(x$n) & x$n > 0 & x$n < threshold
    for (g in intersect(group_estimates, names(x))) x[[g]][small] <- NA
  }
  for (cn in cnt) x[[cn]] <- mask_small(x[[cn]], threshold)
  x
}
# Refuse to write a table that still holds an unmasked small count.
assert_export_safe <- function(x, threshold = MIN_CELL, what = "table", extra_counts = character()) {
  for (cn in union(grep(COUNT_COLUMNS, names(x), value = TRUE), intersect(extra_counts, names(x)))) {
    v <- suppressWarnings(as.numeric(x[[cn]]))
    if (any(!is.na(v) & v > 0 & v < threshold)) stop("export check: ", what, " column ", cn, " holds a count under ", threshold)
  }
  invisible(x)
}

# The site's small-cell threshold (config$min_cell_size, else MIN_CELL).
site_min_cell <- function(config = NULL) {
  v <- if (is.null(config)) NULL else config$min_cell_size
  v <- suppressWarnings(as.integer(if (is.null(v)) MIN_CELL else v))
  if (length(v) != 1 || is.na(v) || v < 1) MIN_CELL else v
}
# Mask, check and write one table. Returns the masked table invisibly.
write_masked_csv <- function(x, path, threshold = MIN_CELL, group_estimates = character(),
                             extra_counts = character()) {
  x <- as.data.frame(x)
  x <- mask_export(x, threshold, group_estimates, extra_counts)
  assert_export_safe(x, threshold, basename(path), extra_counts)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(x, path)
  invisible(x)
}
