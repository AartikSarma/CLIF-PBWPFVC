# =============================================================================
# Which site folders a pooling script reads (code/pooling/)
# =============================================================================
# The coordinator's results root holds one folder per site, each that site's
# returned results folder (<results_directory>/<site>/ at the site: cross_sectional/,
# surrogate/, injury/, ...). Every pooling script finds its sites here instead of
# being told them: each folder under the root, except "All sites" (the pooled
# output) and hidden folders, that holds the block the script reads. A folder
# without that block is skipped, and the reason is printed.
#
# The site name in a site's file names ({prefix}_{site}.csv) is the name the site
# ran under (config.json's site_name). It is read from the files, so a folder can
# be renamed by the coordinator without breaking the reads.
#
# What each script needs:
#   surrogate        surrogate/surrogate_cohort_<site>.csv            (surrogate_report.R)
#   surrogate_pool   surrogate/surrogate_{compliance,psv,mortality}_<site>.csv (surrogate_pool.R)
#   attrition        cross_sectional/attrition_log_<site>.csv         (pooled_biotrauma.R,
#                    pooled_displays.R: the anonymised site labels are ranked from it)
#
# An environment variable listing folders (PBWPFVC_POOL_SITES, or a script's own)
# is an optional override; a folder it names that lacks the block stops the script,
# because the list was asked for by hand.
#
# Usage: source(file.path("code", "lib", "pooling_sites.R"))
#        found <- pooling_sites(root, "surrogate")    # tibble: folder, site, use, reason
#        sites <- found$folder[found$use]
# =============================================================================

POOLED_FOLDER <- "All sites"

# The results root: PBWPFVC_RESULTS_ROOT, else config/config.json's results_directory
# (an empty value means the default ../clif_workspace/<repo>/results, as in
# utils/clif_paths.R), else results/. Nothing is created.
pooling_results_root <- function() {
  root <- Sys.getenv("PBWPFVC_RESULTS_ROOT", "")
  if (nzchar(root)) return(root)
  json <- file.path("config", "config.json")
  if (file.exists(json)) {
    rd <- jsonlite::fromJSON(json)$results_directory
    repo <- normalizePath(getwd())
    root <- if (is.null(rd) || !nzchar(rd)) file.path(dirname(repo), "clif_workspace", basename(repo), "results") else path.expand(rd)
    if (dir.exists(root)) return(root)
  }
  "results"
}

# comma-separated environment variable -> character vector (empty when unset)
pooling_env_list <- function(var) {
  x <- Sys.getenv(var, "")
  if (nzchar(x)) trimws(strsplit(x, ",")[[1]]) else character()
}

# The site name(s) in a folder's files matching <dir>/<prefix><site>.csv
.site_names_in <- function(dir, prefix) {
  fs <- list.files(dir, pattern = paste0("^", prefix, ".+\\.csv$"))
  unique(sub("\\.csv$", "", substring(fs, nchar(prefix) + 1)))
}

POOLING_NEEDS <- list(
  surrogate      = list(dir = "surrogate", prefix = "surrogate_cohort_", also = character()),
  surrogate_pool = list(dir = "surrogate", prefix = "surrogate_cohort_",
                        also = c("surrogate_compliance_", "surrogate_psv_", "surrogate_mortality_")),
  # the attrition log in cross_sectional/ (current returns), or flat or under final/ (older
  # returns), wherever utils/site_anonymization.R looks for it
  attrition      = list(dir = "cross_sectional", prefix = "attrition_log_", also = character(),
                        older = c(".", "final", file.path("final", "cross_sectional")))
)

# One folder: can it be read for `need`, under which site name, and if not, why.
pooling_check_folder <- function(root, folder, need) {
  spec <- POOLING_NEEDS[[need]]
  if (is.null(spec)) stop("unknown pooling need: ", need)
  path <- file.path(root, folder)
  out <- function(site, use, reason) tibble::tibble(folder = folder, site = site, use = use, reason = reason)
  if (!dir.exists(path)) return(out(NA_character_, FALSE, "no such folder under the results root"))
  block <- file.path(path, spec$dir)
  for (o in spec$older) if (!dir.exists(block) || !length(.site_names_in(block, spec$prefix)))
    if (length(.site_names_in(file.path(path, o), spec$prefix))) block <- file.path(path, o)
  if (!dir.exists(block)) {
    sub <- list.dirs(path, recursive = FALSE, full.names = FALSE)
    down <- sub[dir.exists(file.path(path, sub, spec$dir))]
    if (length(down))
      return(out(NA_character_, FALSE, paste0("its ", spec$dir, "/ is one folder down, in ", down[1], "/; move that folder's contents up into ", folder, "/")))
    return(out(NA_character_, FALSE, paste0("no ", spec$dir, "/ folder")))
  }
  names_found <- .site_names_in(block, spec$prefix)
  if (!length(names_found)) return(out(NA_character_, FALSE, paste0("no ", spec$prefix, "<site>.csv in ", spec$dir, "/")))
  if (length(names_found) > 1)
    return(out(NA_character_, FALSE, paste0(spec$dir, "/ holds ", spec$prefix, " tables for more than one site name (",
                                           paste(names_found, collapse = ", "), "); keep one site per folder")))
  missing <- if (length(spec$also)) spec$also[!file.exists(file.path(block, paste0(spec$also, names_found, ".csv")))] else character()
  if (length(missing))
    return(out(names_found, FALSE, paste0("no ", paste0(missing, names_found, ".csv", collapse = ", "), " in ", spec$dir, "/")))
  out(names_found, TRUE, "")
}

# Every folder under the root (or the override list), checked for `need`.
pooling_sites <- function(root, need, override = character()) {
  if (!dir.exists(root)) stop("results root not found: ", root)
  folders <- if (length(override)) override else {
    f <- list.dirs(root, recursive = FALSE, full.names = FALSE)
    sort(f[f != POOLED_FOLDER & !startsWith(f, ".")])
  }
  found <- purrr::map_dfr(folders, function(f) pooling_check_folder(root, f, need))
  if (!nrow(found)) found <- tibble::tibble(folder = character(), site = character(), use = logical(), reason = character())
  if (length(override) && any(!found$use))
    stop("site folder(s) named by hand cannot be read:\n  ",
         paste(sprintf("%s: %s", found$folder[!found$use], found$reason[!found$use]), collapse = "\n  "))
  dup <- found$site[found$use][duplicated(found$site[found$use])]
  if (length(dup))
    stop("the same site name is in more than one folder (", paste(unique(dup), collapse = ", "), "): ",
         paste(found$folder[found$use & found$site %in% dup], collapse = ", "), "; keep one copy")
  found
}

# Print which folders are used and which are skipped, and why.
pooling_report_sites <- function(found, what) {
  used <- found[found$use, ]
  skipped <- found[!found$use, ]
  message(what, ": ", nrow(used), " site(s)",
          if (nrow(used)) paste0(": ", paste(ifelse(used$folder == used$site, used$folder,
                                                    paste0(used$folder, " (files named ", used$site, ")")), collapse = ", ")) else "")
  if (nrow(skipped)) message("  skipped:\n    ", paste(sprintf("%s: %s", skipped$folder, skipped$reason), collapse = "\n    "))
  invisible(used)
}

# Counts in a site's tables are masked for export (lib/masking.R): 1 to threshold - 1
# reads "<threshold", so a count column read back from a CSV can be text.
# masked_count() gives the count as a number, a masked cell as NA;
# masked_cap() gives the most a masked cell can hold (threshold - 1), else NA.
masked_count <- function(x) suppressWarnings(as.numeric(x))
masked_cap <- function(x) {
  x <- as.character(x)
  cap <- suppressWarnings(as.numeric(sub("^<\\s*", "", x[grepl("^<", x)])) - 1)
  out <- rep(NA_real_, length(x)); out[grepl("^<", x)] <- cap; out
}
