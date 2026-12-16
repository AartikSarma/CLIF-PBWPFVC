# =============================================================================
# Which estimates of lung size the analyses run on
# =============================================================================
# The core runs on one size: predicted FVC (GLI 2012). The other sizes (PFVC at age
# 25, alveolar volume, TLC, GLI Global PFVC) are sensitivity analyses, off by default.
#
#   PBWPFVC_SIZES=pfvc   the default: PFVC only
#   PBWPFVC_SIZES=all    every size the script knows (the runner's --sensitivity flag)
#   PBWPFVC_SIZES=pfvc,ptlc   a list: PFVC plus the named sizes
#
# PFVC is always kept, and always first. The runner sets the variable; a site never
# needs to set it by hand.
# =============================================================================
active_size_names <- function(known) {
  v <- trimws(Sys.getenv("PBWPFVC_SIZES", "pfvc"))
  want <- if (!nzchar(v) || identical(v, "pfvc")) "pfvc" else if (identical(v, "all")) known else
    trimws(strsplit(v, ",")[[1]])
  bad <- setdiff(want, c(known, "all"))
  if (length(bad)) stop("PBWPFVC_SIZES: unknown size(s) ", paste(bad, collapse = ", "),
                        "; known: ", paste(known, collapse = ", "), ", or all")
  want <- union("pfvc", intersect(want, known))
  known[known %in% want][order(match(known[known %in% want], want))]
}
# TRUE when any size other than PFVC runs
sensitivity_sizes_on <- function() {
  v <- trimws(Sys.getenv("PBWPFVC_SIZES", "pfvc"))
  nzchar(v) && !identical(v, "pfvc")
}
