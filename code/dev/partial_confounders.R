# Partial confounders by pairing redraws (dev; synthetic data only; post hoc).
# Pairs the ith unadjusted death redraw (04, site's size), the ith compliance redraw (05, pipeline
# model with quality limits) and the ith marker-slope redraw (06) across worlds, to mimic a
# confounder that acts on only some outcomes. Because outcomes were drawn independently given the
# covariates, each pairing is one draw of the three outcomes on the fixed cohort. The large world's
# marker redraws stand in for a confounded marker effect of matched size (0.15). A signal is a
# one-sided 95% interval excluding zero in the lung-size direction (est - 1.96 se > 0).
# Usage: Rscript code/dev/partial_confounders.R death.csv.gz ms_redraw.csv.gz ms_confmech.csv.gz marker.csv.gz [out.csv]
#   death:   death_redraw.R output (world, seed, scale, analysis, spec, est, se)
#   ms:      mech_redraw.R output (world, draw, limits, model, b2, se2); confmech: same, world confmech
#   marker:  marker_redraw.R output (marker, world, draw, gamma, se)
a <- commandArgs(trailingOnly = TRUE)
rd <- function(f) read.csv(f, stringsAsFactors = FALSE)
de <- rd(a[[1]]); ms <- rbind(rd(a[[2]]), rd(a[[3]])); mk <- rd(a[[4]])
sig <- function(est, se) est - 1.96 * se > 0
death <- function(w) { x <- de[de$world == w & de$scale == 1 & as.numeric(de$analysis) == 4 & de$spec == "none", ]
  x <- x[order(x$seed), ]; sig(x$est, x$se)[1:1000] }
compl <- function(w) { x <- ms[ms$world == w & ms$model == "pipeline" & ms$limits %in% c(TRUE, "TRUE"), ]
  x <- x[order(x$draw), ]; sig(x$b2, x$se2)[1:1000] }
marker <- function(w) { s <- sapply(c("platelets", "creatinine"), function(m) {
  x <- mk[mk$world == w & mk$marker == m, ]; x <- x[order(x$draw), ]; sig(x$gamma, x$se)[1:1000] })
  s[, 1] | s[, 2] }
wilson <- function(k, n, z = 1.96) { p <- k / n; c <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); c(max(0, c - h), min(1, c + h)) }
combos <- list(
  "check: small world"                 = c("small", "small", "small"),
  "null world"                         = c("null", "null", "null"),
  "death only confounded"              = c("confnull", "null", "null"),
  "death and compliance confounded"    = c("confnull", "confmech", "null"),
  "death and markers confounded"       = c("confnull", "null", "large"),
  "compliance and markers confounded"  = c("null", "confmech", "large"))
res <- do.call(rbind, lapply(names(combos), function(k) { w <- combos[[k]]
  p <- death(w[1]) & compl(w[2]) & marker(w[3]); n <- sum(!is.na(p)); s <- sum(p, na.rm = TRUE)
  ci <- 100 * wilson(s, n)
  data.frame(combination = k, death_world = w[1], compliance_world = w[2], marker_world = w[3],
             n = n, pattern = s, pct = 100 * s / n, lo = ci[1], hi = ci[2]) }))
print(res, digits = 3, row.names = FALSE)
if (length(a) > 4) write.csv(res, a[[5]], row.names = FALSE)
