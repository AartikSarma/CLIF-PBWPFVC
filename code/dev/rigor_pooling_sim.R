# =============================================================================
# Rigor test 4: how to pool when datasets differ (dev only)
# =============================================================================
# Draws dataset estimates with a known mean and between-dataset SD (tau) and scores three
# 95% intervals against the mean effect, with standard errors set by cohort size (0.35 at
# 3,000 patients, code/dev/pooling_mock.R):
#   ce    common effect (inverse variance)
#   hk    random effects, REML with Hartung-Knapp, as metafor's test = "knha"
#   re    the same, never narrower than the unmodified interval (test = "adhoc"): what
#         code/lib/pool_effects.R reports from three datasets up
# With two datasets the script also scores ce against the average effect in those two
# (ce_coverage_these), which is all two datasets can estimate.
# Usage: Rscript code/dev/rigor_pooling_sim.R <out.csv> [draws]
# =============================================================================
suppressPackageStartupMessages({ library(metafor) })
args <- commandArgs(trailingOnly = TRUE); out <- args[1]; R <- as.integer(if (length(args) > 1) args[2] else 1000)
set.seed(20261222)
N <- list(`2` = c(7000, 5000), `3` = c(7000, 3500, 1200), `5` = c(7000, 5000, 3500, 2000, 1200),
          `11` = c(9000, 7000, 5500, 4500, 3500, 3000, 2500, 2000, 1500, 1200, 800))
G <- expand.grid(k = names(N), mu = c(0, 1), tau = c(0, .2, .4, .8), stringsAsFactors = FALSE)
fit <- function(y, se, method, test) tryCatch(rma(yi = y, sei = se, method = method, test = test), error = function(e) NULL)
score <- function(f, mu) if (is.null(f)) rep(NA, 3) else c(f$ci.lb <= mu & f$ci.ub >= mu, f$pval < .05, f$ci.ub - f$ci.lb)
res <- do.call(rbind, lapply(seq_len(nrow(G)), function(i) {
  g <- G[i, ]; se <- .35 * sqrt(3000 / N[[g$k]]); w <- 1 / se^2
  m <- t(replicate(R, { th <- rnorm(length(se), g$mu, g$tau); y <- rnorm(length(se), th, se); a <- fit(y, se, "EE", "z")
    c(score(a, g$mu), score(fit(y, se, "REML", "knha"), g$mu), score(fit(y, se, "REML", "adhoc"), g$mu), score(a, sum(w * th) / sum(w))[1]) }))
  data.frame(g, setNames(as.list(round(colMeans(m, na.rm = TRUE), 3)),
    c(outer(c("coverage", "reject", "width"), c("ce", "hk", "re"), function(x, y) paste0(y, "_", x)), "ce_coverage_these")))
}))
write.csv(res, out, row.names = FALSE); print(res, row.names = FALSE)
