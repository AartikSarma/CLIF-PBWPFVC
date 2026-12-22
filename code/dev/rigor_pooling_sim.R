# =============================================================================
# Rigor test 4: common-effect versus random-effects pooling when sites differ (dev only)
# =============================================================================
# The pooling scripts report the common-effect estimate as primary (metafor "EE"/"FE")
# and REML with Hartung-Knapp as a sensitivity. This draws site estimates with a known
# mean and between-site SD (tau) and scores both intervals against the mean effect,
# with standard errors set by site size. Within-site SE: 0.35 at 3,000 patients
# (code/dev/pooling_mock.R). Usage: Rscript code/dev/rigor_pooling_sim.R <out.csv>
# =============================================================================
suppressPackageStartupMessages({ library(metafor) })
out <- commandArgs(trailingOnly = TRUE)[1]; set.seed(20261222)
N11 <- c(9000, 7000, 5500, 4500, 3500, 3000, 2500, 2000, 1500, 1200, 800); N <- list(`3` = c(7000, 3500, 1200), `11` = N11)
G <- expand.grid(k = c("3", "11"), mu = c(0, 1), tau = c(0, .2, .4, .8), stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(G)), function(i) {
  g <- G[i, ]; se <- .35 * sqrt(3000 / N[[g$k]])
  m <- t(replicate(500, { y <- rnorm(length(se), g$mu, sqrt(se^2 + g$tau^2))
    a <- rma(yi = y, sei = se, method = "EE"); b <- tryCatch(rma(yi = y, sei = se, method = "REML", test = "knha"), error = function(e) NULL)
    if (is.null(b)) return(rep(NA, 6))
    c(a$ci.lb <= g$mu & a$ci.ub >= g$mu, a$pval < .05, b$ci.lb <= g$mu & b$ci.ub >= g$mu, b$pval < .05, a$ci.ub - a$ci.lb, b$ci.ub - b$ci.lb) }))
  data.frame(g, setNames(as.list(round(colMeans(m, na.rm = TRUE), 3)), c("ce_coverage", "ce_reject", "re_coverage", "re_reject", "ce_width", "re_width")))
}))
write.csv(res, out, row.names = FALSE); print(res, row.names = FALSE)
