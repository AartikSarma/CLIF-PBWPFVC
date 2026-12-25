# =============================================================================
# One pooling rule for every pooled estimate
# =============================================================================
# pool_effects(y, se) pools one estimate per dataset (a site, or MIMIC) into one row.
#
# Three or more datasets: RANDOM EFFECTS. REML with the Hartung-Knapp interval, never
#   narrower than the unmodified one (metafor test = "adhoc"). The estimand is the mean
#   effect across settings like these. pi_lo to pi_hi is the 95% prediction interval: where
#   the effect in a new setting should fall. The common-effect estimate is the sensitivity.
# Two datasets: the spread between settings cannot be estimated from two, and the
#   Hartung-Knapp interval has one degree of freedom (it is 6.5 times wider than the usual
#   one), so there is no usable random-effects estimate. `pooled` is then the
#   inverse-variance average of those two datasets and describes them only; `method` says
#   so, and both datasets' own estimates should be read first. The random-effects row is
#   kept in re_*.
# One dataset: its own estimate.
#
# Operating characteristics: code/dev/rigor_pooling_sim.R.
# A random-effects fit that fails is reported in pool_note and left NA, never replaced.
# =============================================================================
suppressPackageStartupMessages({ library(metafor) })
MIN_K_RANDOM <- 3L
POOL_METHOD <- c(random = "random effects (REML, Hartung-Knapp)", two = "average of these 2 datasets", one = "single dataset")

# The smallest true effect found with 80% power by a two-sided 5% test at this standard
# error; df is the degrees of freedom of a random-effects (Hartung-Knapp) interval
smallest_effect <- function(se, df = Inf) {
  if (!is.finite(se)) return(NA_real_)
  if (!is.finite(df)) return((stats::qnorm(0.975) + stats::qnorm(0.8)) * se)
  crit <- stats::qt(0.975, df)
  power <- function(d) suppressWarnings(stats::pt(crit, df, ncp = d, lower.tail = FALSE) + stats::pt(-crit, df, ncp = d))
  se * stats::uniroot(function(d) power(d) - 0.8, c(0, 37))$root
}

pool_effects <- function(y, se) {
  ok <- is.finite(y) & is.finite(se) & se > 0; y <- y[ok]; se <- se[ok]; k <- length(y)
  out <- tibble::tibble(k = k, method = NA_character_, pooled = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_,
                        q_p = NA_real_, i2 = NA_real_, tau2 = NA_real_, pi_lo = NA_real_, pi_hi = NA_real_,
                        re_pooled = NA_real_, re_se = NA_real_, re_lo = NA_real_, re_hi = NA_real_,
                        ce_pooled = NA_real_, ce_se = NA_real_, ce_lo = NA_real_, ce_hi = NA_real_, mde80 = NA_real_, p = NA_real_, pool_note = "")
  if (k == 0) { out$pool_note <- "no estimate"; return(out) }
  z <- stats::qnorm(0.975)
  if (k == 1) {
    out$method <- POOL_METHOD[["one"]]; out$pooled <- y; out$se <- se; out$lo <- y - z * se; out$hi <- y + z * se; out$mde80 <- smallest_effect(se)
    out$p <- 2 * stats::pnorm(-abs(y / se))
    return(out)
  }
  ce <- metafor::rma(yi = y, sei = se, method = "EE")
  out$ce_pooled <- as.numeric(ce$b); out$ce_se <- ce$se; out$ce_lo <- ce$ci.lb; out$ce_hi <- ce$ci.ub; out$q_p <- ce$QEp
  re <- tryCatch(metafor::rma(yi = y, sei = se, method = "REML", test = "adhoc"), error = function(e) conditionMessage(e))
  if (inherits(re, "rma")) {
    out$i2 <- re$I2; out$tau2 <- re$tau2
    out$re_pooled <- as.numeric(re$b); out$re_se <- re$se; out$re_lo <- re$ci.lb; out$re_hi <- re$ci.ub
    if (k >= MIN_K_RANDOM) { pr <- stats::predict(re); out$pi_lo <- pr$pi.lb; out$pi_hi <- pr$pi.ub }
  } else out$pool_note <- paste("random-effects fit failed:", re)
  if (k >= MIN_K_RANDOM) {
    out$method <- POOL_METHOD[["random"]]
    out[c("pooled", "se", "lo", "hi")] <- out[c("re_pooled", "re_se", "re_lo", "re_hi")]
  } else {
    out$method <- POOL_METHOD[["two"]]
    out[c("pooled", "se", "lo", "hi")] <- out[c("ce_pooled", "ce_se", "ce_lo", "ce_hi")]
  }
  out$mde80 <- smallest_effect(out$se, if (k >= MIN_K_RANDOM) k - 1 else Inf)
  # two-sided, from the same distribution as the interval
  out$p <- 2 * stats::pt(-abs(out$pooled / out$se), if (k >= MIN_K_RANDOM) k - 1 else Inf)
  out
}
# the same for a data frame with site, estimate and se, naming the sites it pooled
pool_sites <- function(d) {
  d <- d[is.finite(d$estimate) & is.finite(d$se) & d$se > 0, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  dplyr::bind_cols(pool_effects(d$estimate, d$se),
                   tibble::tibble(sites = paste(d$site, collapse = ";"), site_estimates = paste(signif(d$estimate, 4), collapse = ";")))
}
# Holm's correction for the primary markers of the lead injury result: the two pooled p
# values share one 5% error rate. PRIMARY_MARKERS is fixed by the analysis plan, so a marker
# that could not be estimated still counts (n = 2) and never loosens the other's test.
PRIMARY_MARKERS <- c("platelets", "creatinine")
holm_primary <- function(marker, p, primary = PRIMARY_MARKERS) {
  out <- rep(NA_real_, length(p)); i <- which(marker %in% primary)
  if (anyDuplicated(marker[i])) stop("holm_primary: one row per primary marker")
  out[i] <- stats::p.adjust(p[i], "holm", n = length(primary))
  out
}
# How a set of pooled rows was pooled, for a figure's caption
pool_caption <- function(k) {
  k <- k[!is.na(k)]
  parts <- c(if (any(k >= MIN_K_RANDOM)) "random effects (REML, Hartung-Knapp)",
             if (any(k == 2)) "with two datasets, the average of those two only (no spread between settings can be estimated)",
             if (any(k == 1)) "with one, its own estimate")
  paste(parts, collapse = "; ")
}
