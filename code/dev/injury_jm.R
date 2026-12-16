# =============================================================================
# Injury surrogate: the joint models' two-term size terms as b1 (log PBW) and b2 (log alt)
# =============================================================================
# Plan: INJURY_SURROGATE_PLAN.md, section 3B. Run joint_model/fit.R first with
# PBWPFVC_JM_MODIFIER=twoterm_<candidate> (pfvc, pfvc25, va, tlc; races pooled;
# creatinine with PBWPFVC_JM_RRT_EVENT=1 so renal replacement is a third cause). Those
# fits carry standardised log PBW (lpbw_sd) and the candidate's standardised lambda
# (log PBW / candidate), each with its divergence (x vent_day), beside death and
# extubation (escalation in a control) as cause-specific hazards.
#
# This script reads the fits' posterior draws and returns, per log unit,
#   divergence (the slope):  b2 = -c_lambda / sd_lambda,  b1 = c_pbw / sd_pbw + c_lambda / sd_lambda
#   level:                   the same for the level terms
# with posterior means, 95% credible intervals, the posterior probability that b2 is in
# the direction of injury, and the split R-hat of b2. The joint models hold VT/PBW as a
# level term only, so under strain on the candidate the divergence reads b2 = -beta and
# b1 = beta times the site's dosing slope (INJURY_SURROGATE_PLAN.md, section 1).
#
# Output: final/surrogate/injury_jm_<site>.csv (aggregates; masked when written).
# =============================================================================

# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr) })
source("utils/config.R")
source(here::here("code", "lib", "biotrauma_grid.R"))       # TWOTERM_FORMS
source(here::here("code", "lib", "surrogate_common.R"))
site <- config$site_name
out_dir <- final_dir_for("surrogate")
injury_dir <- final_dir_for("injury")
SIGN <- c(platelets = -1, creatinine = 1, any_pressor = 1, osi = 1, sf = -1, dp = 1)
scale_files <- list.files(injury_dir, pattern = paste0("^jm_scale_.*_", site, "\\.csv$"), full.names = TRUE)
if (!length(scale_files)) stop("no jm_scale table in ", injury_dir, ": run joint_model/fit.R first")
scale <- read_csv(scale_files[1], show_col_types = FALSE)
sd_of <- c(ldisc_sd = scale$sd_ldisc, ldisc25_sd = scale$sd_ldisc25, ldisc_va_sd = scale$sd_ldisc_va,
           ldisc_tlc_sd = scale$sd_ldisc_tlc)
if (is.null(scale$sd_log_pbw)) stop("jm_scale predates the two-term forms: rerun joint_model/fit.R")

split_rhat <- function(chains) {
  halves <- unlist(lapply(chains, function(x) { n <- length(x) %/% 2; list(x[1:n], x[(n + 1):(2 * n)]) }), recursive = FALSE)
  n <- length(halves[[1]]); m <- length(halves)
  means <- vapply(halves, mean, 0); vars <- vapply(halves, var, 0)
  B <- n * var(means); W <- mean(vars); sqrt(((n - 1) / n * W + B / n) / W)
}
files <- list.files(config$output_dir, pattern = "^jm_fit_.*_twoterm_[a-z0-9]+.*\\.rds$", full.names = TRUE)
if (!length(files)) stop("no two-term joint-model fits in ", config$output_dir)
rows <- map_dfr(files, function(f) {
  b <- readRDS(f)
  form <- regmatches(basename(f), regexpr("twoterm_[a-z0-9]+", basename(f)))
  lam <- TWOTERM_FORMS[[form]]
  parts <- strsplit(sub("^jm_fit_", "", basename(f)), "_main_")[[1]]
  marker <- parts[1]; adj <- sub("_.*", "", parts[2])
  # the draws carry the longitudinal fixed-effect names (nlme and GLMMadaptive submodels alike)
  chains <- lapply(b$jm$mcmc$betas1, as.matrix); nm <- colnames(chains[[1]])
  col <- function(term) { w <- which(sorted_term(nm) == sorted_term(term)); if (length(w) == 1) w else NA_integer_ }
  out <- list()
  for (part in c("divergence", "level")) {
    kp <- col(if (part == "divergence") "lpbw_sd:vent_day" else "lpbw_sd")
    kl <- col(if (part == "divergence") paste0(lam, ":vent_day") else lam)
    if (is.na(kp) || is.na(kl)) next
    b2c <- lapply(chains, function(x) -x[, kl] / sd_of[[lam]])
    b1c <- lapply(chains, function(x) x[, kp] / scale$sd_log_pbw + x[, kl] / sd_of[[lam]])
    d2 <- unlist(b2c); d1 <- unlist(b1c); s <- SIGN[[marker]] %||% NA_real_   # draws (not b1/b2: tibble() would see its own columns)
    out[[part]] <- tibble(marker = marker, adjustment = adj, form = form, candidate = lam, part = part,
                          rrt_cause = grepl("_rrtcause", basename(f)),
                          b1 = mean(d1), b1_lo = unname(quantile(d1, 0.025)), b1_hi = unname(quantile(d1, 0.975)),
                          b2 = mean(d2), b2_lo = unname(quantile(d2, 0.025)), b2_hi = unname(quantile(d2, 0.975)),
                          p_b2_injury = mean(-s * d2 > 0), rhat_b2 = split_rhat(b2c), rhat_b1 = split_rhat(b1c),
                          draws = length(d2), n_patients = b$counts$n_patients, n_deaths = b$counts$n_deaths,
                          n_extubations = b$counts$n_extubations, n_rrt = b$counts$n_rrt)
  }
  bind_rows(out)
})
rows <- rows %>% mutate(site = site, .before = 1)
rows <- assert_export_safe(mask_export(rows), what = "injury_jm")
write_csv(rows, file.path(out_dir, paste0("injury_jm_", site, ".csv")))
message("injury_jm [", site, "]: ", nrow(rows), " rows from ", length(files), " fits -> ", out_dir)
