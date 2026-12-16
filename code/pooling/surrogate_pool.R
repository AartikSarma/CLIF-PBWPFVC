# =============================================================================
# Pool the surrogate analysis across sites (aggregates only)
# =============================================================================
# Reads each site's <site folder>/surrogate/surrogate_{compliance, psv, mortality, headtohead}_<site>.csv
# (masked for export: counts under the cell size are "<10", which pooling never needs)
# (coefficients and their covariance; never patient rows) and pools b1, b2 and
# gamma = -b2 for every model, alternative and adjustment:
#   common effect     inverse variance (primary; with three sites tau^2 is barely estimable)
#   random effects    REML with the Hartung-Knapp adjustment (sensitivity)
#   leave one out     the common-effect estimate without each site
# with Q and I^2 as descriptions only.
#
# Usage: uvr run code/pooling/run_pooling.R runs this with the other pooling steps. Alone:
#        PBWPFVC_RESULTS_ROOT=<root> uvr run code/pooling/surrogate_pool.R
# Sites: every folder under the root, except All sites/, whose surrogate/ holds the
# compliance, psv and mortality tables (lib/pooling_sites.R); the skipped folders are
# named with the reason. PBWPFVC_POOL_SITES=synth_A,synth_B,synth_C overrides the list,
# and PBWPFVC_POOL_LABEL (default all) names the output: <root>/All sites/surrogate/<label>/.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr); library(ggplot2); library(metafor) })
source(file.path("code", "lib", "pooling_sites.R"))
root <- pooling_results_root()
found <- pooling_report_sites(pooling_sites(root, "surrogate_pool", pooling_env_list("PBWPFVC_POOL_SITES")), "surrogate_pool")
sites <- found$folder
file_site <- setNames(found$site, found$folder)   # the site name in each folder's file names
label <- Sys.getenv("PBWPFVC_POOL_LABEL", "all")
if (length(sites) < 2) {
  message("surrogate_pool: nothing to pool with ", length(sites), " site(s); it needs two. No pooled tables written.")
  quit(save = "no", status = 0)
}
out_dir <- file.path(root, "All sites", "surrogate", label); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_block <- function(block) purrr::map_dfr(sites, function(s) {
  f <- file.path(root, s, "surrogate", paste0("surrogate_", block, "_", file_site[[s]], ".csv"))
  if (!file.exists(f)) stop("missing ", f)
  readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(n = "c", n_events = "c")) %>% mutate(site = s, channel = block)
})
est <- bind_rows(read_block("compliance"), read_block("psv"), read_block("mortality")) %>%
  filter(!is.na(b1), !is.na(se_b1), !is.na(b2), !is.na(se_b2))

pool_one <- function(y, se, s) {
  k <- length(y)
  fe <- metafor::rma(yi = y, sei = se, method = "EE")
  rf <- tryCatch(metafor::rma(yi = y, sei = se, method = "REML", test = "knha"), error = function(e) NULL)
  loo <- if (k >= 3) purrr::map_dfr(seq_len(k), function(i) {
    f <- metafor::rma(yi = y[-i], sei = se[-i], method = "EE"); tibble(dropped = s[i], est = as.numeric(f$b))
  }) else tibble(dropped = character(), est = numeric())
  tibble(k = k, ce = as.numeric(fe$b), ce_se = fe$se, ce_lo = fe$ci.lb, ce_hi = fe$ci.ub, Q = fe$QE, Q_p = fe$QEp,
         I2 = if (!is.null(rf)) rf$I2 else NA_real_, tau2 = if (!is.null(rf)) rf$tau2 else NA_real_,
         re = if (!is.null(rf)) as.numeric(rf$b) else NA_real_, re_lo = if (!is.null(rf)) rf$ci.lb else NA_real_,
         re_hi = if (!is.null(rf)) rf$ci.ub else NA_real_,
         loo_min = if (nrow(loo)) min(loo$est) else NA_real_, loo_max = if (nrow(loo)) max(loo$est) else NA_real_,
         loo_detail = if (nrow(loo)) paste(sprintf("%s:%.3f", loo$dropped, loo$est), collapse = "; ") else NA_character_)
}
pooled <- est %>% group_by(channel, model, outcome, alt, adjustment) %>% filter(n() >= 2) %>%
  group_modify(function(g, key) bind_rows(
    pool_one(g$b1, g$se_b1, g$site) %>% mutate(term = "b1 (log PBW)"),
    pool_one(g$b2, g$se_b2, g$site) %>% mutate(term = "b2 (log alternative)"),
    pool_one(-g$b2, g$se_b2, g$site) %>% mutate(term = "gamma (lambda at fixed PBW)"))) %>%
  ungroup() %>% mutate(sites = paste(sites, collapse = ","), .before = 1)
readr::write_csv(pooled, file.path(out_dir, paste0("surrogate_pooled_", label, ".csv")))

# head-to-head between alternatives (amendment 1): pool each term of the pair model
# (common effect) and read the verdict from the pooled Wald tests
source(file.path("code", "lib", "surrogate_common.R"))
h2h <- purrr::map_dfr(sites, function(s) {
  f <- file.path(root, s, "surrogate", paste0("surrogate_headtohead_", file_site[[s]], ".csv"))
  if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(n = "c")) %>% mutate(site = s) else NULL
})
if (nrow(h2h)) {
  ph <- h2h %>% filter(!is.na(b_i), !is.na(b_j)) %>% group_by(model, alt_i, alt_j, adjustment) %>% filter(n() >= 2) %>%
    summarise(k = n(),
              b_i = sum(b_i / se_i^2) / sum(1 / se_i^2), se_i = sqrt(1 / sum(1 / se_i^2)),
              b_j = sum(b_j / se_j^2) / sum(1 / se_j^2), se_j = sqrt(1 / sum(1 / se_j^2)),
              site_verdicts = paste(sprintf("%s:%s", site, verdict), collapse = "; "),
              delta_aic_sum = sum(aic_i - aic_j), pair_resid_sd = mean(pair_resid_sd), .groups = "drop") %>%
    mutate(p_i_adds = 2 * stats::pnorm(-abs(b_i / se_i)), p_j_adds = 2 * stats::pnorm(-abs(b_j / se_j)),
           verdict = ifelse(pair_resid_sd < IDENTIFIABLE_SD, "not identifiable", h2h_verdict(p_i_adds, p_j_adds)),
           sites = paste(sites, collapse = ","))
  readr::write_csv(ph, file.path(out_dir, paste0("surrogate_pooled_h2h_", label, ".csv")))
}

# per-site and pooled forest for the primary readings
prim <- c("primary (given log VT)", "all minimal support")   # the vent vs control death model was dropped (2026-12-12)
fp <- bind_rows(
  est %>% filter(model %in% prim, adjustment %in% c("none", "age")) %>%
    transmute(channel, model, alt, adjustment, who = site, b2, lo = b2 - 1.96 * se_b2, hi = b2 + 1.96 * se_b2),
  pooled %>% filter(model %in% prim, adjustment %in% c("none", "age"), term == "b2 (log alternative)") %>%
    transmute(channel, model, alt, adjustment, who = "pooled (common effect)", b2 = ce, lo = ce_lo, hi = ce_hi)) %>%
  mutate(who = factor(who, levels = rev(c(sites, "pooled (common effect)"))),
         alt = factor(alt, levels = c("pfvc", "pfvc_age25", "pva", "ptlc", "pfvc_gl", "pfvc_gl_age25")))
p <- ggplot(fp, aes(x = b2, y = who, xmin = lo, xmax = hi, colour = adjustment)) +
  geom_vline(xintercept = 0, colour = "grey50") + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.5), size = 0.25) +
  facet_grid(model ~ alt, scales = "free_x") +
  labs(x = "b2, the coefficient on log alternative (95% CI). Mechanics: 1 if the alternative is lung size. Mortality: -strain effect",
       y = NULL, title = paste0("Per site and pooled: ", label)) + theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, paste0("surrogate_pooled_forest_", label, ".png")), p, width = 14, height = 7, dpi = 150)
message("surrogate_pool: ", nrow(pooled), " pooled rows from ", paste(sites, collapse = ", "), " -> ", out_dir)
