# =============================================================================
# Pool the surrogate analysis across sites (aggregates only)
# =============================================================================
# Reads each site's <site folder>/surrogate/surrogate_{compliance, psv, mortality}_<site>.csv
# (masked for export: counts under the cell size are "<10", which pooling never needs)
# (coefficients and their covariance; never patient rows) and pools b1, b2 and
# gamma = -b2 for every model, alternative and adjustment:
#   three or more     random effects: REML, Hartung-Knapp interval never narrower than the
#                     unmodified one (primary), the 95% prediction interval, and the common
#                     effect as the sensitivity
#   two               the average of those two datasets (the spread between settings cannot
#                     be estimated from two); lib/pool_effects.R holds the one rule
#   leave one out     the random-effects estimate without each dataset, from three up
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

source(file.path("code", "lib", "pool_effects.R"))
# `pooled`, `lo` and `hi` are the primary estimate (random effects from three datasets up;
# lib/pool_effects.R); ce_* and re_* are both models at every k
pool_one <- function(y, se, s) {
  k <- length(y)
  loo <- if (k >= 3) purrr::map_dfr(seq_len(k), function(i) tibble(dropped = s[i], est = pool_effects(y[-i], se[-i])$re_pooled)) else
    tibble(dropped = character(), est = numeric())
  pool_effects(y, se) %>%
    mutate(loo_min = if (nrow(loo)) min(loo$est) else NA_real_, loo_max = if (nrow(loo)) max(loo$est) else NA_real_,
           loo_detail = if (nrow(loo)) paste(sprintf("%s:%.3f", loo$dropped, loo$est), collapse = "; ") else NA_character_)
}
pooled <- est %>% group_by(channel, model, outcome, alt, adjustment) %>% filter(n() >= 2) %>%
  group_modify(function(g, key) bind_rows(
    pool_one(g$b1, g$se_b1, g$site) %>% mutate(term = "b1 (log PBW)"),
    pool_one(g$b2, g$se_b2, g$site) %>% mutate(term = "b2 (log alternative)"),
    pool_one(-g$b2, g$se_b2, g$site) %>% mutate(term = "gamma (lambda at fixed PBW)"))) %>%
  ungroup() %>% mutate(sites = paste(sites, collapse = ","), .before = 1)
readr::write_csv(pooled, file.path(out_dir, paste0("surrogate_pooled_", label, ".csv")))

# per-site and pooled forest for the primary readings
prim <- c("primary (given log VT)", "all minimal support")   # the vent vs control death model was dropped (2026-12-12)
fp <- bind_rows(
  est %>% filter(model %in% prim, adjustment %in% c("none", "age")) %>%
    transmute(channel, model, alt, adjustment, who = site, b2, lo = b2 - 1.96 * se_b2, hi = b2 + 1.96 * se_b2),
  pooled %>% filter(model %in% prim, adjustment %in% c("none", "age"), term == "b2 (log alternative)") %>%
    transmute(channel, model, alt, adjustment, who = "pooled", b2 = pooled, lo, hi)) %>%
  mutate(who = factor(who, levels = rev(c(sites, "pooled"))),
         alt = factor(alt, levels = c("pfvc", "pfvc_age25", "pva", "ptlc", "pfvc_gl", "pfvc_gl_age25")))
p <- ggplot(fp, aes(x = b2, y = who, xmin = lo, xmax = hi, colour = adjustment)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.5), size = 0.25) +
  facet_grid(model ~ alt, scales = "free_x") +
  labs(x = "b2, the coefficient on log alternative (95% CI); gamma = -b2 is the association of PBW's error at a fixed PBW",
       y = NULL, title = paste0("Per site and pooled: ", label), caption = paste0("pooled: ", pool_caption(pooled$k))) + theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, paste0("surrogate_pooled_forest_", label, ".png")), p, width = 14, height = 7, dpi = 150)
message("surrogate_pool: ", nrow(pooled), " pooled rows from ", paste(sites, collapse = ", "), " -> ", out_dir)
