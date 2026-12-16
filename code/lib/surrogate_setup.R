# =============================================================================
# Shared set-up for the size, outcome and mechanics scripts (02, 04, 05)
# =============================================================================
# Reads this site's analysis_surrogate.parquet (cohort/extract_surrogate.R), builds
# the ventilated and no-support control samples, and defines the masked writer and
# the model grid. The caller sets SCRIPT (its name, for messages) first.
# Every model has the PI's two-term form,  Y = b1 log PBW + b2 log alt + covariates,
# and gamma = -b2 is the association of the error lambda = log(PBW/alt) with Y at a
# fixed PBW. The sizes are PFVC alone unless PBWPFVC_SIZES turns others on.
# =============================================================================

if (!exists("SCRIPT")) SCRIPT <- "size analysis"
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(arrow) })
source("utils/config.R")
source(file.path("code", "lib", "surrogate_common.R"))

site <- config$site_name
out_dir <- final_dir_for("surrogate")
src <- file.path(config$intermediate_site, "analysis_surrogate.parquet")
if (!file.exists(src)) stop("Missing ", src, "; run code/01_build_cohorts.R first.")
raw <- arrow::read_parquet(src)
d_all <- add_severity(valid_cohort(prepare_surrogate(raw)))
vent <- d_all %>% filter(cohort == "vent") %>% mutate(log_vt = log(tidal_volume_set))
ctrl <- d_all %>% filter(cohort == "control")
message(SCRIPT, " [", site, "]: ", nrow(vent), " ventilated, ", nrow(ctrl), " controls with PBW and PFVC defined (of ",
        sum(raw$cohort == "vent"), " and ", sum(raw$cohort == "control"), ")")

# Every file written here is ready to leave the site: the shared masking rule
# (lib/masking.R) masks small counts and refuses any table that still holds one.
min_cell <- site_min_cell(config)
write_out <- function(x, name, group_estimates = character())
  write_masked_csv(x, file.path(out_dir, paste0("surrogate_", name, "_", site, ".csv")), min_cell, group_estimates)
save_fig <- function(p, name, w = 10, h = 6) ggsave(file.path(out_dir, paste0("surrogate_", name, "_", site, ".png")), p, width = w, height = h, dpi = 150)
alts <- names(SURROGATE_SIZES)
missing_sizes <- setdiff(alts, names(raw))
if (length(setdiff(missing_sizes, SENSITIVITY_SIZES)))
  stop("analysis_surrogate.parquet lacks ", paste(setdiff(missing_sizes, SENSITIVITY_SIZES), collapse = ", "), "; rebuild the cohorts (01_build_cohorts.R)")
if (length(missing_sizes)) {
  message(SCRIPT, ": the sensitivity size(s) ", paste(missing_sizes, collapse = ", "),
          " are not in analysis_surrogate.parquet; skipped. Rebuild the cohorts (01_build_cohorts.R) for them.")
  alts <- setdiff(alts, missing_sizes)
}
# A size turned on whose column is empty was built without the GLI functions it needs
# (VA and TLC need the GitHub build of rspiro; cohort/derive_variables.R).
empty_sizes <- alts[vapply(alts, function(a) all(is.na(raw[[a]])), logical(1))]
if (length(empty_sizes))
  stop(SCRIPT, ": the size(s) ", paste(empty_sizes, collapse = ", "), " are empty in analysis_surrogate.parquet. ",
       "They need the GitHub build of rspiro (thlytras/rspiro); install it and rebuild the cohorts, or drop them from PBWPFVC_SIZES.")
adjs <- names(SURROGATE_ADJUSTMENTS)
size_label <- function(x) dplyr::recode(x, pbw = "PBW", !!!SURROGATE_SIZES)
grid_fit <- function(data, outcome, base, family = "gaussian", expect_b2 = NA_real_, adj_set = adjs, label = NA_character_)
  purrr::map_dfr(alts, function(a) purrr::map_dfr(adj_set, function(j)
    fit_two_size(data, outcome, a, j, base, family, expect_b2))) %>% mutate(model = label, .before = 1)


forest <- function(tab, title, ref_b2 = NA_real_, ref_b1 = 0) {
  tab %>% filter(!is.na(b1)) %>%
    select(model, alt, adjustment, b1, se_b1, b2, se_b2, lambda_resid_sd) %>%
    pivot_longer(c(b1, b2), names_to = "term", values_to = "est") %>%
    mutate(se = ifelse(term == "b1", se_b1, se_b2), term = ifelse(term == "b1", "b1 (log PBW)", "b2 (log alternative)"),
           alt = factor(size_label(alt), levels = size_label(alts)), adjustment = factor(adjustment, levels = rev(adjs)),
           identifiable = lambda_resid_sd >= IDENTIFIABLE_SD) %>%
    ggplot(aes(x = est, y = adjustment, xmin = est - 1.96 * se, xmax = est + 1.96 * se, colour = term, alpha = identifiable)) +
    geom_vline(xintercept = 0, colour = "grey50") +
    { if (!is.na(ref_b2)) geom_vline(xintercept = ref_b2, linetype = 2, colour = "grey50") } +
    geom_pointrange(position = position_dodge(width = 0.5), size = 0.25) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    facet_grid(model ~ alt) + labs(x = "coefficient (95% CI)", y = "adjustment", colour = NULL, title = title) +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
}
