# =============================================================================
# Surrogate analysis on synthetic sites: do the methods recover a planted truth?
# =============================================================================
# Synthetic only (SURROGATE_PLAN.md, section 4). For each synthetic site (synth_A,
# synth_B, synth_C) and each truth (PFVC, PFVC at 25, alveolar volume, TLC; PBW is never the
# truth: it is the biased surrogate every model tests against), it
# plants the truth on the site's native world PBWPFVC_SURROGATE_REPS times (default 100)
# and fits the primary models of surrogate_analysis.R on every alternative:
#   compliance  primary (given log VT); none and age
#   psv         all minimal support; none and age
#   mortality   ventilated only (age), ventilated vs control (none)
# What the right answer is, when the analysis alternative is the truth:
#   compliance, psv   b1 = 0, b2 = 1
#   mortality         b1 = 0, b2 = -strain effect (death_strain), given log VT
#
# Outputs (<results>/All sites/surrogate/recovery/):
#   surrogate_recovery_reps.csv      every replicate's estimates
#   surrogate_recovery_summary.csv   mean, empirical SD, coverage and rejection rates
#   surrogate_recovery_fig.png       planted against recovered b1 and b2
#   surrogate_recovery_h2h.csv       head-to-head (amendment 1): how often each verdict, by pair
# Settings: PBWPFVC_SURROGATE_REPS (100), PBWPFVC_SURROGATE_WORKERS (4).
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(purrr); library(arrow); library(ggplot2); library(parallel) })
source("utils/config.R")
source(file.path("code", "supplement", "surrogate_common.R"))
source(file.path("code", "supplement", "surrogate_generator.R"))
if (!identical(config$base_site, "synthetic_clif")) stop("surrogate_recovery.R runs on the synthetic sites only.")

REPS <- as.integer(Sys.getenv("PBWPFVC_SURROGATE_REPS", "100"))
WORKERS <- as.integer(Sys.getenv("PBWPFVC_SURROGATE_WORKERS", "4"))
TRUTHS <- c("pfvc", "pfvc_age25", "pva", "ptlc")   # FRC dropped (2026-12-10); never PBW: it is the biased surrogate
SEED <- 20261129L
out_dir <- file.path(config$results_directory, "All sites", "surrogate", "recovery")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

natives <- setNames(lapply(names(SITE_SPECS), function(s) {
  f <- file.path(config$intermediate_directory, paste0(s, "_native"), "analysis_surrogate.parquet")
  if (!file.exists(f)) stop("Missing ", f, "; run code/tools/make_synthetic_sites.R first.")
  as.data.frame(arrow::read_parquet(f))
}), names(SITE_SPECS))

one_rep <- function(job) {
  d <- plant(natives[[job$site]], job$site, job$truth, job$seed)
  d <- d %>% mutate(log_vt = log(tidal_volume_set))
  vent <- d[d$cohort == "vent", ]
  vm <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs))
  vp <- vent %>% filter(!is.na(psv_vt)) %>% mutate(log_psv = log(psv_vt))
  dd <- d %>% mutate(v = as.integer(cohort == "vent"),
                     vt_c = ifelse(v == 1, log_vt - mean(log_vt[v == 1]), 0))
  res <- list()
  for (a in names(SURROGATE_SIZES)) {
    for (adj in c("none", "age")) {
      res[[length(res) + 1]] <- fit_two_size(vm, "log_crs", a, adj, "log_vt + peep_set + zlsf + ns(bmi, 3)") %>% mutate(model = "compliance")
      res[[length(res) + 1]] <- fit_two_size(vp, "log_psv", a, adj, "psv_ps + psv_peep") %>% mutate(model = "psv")
    }
    res[[length(res) + 1]] <- fit_two_size(vent, "deceased", a, "age", "log_vt + zlsf", "binomial") %>% mutate(model = "mortality, ventilated")
    x <- dd %>% mutate(log_alt = log(.data[[a]]))
    fit <- suppressWarnings(stats::glm(deceased ~ v * (log_pbw + log_alt + zlsf) + vt_c, data = x, family = stats::binomial()))
    cf <- stats::coef(fit); V <- stats::vcov(fit); k <- c("v:log_pbw", "v:log_alt")
    res[[length(res) + 1]] <- tibble(outcome = "deceased", alt = a, adjustment = "none", n = stats::nobs(fit),
                                     b1 = cf[[k[1]]], se_b1 = sqrt(V[k[1], k[1]]), b2 = cf[[k[2]]], se_b2 = sqrt(V[k[2], k[2]]),
                                     model = "mortality, vent vs control")
  }
  est <- bind_rows(res) %>% select(model, alt, adjustment, n, b1, se_b1, b2, se_b2) %>%
    mutate(site = job$site, truth = job$truth, rep = job$rep)
  h2h <- bind_rows(lapply(alt_pairs(), function(pr) bind_rows(
    fit_head_to_head(vm, "log_crs", pr[1], pr[2], "none", "log_vt + peep_set + zlsf + ns(bmi, 3)") %>% mutate(model = "compliance"),
    fit_head_to_head(vp, "log_psv", pr[1], pr[2], "none", "psv_ps + psv_peep") %>% mutate(model = "psv")))) %>%
    select(model, alt_i, alt_j, n, b_i, b_j, p_i_adds, p_j_adds, verdict) %>%
    mutate(site = job$site, truth = job$truth, rep = job$rep)
  list(est = est, h2h = h2h)
}

jobs <- list(); i <- 0
for (s in names(SITE_SPECS)) for (t in TRUTHS) for (r in seq_len(REPS)) {
  i <- i + 1; jobs[[i]] <- list(site = s, truth = t, rep = r, seed = SEED + 100000L * match(s, names(SITE_SPECS)) + 1000L * match(t, TRUTHS) + r)
}
t0 <- Sys.time()
if (WORKERS > 1) {
  cl <- parallel::makePSOCKcluster(WORKERS)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1"); suppressPackageStartupMessages({ library(dplyr); library(splines) }); NULL })
  parallel::clusterExport(cl, c("natives", "one_rep", "plant", "SITE_SPECS", "PLANT_DEFAULTS", "SURROGATE_SIZES", "SURROGATE_ADJUSTMENTS",
                                "REFUSED_ADJUSTMENTS", "adjustment_terms", "fit_two_size", "approx_rr", "evalue_with_ci", "evalue_rr",
                                "round10", "z", "IDENTIFIABLE_SD", "size_ok", "fit_head_to_head", "h2h_verdict", "alt_pairs"))
  out <- parallel::parLapplyLB(cl, jobs, one_rep)
} else out <- lapply(jobs, one_rep)
reps <- bind_rows(lapply(out, `[[`, "est")); h2h <- bind_rows(lapply(out, `[[`, "h2h"))
message("recovery: ", length(jobs), " replicates in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
readr::write_csv(reps, file.path(out_dir, "surrogate_recovery_reps.csv"))
# Head-to-head: share of replicates with each verdict, by pair; and, where the pair holds
# the truth, how often the truth is preferred.
h2h_sum <- h2h %>% filter(!is.na(verdict)) %>% group_by(site, truth, model, alt_i, alt_j) %>%
  summarise(reps = n(), i_preferred = mean(verdict == "i preferred"), j_preferred = mean(verdict == "j preferred"),
            both_add = mean(verdict == "both add"), not_separable = mean(verdict == "not separable"),
            not_identifiable = mean(verdict == "not identifiable"),
            mean_b_i = mean(b_i), mean_b_j = mean(b_j), .groups = "drop") %>%
  mutate(truth_in_pair = truth == alt_i | truth == alt_j,
         truth_preferred = dplyr::case_when(truth == alt_i ~ i_preferred, truth == alt_j ~ j_preferred, TRUE ~ NA_real_),
         other_preferred = dplyr::case_when(truth == alt_i ~ j_preferred, truth == alt_j ~ i_preferred, TRUE ~ NA_real_))
readr::write_csv(h2h_sum, file.path(out_dir, "surrogate_recovery_h2h.csv"))

strain <- PLANT_DEFAULTS$death_strain
expected <- function(model, alt, truth) {
  mech <- model %in% c("compliance", "psv")
  if (alt == truth) return(if (mech) c(0, 1) else c(0, -strain))
  c(NA_real_, NA_real_)
}
summ <- reps %>% filter(!is.na(b2)) %>% group_by(site, truth, model, adjustment, alt) %>%
  summarise(reps = n(), mean_b1 = mean(b1), sd_b1 = sd(b1), mean_se_b1 = mean(se_b1),
            mean_b2 = mean(b2), sd_b2 = sd(b2), mean_se_b2 = mean(se_b2),
            reject_b1_zero = mean(abs(b1 / se_b1) > 1.96), reject_b2_zero = mean(abs(b2 / se_b2) > 1.96),
            b1s = list(b1), se1 = list(se_b1), b2s = list(b2), se2 = list(se_b2), .groups = "drop") %>%
  rowwise() %>% mutate(
    exp_b1 = expected(model, alt, truth)[1], exp_b2 = expected(model, alt, truth)[2],
    cover_b1 = if (is.na(exp_b1)) NA_real_ else mean(abs(unlist(b1s) - exp_b1) <= 1.96 * unlist(se1)),
    cover_b2 = if (is.na(exp_b2)) NA_real_ else mean(abs(unlist(b2s) - exp_b2) <= 1.96 * unlist(se2)),
    bias_b2 = if (is.na(exp_b2)) NA_real_ else mean_b2 - exp_b2) %>%
  ungroup() %>% select(-b1s, -se1, -b2s, -se2)
readr::write_csv(summ, file.path(out_dir, "surrogate_recovery_summary.csv"))

lab <- c(pbw = "PBW", SURROGATE_SIZES)
p <- summ %>% filter(adjustment %in% c("none", "age")) %>%
  mutate(truth = factor(lab[truth], levels = lab), alt = factor(lab[alt], levels = lab)) %>%
  ggplot(aes(x = alt, y = mean_b2, ymin = mean_b2 - 1.96 * sd_b2, ymax = mean_b2 + 1.96 * sd_b2, colour = site, shape = adjustment)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_pointrange(position = position_dodge(width = 0.7), size = 0.2) +
  facet_grid(model ~ truth, scales = "free_y", labeller = labeller(truth = function(x) paste("truth:", x))) +
  labs(x = "analysis alternative", y = "b2 (mean +/- 1.96 empirical SD over replicates)",
       title = "Recovery: the coefficient on log alternative, by planted truth",
       subtitle = "PBW is the biased surrogate in every world. Mechanics: b2 = 1 on the true size (and b1 = 0). Mortality: b2 = -1.5 on the true size") +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
ggsave(file.path(out_dir, "surrogate_recovery_fig.png"), p, width = 14, height = 8, dpi = 150)
message("recovery: done -> ", out_dir)
