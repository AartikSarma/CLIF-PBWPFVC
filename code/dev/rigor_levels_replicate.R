# =============================================================================
# Rigor test 1, replicated: does the joint model read a difference that was already
# there as injury? (dev only)
# =============================================================================
# Each draw plants the worlds of rigor_plant_levels.R as synthetic sites and runs the
# pipeline's own joint_model/panel.R and fit.R on them, without the survival part
# (PBWPFVC_JM_LME_ONLY=1), in two forms:
#   outcome   day 0 is the trajectory's first row; the estimate is the change in the
#             lung-size gap since day 0 (the default since December 22, 2026)
#   free      the day-0 value is a covariate (the earlier default)
# Estimate: the mean gap over days 1 to 7 per SD of lambda, toward injury, in the severity
# and severity + age arms. day0 is the gap at day 0 (outcome form only).
# Usage: Rscript code/dev/rigor_levels_replicate.R <out.csv> [draws] with the base
#        cohort's PBWPFVC_SITE_NAME. RIGOR_CORES draws at once. Synthetic data only.
# =============================================================================
suppressPackageStartupMessages({ library(parallel) })
args <- commandArgs(trailingOnly = TRUE); out <- args[1]; R <- as.integer(if (length(args) > 1) args[2] else 12)
WORLDS <- c("lv_null", "lv_level", "lv_recover", "lv_strain", "lv_acute")
G <- expand.grid(world = WORLDS, draw = seq_len(R) + 1L, stringsAsFactors = FALSE)
base <- Sys.getenv("PBWPFVC_SITE_NAME"); if (!grepl("synth", base)) stop("synthetic sites only")
one <- function(k, G, base) {
  suppressPackageStartupMessages({ library(dplyr); library(arrow); library(readr); library(nlme); library(splines) })
  w <- G$world[k]; tag <- paste0("_r", (k - 1) %% as.integer(Sys.getenv("RIGOR_CORES", "4")) + 1, "_", Sys.getpid())
  site <- paste0(base, "_", w, tag); rs <- file.path(R.home("bin"), "Rscript")
  run <- function(script, a = character(), env) {
    old <- Sys.getenv(names(env), unset = NA, names = TRUE); do.call(Sys.setenv, as.list(env))
    st <- system2(rs, c(script, a), stdout = FALSE, stderr = FALSE)
    for (n in names(old)) if (is.na(old[[n]])) Sys.unsetenv(n) else do.call(Sys.setenv, as.list(old[n]))
    if (st != 0) stop(script, " failed: ", site)
  }
  run("code/dev/rigor_plant_levels.R", G$draw[k], c(PBWPFVC_SITE_NAME = base, RIGOR_TAG = tag, RIGOR_WORLDS = w))
  jm <- c(PBWPFVC_SITE_NAME = site, PBWPFVC_JM_CLOCK = "index", PBWPFVC_JM_GRID = "daily", PBWPFVC_JM_HORIZON = "7",
          PBWPFVC_JM_REPLACE_TABLES = "1", PBWPFVC_JM_FRESH = "1", PBWPFVC_JM_LME_ONLY = "1", PBWPFVC_JM_PAR = "1",
          PBWPFVC_JM_ARMS = "severity,severity_age", PBWPFVC_JM_MODIFIER = "twoterm_pfvc")
  run("code/joint_model/panel.R", env = jm)
  for (form in c("outcome", "free")) {
    run("code/joint_model/fit.R", env = c(jm, PBWPFVC_JM_BASELINE = form, PBWPFVC_JM_MARKERS = "platelets"))
    run("code/joint_model/fit.R", env = c(jm, PBWPFVC_JM_BASELINE = form, PBWPFVC_JM_MARKERS = "creatinine", PBWPFVC_JM_RRT_EVENT = "1"))
  }
  Sys.setenv(PBWPFVC_SITE_NAME = site); suppressMessages(source("utils/config.R", local = globalenv())); Sys.setenv(PBWPFVC_SITE_NAME = base)
  cfg <- get("config", globalenv())
  inj <- list.files(file.path(cfg$final_root, "injury"), pattern = "^jm_estimates_.*lmeonly.*csv$", full.names = TRUE)
  est <- bind_rows(lapply(inj, read_csv, show_col_types = FALSE, col_types = cols(.default = col_guess(), n_deaths = "c", n_rrt = "c", n_extubations = "c")))
  SG <- c(platelets = -1, creatinine = 1)
  # the injury summary over days 1 to 7 (mean day 4), toward injury, per SD of lambda.
  # The free form's level and rate are correlated and their covariance is not written, so
  # its summary has no standard error here.
  res <- est %>% filter(term %in% c("ldisc_sd", "ldisc_sd:vent_day", "vent_day:ldisc_sd")) %>%
    group_by(marker, adjustment, baseline_form) %>%
    summarise(level = estimate[term == "ldisc_sd"], rate = estimate[term != "ldisc_sd"], sd_level = sd[term == "ldisc_sd"],
              sd_rate = sd[term != "ldisc_sd"], .groups = "drop") %>%
    mutate(s = SG[marker], est = s * (4 * rate + if_else(baseline_form == "outcome", 0, level)),
           se = if_else(baseline_form == "outcome", 4 * sd_rate, NA_real_),
           day0 = if_else(baseline_form == "outcome", s * level, NA_real_)) %>%
    select(marker, adjustment, baseline_form, est, se, day0)
  # this replicate's own folders
  unlink(c(cfg$intermediate_site, cfg$final_root, file.path(cfg$output_directory, site)), recursive = TRUE)
  cbind(world = w, draw = G$draw[k], res)
}
cl <- makePSOCKcluster(as.integer(Sys.getenv("RIGOR_CORES", "4"))); on.exit(stopCluster(cl))
r <- parLapplyLB(cl, seq_len(nrow(G)), function(k, one, G, base) tryCatch(one(k, G, base), error = function(e) data.frame(world = G$world[k], draw = G$draw[k], marker = conditionMessage(e))),
                 one = one, G = G, base = base, chunk.size = 1)
r <- dplyr::bind_rows(r); write.csv(r, out, row.names = FALSE)
