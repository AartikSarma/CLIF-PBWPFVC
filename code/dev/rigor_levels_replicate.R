# =============================================================================
# Rigor test 1, replicated: 07 and 08 on many draws of the level worlds (dev only)
# =============================================================================
# For each draw and world of rigor_plant_levels.R: plants the labs, runs the real
# joint_model/panel.R, joint_model/fit.R (its longitudinal submodel alone,
# PBWPFVC_JM_LME_ONLY=1, severity arm) and 07_injury_lag.R, and keeps
#   08 mean gap     lambda's level + 4 x its daily rate, the joint model's "mean gap days
#                   1-7" (the full joint model matches its submodel to 0.1 SE here),
#                   conditional on the day-0 value
#   08 rate         the daily rate alone, from the same fit
#   07 lambda       lag 1, main model, no demographic adjustment (and with age)
#   proposed        day 0 kept as an outcome row and lambda free to have its own level at
#                   day 0; the estimand is the change in lambda's gap after day 0
#                   (4 x the daily rate), so a stable level difference cannot enter it
# All in the direction of injury, per SD of lambda (08, proposed) or per 0.1 (07, % per day).
# Usage: Rscript code/dev/rigor_levels_replicate.R <out.csv> [draws] with the base
#        cohort's PBWPFVC_SITE_NAME. RIGOR_CORES draws at once. Synthetic data only.
# =============================================================================
suppressPackageStartupMessages({ library(parallel) })
args <- commandArgs(trailingOnly = TRUE); out <- args[1]; R <- as.integer(if (length(args) > 1) args[2] else 12)
WORLDS <- c("lv_null", "lv_level", "lv_recover", "lv_strain")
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
          PBWPFVC_JM_ARMS = "severity", PBWPFVC_JM_MODIFIER = "twoterm_pfvc")
  run("code/joint_model/panel.R", env = jm)
  run("code/joint_model/fit.R", env = c(jm, PBWPFVC_JM_MARKERS = "platelets"))
  run("code/joint_model/fit.R", env = c(jm, PBWPFVC_JM_MARKERS = "creatinine", PBWPFVC_JM_RRT_EVENT = "1"))
  run("code/07_injury_lag.R", env = c(PBWPFVC_SITE_NAME = site, PBWPFVC_INJURY_MARKERS = "platelets,creatinine", PBWPFVC_WORKERS = "1"))
  Sys.setenv(PBWPFVC_SITE_NAME = site); suppressMessages(source("utils/config.R", local = globalenv())); Sys.setenv(PBWPFVC_SITE_NAME = base)
  cfg <- get("config", globalenv()); res <- list()
  inj <- list.files(file.path(cfg$final_root, "injury"), pattern = "^jm_estimates_.*lmeonly.*csv$", full.names = TRUE)
  est <- bind_rows(lapply(inj, read_csv, show_col_types = FALSE, col_types = cols(.default = col_guess(), n_deaths = "c", n_rrt = "c", n_extubations = "c")))
  SG <- c(platelets = -1, creatinine = 1)
  long <- read_parquet(file.path(cfg$output_dir, "jm_long_7d.parquet")); surv <- read_parquet(file.path(cfg$output_dir, "jm_surv_7d.parquet"))
  for (m in names(SG)) {
    x <- est[est$marker == m & est$adjustment == "severity", ]
    lv <- x[x$term == "ldisc_sd", ]; rt <- x[x$term %in% c("ldisc_sd:vent_day", "vent_day:ldisc_sd"), ]
    res[[length(res) + 1]] <- data.frame(marker = m, quantity = c("08 mean gap", "08 rate x 4"),
      est = SG[[m]] * c(lv$estimate + 4 * rt$estimate, 4 * rt$estimate), se = c(NA, 4 * rt$sd))
    d <- long %>% transmute(hospitalization_id, day = period, y = log(.data[[m]])) %>% filter(is.finite(y), day >= 0, day <= 7) %>%
      inner_join(surv %>% select(hospitalization_id, ldisc_sd, log_pbw, np_sofa, sf_0, rrt_day), by = "hospitalization_id") %>%
      filter(m != "creatinine" | is.na(rrt_day) | day < rrt_day, is.finite(np_sofa), is.finite(sf_0))
    f <- lme(y ~ ns(day, 3) + ldisc_sd + ldisc_sd:day + log_pbw + log_pbw:day + np_sofa + log(sf_0), random = list(hospitalization_id = pdDiag(~day)),
             data = d, control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))
    tt <- summary(f)$tTable; b <- tt[grep("^(ldisc_sd:day|day:ldisc_sd)$", rownames(tt)), ]
    res[[length(res) + 1]] <- data.frame(marker = m, quantity = "proposed change from day 0", est = SG[[m]] * 4 * b[["Value"]], se = 4 * b[["Std.Error"]])
  }
  lag <- read_csv(file.path(cfg$final_root, "surrogate", paste0("injury_lag_", site, ".csv")), show_col_types = FALSE) %>%
    filter(alt == "pfvc", lag == 1, model == "main", term == "lambda", adjustment %in% c("none", "age"))
  res[[length(res) + 1]] <- data.frame(marker = lag$marker, quantity = paste0("07 lambda, adj ", lag$adjustment), est = lag$est, se = lag$se)
  # this replicate's own folders
  unlink(c(cfg$intermediate_site, cfg$final_root, file.path(cfg$output_directory, site)), recursive = TRUE)
  cbind(world = w, draw = G$draw[k], bind_rows(res))
}
cl <- makePSOCKcluster(as.integer(Sys.getenv("RIGOR_CORES", "4"))); on.exit(stopCluster(cl))
r <- parLapplyLB(cl, seq_len(nrow(G)), function(k, one, G, base) tryCatch(one(k, G, base), error = function(e) data.frame(world = G$world[k], draw = G$draw[k], marker = conditionMessage(e))),
                 one = one, G = G, base = base, chunk.size = 1)
r <- dplyr::bind_rows(r); write.csv(r, out, row.names = FALSE)
