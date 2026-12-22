# =============================================================================
# Rigor test 5: the before/after design with its day-by-day profile and comparison
# event (09), on planted truths (dev only)
# =============================================================================
# Redraws platelets and creatinine at each patient's own measurement times, in the
# ventilated and in the never-intubated patients who start HFNC or NIV, and refits 09's
# own functions (fit_prepost, fit_prepost_profile, fit_prepost_comparison, fit_profile_comparison; severity arm,
# PBW/PFVC at a fixed PBW). Injury direction, lambda = log(PBW/PFVC) centred, t in days
# from intubation (or from the comparison event):
#   log y = level + own slope x t + B x SIZE(world, period) x t + error
# Worlds, and the true effect of the ventilator through lambda:
#   null          nothing                                                     0
#   strain        B x strain on the ventilator                                B
#   confound      B x lambda before and after, both groups                    0
#   steepen       B x lambda from the event on, in both groups alike (illness) 0
#   steepen_half  the same, but half as steep in the comparison group         0
#   indication    an unmeasured severity (0.05 a day per SD, after intubation) that goes
#                 with smaller breaths (correlation -0.3)                     0
#   strain_ind    strain and that severity together                           B
# Usage: Rscript code/dev/rigor_prepost_sim.R <out.csv> [draws]   (synthetic data only)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(parallel) })
args <- commandArgs(trailingOnly = TRUE); out <- args[1]; R <- as.integer(if (length(args) > 1) args[2] else 200)
CORES <- as.integer(Sys.getenv("RIGOR_CORES", "4"))
setup <- function() {
  suppressPackageStartupMessages({ library(dplyr); library(arrow) })
  source("utils/config.R", local = globalenv())
  for (f in c("biotrauma_grid", "causal_common", "surrogate_common", "injury_common"))
    source(file.path("code", "lib", paste0(f, ".R")), local = globalenv())
  if (!grepl("synth", config$site_name)) stop("synthetic sites only")
  P <- with_lsmall(as.data.frame(load_causal_patients(config))); P <- P[P$vent == 1, ]
  Q <- as.data.frame(with_comparison_event(P, load_comparison_event(config, P)))
  load <- function(d, m, complete) as.data.frame(load_injury_outcome(config, d, m, complete = complete))
  L <- sapply(c("platelets", "creatinine"), function(m) load(Q, m, FALSE), simplify = FALSE)
  for (nm in c("P", "Q", "L")) assign(nm, get(nm), envir = globalenv())
  invisible(NULL)
}
one <- function(k) {
  g <- GRID[k, ]; set.seed(90000 + k); p <- L[[g$marker]]; sg <- if (g$marker == "platelets") -1 else 1
  n <- nrow(Q); i <- match(p$id, Q$id); v <- Q$vent[i]; on <- p$t >= 0; lam <- Q$ldisc[i]
  own <- rnorm(n, 0, .06)
  sev <- -.3 * as.numeric(scale(Q$lv0)) * Q$vent + sqrt(1 - .09) * rnorm(n)
  size <- switch(g$world, null = , indication = 0, strain = , strain_ind = (Q$lv0[i] + lam) * on * v, confound = lam,
                 steepen = lam * on, steepen_half = lam * on * ifelse(v == 1, 1, .5))
  ill <- if (g$world %in% c("indication", "strain_ind")) .05 * sev[i] * on * v else 0
  p$y <- rnorm(n, 0, .45)[i] + sg * (own[i] + g$B * size + ill) * p$t + rnorm(nrow(p), 0, .10)
  pc <- complete_phases(p)                                            # two measurements in a period
  a <- fit_prepost(P, pc[pc$id %in% P$id, ], "twoterm_pfvc", "severity", "gaussian", sg)
  f <- fit_prepost_profile(P, p[p$id %in% P$id, ], "twoterm_pfvc", "severity", "gaussian", sg)
  cc <- fit_prepost_comparison(Q, pc, "twoterm_pfvc", "severity", "gaussian", sg)
  pd <- fit_profile_comparison(Q, p, "twoterm_pfvc", "severity", "gaussian", sg)
  # the profile's own truth under strain: the mean over days 0 to 6 of B x the day's mean
  # time on the ventilator (about 3.5 x B)
  o <- p$phase == "on" & v == 1; t_on <- tapply(p$t[o], floor(p$t[o]), mean)
  m <- f[f$summary != "day", ]
  cbind(g, bind_rows(
    tibble(quantity = c("slope change at intubation", "slope before intubation"), est = a$estimate[c(3, 1)], se = a$se[c(3, 1)], n = a$n_patients[1], scale = c(1, 0)),
    tibble(quantity = "difference in slope changes (against HFNC or NIV)", est = cc$estimate[4], se = cc$se[4], n = cc$n_ventilated[1], scale = 1),
    tibble(quantity = "profile: mean gap days 0-6", est = m$estimate, se = m$se, n = m$n_patients, scale = mean(t_on)),
    tibble(quantity = "profile: difference in mean gaps", est = pd$estimate[3], se = pd$se[3], n = pd$n_ventilated[3], scale = mean(t_on)),
    tibble(quantity = "profile: test of the days before", est = NA_real_, se = NA_real_, n = m$n_patients, scale = 0, p = m$p_pretrend)), row.names = NULL)
}
GRID <- expand.grid(draw = seq_len(R), marker = c("platelets", "creatinine"),
                    world = c("null", "strain", "confound", "steepen", "steepen_half", "indication", "strain_ind"), B = c(.05, .15), stringsAsFactors = FALSE)
GRID <- GRID[!(GRID$world %in% c("null", "indication") & GRID$B == .15), ]
cl <- makePSOCKcluster(CORES); on.exit(stopCluster(cl))
clusterExport(cl, "GRID"); invisible(clusterCall(cl, setup))
res <- bind_rows(parLapplyLB(cl, seq_len(nrow(GRID)), one, chunk.size = 5))
s <- res %>% mutate(truth = ifelse(world %in% c("strain", "strain_ind"), B * scale, 0),
                    p = ifelse(is.na(p), 2 * pnorm(-abs(est / se)), p)) %>%
  group_by(marker, world, B, quantity) %>%
  summarise(draws = sum(is.finite(p)), n_patients = median(n), truth = mean(truth), mean = mean(est, na.rm = TRUE), emp_sd = sd(est, na.rm = TRUE),
            mean_se = mean(se, na.rm = TRUE), coverage = mean(abs(est - .data$truth) < 1.96 * se, na.rm = TRUE), reject = mean(p < .05, na.rm = TRUE), .groups = "drop")
write.csv(s, out, row.names = FALSE); print(as.data.frame(s %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
