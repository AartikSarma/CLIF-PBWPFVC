# =============================================================================
# Rigor test 3: can a mortality design tell strain from age? (dev only)
# =============================================================================
# Keeps the synthetic cohort's covariates and tidal volumes, redraws death from a known
# model, and fits (a) the pipeline's two-size model (fit_two_size: log VT + S/F, alone
# and with one demographic) and (b) the proposed dose-signature analysis.
#
# If strain VT/PFVC kills, then logit(death) = theta x (log VT - log PFVC): log VT must
# carry the SAME theta. Age, race, sex or height acting on death by any other route move
# the lung-size terms but leave log VT at 0. So the proposed primary test is the log VT
# coefficient with age, height (splines), sex and race all in the model: lambda is then
# absorbed, and what is left is the dose clinicians chose at a given body.
#
# Worlds (logit scale; every world has the same S/F severity effect, 20-25% deaths):
#   null       nothing else
#   strain     theta x log(VT/PFVC), theta = 1, 2, 3
#   age_race   age 0.03 per year + 0.4 if Black; no strain
#   age_strain both, theta = 2
#   indication no strain; an unmeasured severity U raises death and lowers VT
#              (corr(U, log VT/PBW) = -0.2, U log-odds 0.6 per SD), as when sicker
#              lungs are given smaller breaths
#   ind_strain the same with theta = 2
# Sample sizes: one site (the cohort) and 25,000 (patients resampled; a pooled analysis).
# A last block compares VT/PBW with VT/PFVC as the dose while demographics are held
# flexibly in BOTH models, so that only the dose-by-size shape can decide.
# Usage: Rscript code/dev/rigor_mortality_sim.R <out.csv> [draws one site] [draws 25k]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(parallel) })
args <- commandArgs(trailingOnly = TRUE); out <- args[1]
R1 <- as.integer(if (length(args) > 1) args[2] else 200); R2 <- as.integer(if (length(args) > 2) args[3] else 60)
CORES <- as.integer(Sys.getenv("RIGOR_CORES", "4")); BIG <- 25000L
setup <- function() {
  suppressPackageStartupMessages({ library(dplyr); library(arrow); library(splines) })
  source("utils/config.R", local = globalenv())
  for (f in c("sizes", "surrogate_common")) source(file.path("code", "lib", paste0(f, ".R")), local = globalenv())
  if (!grepl("synth", config$site_name)) stop("synthetic sites only")
  D <- read_parquet(file.path(config$intermediate_site, "analysis_surrogate.parquet")) %>% filter(cohort == "vent") %>%
    mutate(age = age_at_admission, age10 = age / 10, log_vt = log(tidal_volume_set), log_pbw = log(pbw), log_alt = log(pfvc),
           zlsf = as.numeric(scale(log(sf_ratio))), black = race_category == "BLACK", female = as.numeric(sex_category == "Female"), race3 = factor(race_category), z_dose = as.numeric(scale(log_vt - log_pbw))) %>%
    filter(is.finite(log_vt), is.finite(log_alt), is.finite(zlsf)) %>%
    select(age_at_admission, age, age10, sex_category, race_category, height_cm, pbw, pfvc, log_vt, log_pbw, log_alt, zlsf, black, female, race3, z_dose)
  assign("D", as.data.frame(D), envir = globalenv()); invisible(NULL)
}
FULL <- "ns(age, 4) + sex_category * ns(height_cm, 3) + race_category + zlsf"
one <- function(k) {
  g <- GRID[k, ]; set.seed(90000 + k)
  d <- if (g$n == "one site") D else D[sample.int(nrow(D), BIG, TRUE), ]
  if (g$n != "one site") {          # jitter so resampled patients are not exact copies
    d$age <- d$age + rnorm(nrow(d), 0, 1); d$age10 <- d$age / 10; d$age_at_admission <- d$age
    e <- rnorm(nrow(d), 0, .02); d$log_vt <- d$log_vt + e; d$z_dose <- as.numeric(scale(d$z_dose + e / .083))
  }
  strain <- d$log_vt - d$log_alt; strain <- strain - mean(strain)
  U <- -.2 * d$z_dose + sqrt(1 - .04) * rnorm(nrow(d))
  lp <- -.4 * d$zlsf + g$theta * strain +
    (g$world %in% c("age_race", "age_strain")) * (.03 * (d$age - 60) + .4 * d$black) +
    (g$world %in% c("indication", "ind_strain")) * .6 * U
  a <- uniroot(function(a) mean(plogis(a + lp)) - .22, c(-10, 10))$root
  d$y <- rbinom(nrow(d), 1, plogis(a + lp))
  row <- function(what, est, se) data.frame(quantity = what, est = est, se = se)
  r <- lapply(c("none", "age", "sex", "height", "race"), function(adj) {
    f <- fit_two_size(d, "y", "pfvc", adj, "log_vt + zlsf", "binomial"); row(paste0("04 gamma, adj ", adj), f$gamma, f$se_gamma) })
  fit <- glm(as.formula(paste("y ~ log_vt +", FULL)), binomial, d); s <- summary(fit)$coefficients["log_vt", ]
  r <- c(r, list(row("proposed: log VT at a given body", s[[1]], s[[2]])))
  d$dpbw <- exp(d$log_vt - d$log_pbw); d$dpfvc <- exp(d$log_vt - d$log_alt)
  dev <- function(x, rhs) deviance(glm(as.formula(paste("y ~", x, "+", rhs)), binomial, d))
  r <- c(r, list(row("AIC(VT/PBW) - AIC(VT/PFVC), severity only", dev("dpbw", "zlsf") - dev("dpfvc", "zlsf"), NA),
                 row("AIC(VT/PBW) - AIC(VT/PFVC), full demographics", dev("dpbw", FULL) - dev("dpfvc", FULL), NA)))
  cbind(g, do.call(rbind, r), row.names = NULL)
}
W <- data.frame(world = c("null", "strain", "strain", "strain", "age_race", "age_strain", "indication", "ind_strain"),
                theta = c(0, 1, 2, 3, 0, 2, 0, 2))
GRID <- rbind(merge(W, data.frame(n = "one site", draw = seq_len(R1))), merge(W, data.frame(n = "25,000", draw = seq_len(R2))))
cl <- makePSOCKcluster(CORES); on.exit(stopCluster(cl))
clusterExport(cl, c("GRID", "FULL", "BIG")); invisible(clusterCall(cl, setup))
res <- bind_rows(parLapplyLB(cl, sample(nrow(GRID)), one, chunk.size = 5))
s <- res %>% group_by(n, world, theta, quantity) %>%
  summarise(draws = n(), mean = mean(est), emp_sd = sd(est), mean_se = mean(se), bias = mean(est - theta),
            coverage = mean(abs(est - theta) < 1.96 * se), reject = mean(abs(est / se) > 1.96), reject_harm = mean(est / se > 1.96),
            favours_pfvc = mean(est > 0), favours_pfvc_by2 = mean(est > 2), .groups = "drop") %>%
  mutate(aic = grepl("^AIC", quantity), across(c(mean_se, bias, coverage, reject, reject_harm), ~ ifelse(aic, NA, .x)),
         across(c(favours_pfvc, favours_pfvc_by2), ~ ifelse(aic, .x, NA))) %>% select(-aic)
write.csv(s, out, row.names = FALSE)
options(width = 220); print(as.data.frame(s %>% mutate(across(where(is.double), ~ round(.x, 2)))), row.names = FALSE)
