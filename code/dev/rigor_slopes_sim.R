# =============================================================================
# Rigor test 2: operating characteristics of the slope designs (06 and 09) (dev only)
# =============================================================================
# Redraws platelets and creatinine from a known model at each patient's own measurement
# times and refits the pipeline's own code: 06's ventilated slope (fit_twoterm, design
# "unadjusted" and "free_age"; the same fits' log VT coefficient, which 06 does not
# report, is the "dose slope") and 09's before/after contrast (fit_prepost, severity arm).
# Injury direction, per day, lambda = log(PBW/PFVC) centred:
#   log y = level + own slope x t + SLOPE(phase) x size term x t + error
# Worlds, and the true injury effect of lambda each design should report:
#   null        no gradient                                          truth 0
#   strain      B x strain on the ventilator only                    truth B
#   confound    B x lambda in both phases (older patients worsen)    truth 0
#   steepen     B x lambda after intubation, not caused by the ventilator (the illness
#               that led to intubation runs a worse course in older patients); truth 0
#   dropout     strain, and patients who worsen fastest leave early  truth B
# B = 0.05 and 0.15 (the repository's small and large plants).
# Usage: Rscript code/dev/rigor_slopes_sim.R <out.csv> [draws]   (synthetic data only)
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
  P <- with_lsmall(as.data.frame(load_causal_patients(config, vent_only = TRUE)))
  P$strain <- P$lv0 + P$ldisc
  panels <- list(platelets = as.data.frame(load_injury_outcome(config, P, "platelets")),
                 creatinine = as.data.frame(load_injury_outcome(config, P, "creatinine")))
  assign("P", P, envir = globalenv()); assign("panels", panels, envir = globalenv())
  assign("DES", causal_designs(TRUE) %>% filter(design %in% c("unadjusted", "free_age")) %>% mutate(arm = "ventilated"), envir = globalenv())
  invisible(NULL)
}
# the standard error of fit_twoterm's log VT coefficient, which it does not return
dose_se <- function(design, p) {
  prep <- prepare_design(twoterm_design(design), P, p); fit <- fit_coefs(prep, align_outcome(prep, p, "y"), "gaussian")
  k <- which(sorted_term(names(fit$beta)) == "lv_on"); sqrt(fit$V[k, k])
}
one <- function(k) {
  g <- GRID[k, ]; set.seed(70000 + k); p <- panels[[g$marker]]; sg <- if (g$marker == "platelets") -1 else 1
  i <- match(p$id, P$id); own <- rnorm(nrow(P), 0, .06); on <- p$t >= 0
  s <- switch(g$world, null = 0, strain = , dropout = P$strain[i] * on, confound = P$ldisc[i], steepen = P$ldisc[i] * on)
  p$y <- rnorm(nrow(P), 0, .45)[i] + sg * (own[i] + g$B * s) * p$t + rnorm(nrow(p), 0, .10)
  if (g$world == "dropout") {              # leaving: hazard per day rises with the patient's own course
    leave <- rexp(nrow(P), .10 * exp(8 * (own + g$B * P$strain)))
    p <- p[p$t < pmax(leave[i], 1), , drop = FALSE]
    n <- table(paste(p$id, p$phase)); p <- p[n[paste(p$id, p$phase)] >= 2, , drop = FALSE]
  }
  a <- bind_rows(lapply(seq_len(nrow(DES)), function(d) { f <- fit_twoterm(DES[d, ], P, p)
    tibble(design = paste0(c("06 slope, ", "dose slope (log VT), "), DES$design[d]), est = sg * c(-f$b2, f$g),
           se = c(f$se_b2, dose_se(DES[d, ], p)), n = f$n_patients) }))
  f <- fit_prepost(P, p, "twoterm_pfvc", "severity", "gaussian", sg)
  b <- tibble(design = paste0("09 ", f$period), est = f$estimate, se = f$se, n = f$n_patients)
  cbind(g, bind_rows(a, b), row.names = NULL)
}
GRID <- expand.grid(draw = seq_len(R), marker = c("platelets", "creatinine"),
                    world = c("null", "strain", "confound", "steepen", "dropout"), B = c(.05, .15), stringsAsFactors = FALSE)
GRID <- GRID[!(GRID$world == "null" & GRID$B == .15), ]
cl <- makePSOCKcluster(CORES); on.exit(stopCluster(cl))
clusterExport(cl, c("GRID", "dose_se")); invisible(clusterCall(cl, setup))
res <- bind_rows(parLapplyLB(cl, seq_len(nrow(GRID)), one, chunk.size = 10))
truth <- function(w, B, d) ifelse(w %in% c("strain", "dropout") & !grepl("before", d), B, 0)
s <- res %>% mutate(truth = truth(world, B, design)) %>% group_by(marker, world, B, design) %>%
  summarise(draws = sum(is.finite(est)), n_patients = median(n), truth = first(truth), mean = mean(est, na.rm = TRUE),
            emp_sd = sd(est, na.rm = TRUE), mean_se = mean(se, na.rm = TRUE), coverage = mean(abs(est - truth) < 1.96 * se, na.rm = TRUE),
            reject = mean(abs(est / se) > 1.96, na.rm = TRUE), .groups = "drop")
write.csv(s, out, row.names = FALSE); print(as.data.frame(s %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
