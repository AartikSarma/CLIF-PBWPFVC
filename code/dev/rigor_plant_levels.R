# =============================================================================
# Rigor test 1: a marker whose LEVEL, not its course, follows lung size (dev only)
# =============================================================================
# The planted worlds of make_planted_core.R keep each patient's native baseline, which
# in the synthetic tables is unrelated to lambda = log(PBW/PFVC). They therefore cannot
# show what happens when the marker's usual level differs by age, sex and race (which
# set lambda) while ventilation does nothing. This script plants that.
#
# It copies a finished cohort (scripts 01-03, both cohorts) to one new site per world
# and replaces every platelet and creatinine value in cohort_labs_clean.parquet, at the
# rows' own times, by a known model. In the injury direction of each marker:
#   log y = mu + G x lambda + u_i                     the patient's usual level
#           + A_i x exp(-|t| / 3 d)                   acute deviation, unrelated to lambda
#           + BETA x strain_i x (days ventilated)     injury (strain = log VT/PFVC, centred)
#           + error (SD 0.10)
# Worlds (injury truth is BETA, whatever G is):
#   lv_null    G 0    A 0     BETA 0
#   lv_level   G 0.5  A 0     BETA 0      stable level difference, measurement error only
#   lv_recover G 0.5  A 0.35  BETA 0      the same, with an acute deviation that resolves
#   lv_strain  G 0    A 0.35  BETA 0.15   true injury, no level difference
#   lv_both    G 0.5  A 0.35  BETA 0.15
#   lv_acute   G 0    A 0.35  BETA 0      the acute deviation itself is larger with lambda
#              (GA 0.5: A_i has mean GA x lambda), then resolves; still no injury
# Usage: Rscript code/dev/rigor_plant_levels.R <seed>, with the base cohort's
#        PBWPFVC_SITE_NAME. New sites are <base>_<world><RIGOR_TAG>. Synthetic data only.
#        Optional: RIGOR_WORLDS (comma-separated subset), RIGOR_TAG (suffix for replicates).
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow) })
source("utils/config.R")
for (f in c("biotrauma_grid", "causal_common")) source(here::here("code", "lib", paste0(f, ".R")))
if (!grepl("synth", config$site_name)) stop("planting is for synthetic sites only (site_name must contain 'synth')")
arg <- commandArgs(trailingOnly = TRUE); seed <- if (length(arg)) as.integer(arg[1]) else 1L
WORLDS <- tibble::tribble(~world, ~G, ~A, ~BETA, ~GA,
  "lv_null", 0, 0, 0, 0,  "lv_level", .5, 0, 0, 0,  "lv_recover", .5, .35, 0, 0,  "lv_strain", 0, .35, .15, 0,
  "lv_both", .5, .35, .15, 0,  "lv_acute", 0, .35, 0, .5)
MK <- list(platelet_count = list(sign = -1, mu = log(200), u = .45, digits = 0),
           creatinine     = list(sign =  1, mu = log(1.1), u = .45, digits = 2))
base <- config$intermediate_site
P <- as.data.frame(load_causal_patients(config))
P$strain <- ifelse(P$vent == 1, P$lv0 + P$ldisc, 0)
files <- list.files(base, pattern = "^cohort_labs_clean\\.parquet$", recursive = TRUE)
tag <- Sys.getenv("RIGOR_TAG", "")       # a suffix, so replicates can run side by side
keep <- strsplit(Sys.getenv("RIGOR_WORLDS", paste(WORLDS$world, collapse = ",")), ",")[[1]]
for (w in which(WORLDS$world %in% keep)) {
  W <- WORLDS[w, ]; dest <- file.path(dirname(base), paste0(basename(base), "_", W$world, tag))
  dir.create(dest, showWarnings = FALSE)
  file.copy(list.files(base, full.names = TRUE, all.files = TRUE, no.. = TRUE), dest, recursive = TRUE)
  set.seed(1000 * seed + w)
  re <- lapply(MK, function(m) data.frame(u = rnorm(nrow(P), 0, m$u), a = rnorm(nrow(P), 0, W$A)))
  for (f in files) {
    labs <- read_parquet(file.path(base, f)); i <- match(labs$hospitalization_id, P$id)
    for (k in names(MK)) {
      m <- MK[[k]]; r <- which(labs$lab_category == k & !is.na(i)); j <- i[r]
      t <- as.numeric(difftime(labs$lab_result_dttm[r], P$t0[j], units = "days"))
      on <- ifelse(P$vent[j] == 1, pmin(pmax(t, 0), coalesce(P$t_off_d[j], Inf)), 0)
      y <- m$mu + m$sign * (W$G * P$ldisc[j] + W$BETA * P$strain[j] * on) + re[[k]]$u[j] +
           (re[[k]]$a[j] + m$sign * W$GA * P$ldisc[j]) * exp(-abs(t) / 3) + rnorm(length(r), 0, .10)
      labs$lab_value_numeric[r] <- pmax(round(exp(y), m$digits), 10^-m$digits)
    }
    write_parquet(labs, file.path(dest, f))
  }
  message(W$world, ": ", dest)
}
