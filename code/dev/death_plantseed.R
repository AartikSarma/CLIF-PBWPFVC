# =============================================================================
# Death drawn exactly as the planting code draws it (dev only)
# =============================================================================
# make_planted_core.R draws death first after set.seed(SEED + world index), with
# SEED = 20261216 + 100 r for pipeline draw r and the native mortality p0 from the
# planted_truth.json files. This script repeats that draw on the draw-0 cohort for
# r = 0 .. N-1 and refits the pipeline's 04 model (no demographic adjustment).
# Draws 0 to 19 reproduce the pipeline's own deaths, which the output lets one check
# against the pipeline's 04 estimates; draws 20 and up extend the same seed scheme.
#
# Usage: Rscript code/dev/death_plantseed.R <intermediate dir of draw-0 null> <out.csv> <intermediate dir of the base clone>
#        (the base clone's row order is the order the planting code draws in)
#        env DP_DRAWS (default 1000), DR_CORES (4)
# Every number this writes is synthetic.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(splines); library(parallel) })
source(file.path("code", "lib", "surrogate_common.R"))
args <- commandArgs(trailingOnly = TRUE)
idir <- args[1]; out <- args[2]; bdir <- args[3]
N <- as.integer(Sys.getenv("DP_DRAWS", "1000")); CORES <- as.integer(Sys.getenv("DR_CORES", "4"))
centre <- function(x) x - mean(x, na.rm = TRUE)
p0 <- 0.193205944798301  # planted_truth.json, every world
mag <- list(null = c(theta = 0, age = 0, black = 0), small = c(theta = 1, age = 0, black = 0),
            large = c(theta = 3, age = 0, black = 0), confnull = c(theta = 0, age = 0.03, black = 0.4))
xs <- read_parquet(file.path(bdir, "analysis_cross_sectional_ungated.parquet")) %>%
  select(hospitalization_id, pbw, pfvc, vtpbw, age_at_admission, race_category) %>%
  filter(is.finite(pbw), is.finite(pfvc), is.finite(vtpbw), vtpbw > 0) %>%
  mutate(s = centre(log(vtpbw * pbw / pfvc)), age_c = centre(age_at_admission),
         black = as.numeric(coalesce(toupper(race_category) == "BLACK", FALSE)))
vent <- read_parquet(file.path(idir, "analysis_surrogate.parquet")) %>% prepare_surrogate() %>% valid_cohort() %>%
  add_severity() %>% filter(cohort == "vent") %>% mutate(log_vt = log(tidal_volume_set)) %>% select(-deceased)
vent$log_alt <- log(vent$pfvc)
jobs <- expand.grid(r = seq_len(N) - 1, w = names(mag), stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(jobs)), function(i) {
  w <- jobs$w[i]; r <- jobs$r[i]; m <- mag[[w]]
  set.seed(20261216 + 100 * r + match(w, names(mag)))
  died <- rbinom(nrow(xs), 1, plogis(qlogis(p0) + m[["theta"]] * xs$s + m[["age"]] * xs$age_c +
                                       m[["black"]] * (xs$black - mean(xs$black))))
  dv <- inner_join(tibble(hospitalization_id = xs$hospitalization_id, deceased = died), vent, by = "hospitalization_id")
  g <- glm(deceased ~ log_pbw + log_alt + log_vt + zlsf, data = dv, family = binomial())
  data.frame(world = w, draw = r, est = -coef(g)[["log_alt"]], se = sqrt(vcov(g)["log_alt", "log_alt"]),
             conv = as.numeric(g$converged && !g$boundary), deaths = sum(dv$deceased), n = nrow(dv))
}, mc.cores = CORES)
write.csv(do.call(rbind, res), out, row.names = FALSE)
