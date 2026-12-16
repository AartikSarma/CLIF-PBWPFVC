# =============================================================================
# Reconcile the death redraw code with the planting code (dev only)
# =============================================================================
# 1. Compares the planting covariates each code reads (draw-0 cohort vs base clone).
# 2. Draws death with both codes' formulas on common seeds and the base clone's row
#    order, and counts draws whose deaths and 04 estimates agree.
# 3. Runs a further independent seed set through the redraw formula.
# Usage: Rscript code/dev/death_reconcile.R <draw-0 null intermediate> <base clone intermediate> <outdir>
#        env RC_COMMON (200), RC_FRESH (2000), DR_CORES (4). Every number this writes is synthetic.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(parallel) })
source(file.path("code", "lib", "surrogate_common.R"))
a <- commandArgs(trailingOnly = TRUE); idir <- a[1]; bdir <- a[2]; od <- a[3]
NC <- as.integer(Sys.getenv("RC_COMMON", "200")); NF <- as.integer(Sys.getenv("RC_FRESH", "2000"))
CORES <- as.integer(Sys.getenv("DR_CORES", "4"))
centre <- function(x) x - mean(x, na.rm = TRUE)
rd <- function(d) read_parquet(file.path(d, "analysis_cross_sectional_ungated.parquet")) %>%
  select(hospitalization_id, pbw, pfvc, vtpbw, age_at_admission, race_category) %>%
  filter(is.finite(pbw), is.finite(pfvc), is.finite(vtpbw), vtpbw > 0) %>%
  mutate(s = centre(log(vtpbw * pbw / pfvc)), age_c = centre(age_at_admission),
         black = as.numeric(coalesce(toupper(race_category) == "BLACK", FALSE)))
xr <- rd(idir); xb <- rd(bdir)
j <- inner_join(xb, xr, by = "hospitalization_id", suffix = c(".b", ".r"))
cov <- data.frame(n_base = nrow(xb), n_redraw = nrow(xr), n_joined = nrow(j),
                  same_order = identical(xb$hospitalization_id, xr$hospitalization_id),
                  max_ds = max(abs(j$s.b - j$s.r)), max_dage = max(abs(j$age_c.b - j$age_c.r)),
                  max_dblack = max(abs(j$black.b - j$black.r)))
write.csv(cov, file.path(od, "reconcile_covariates.csv"), row.names = FALSE); print(cov)
vent <- read_parquet(file.path(idir, "analysis_surrogate.parquet")) %>% prepare_surrogate() %>% valid_cohort() %>%
  add_severity() %>% filter(cohort == "vent") %>% mutate(log_vt = log(tidal_volume_set)) %>% select(-deceased)
vent$log_alt <- log(vent$pfvc)
mag <- list(null = c(0, 0, 0), small = c(1, 0, 0), large = c(3, 0, 0), confnull = c(0, 0.03, 0.4))
lp <- function(m, x) m[1] * x$s + m[2] * x$age_c + m[3] * (x$black - mean(x$black))
f04 <- function(x, died) {
  dv <- inner_join(tibble(hospitalization_id = x$hospitalization_id, deceased = died), vent, by = "hospitalization_id")
  g <- glm(deceased ~ log_pbw + log_alt + log_vt + zlsf, data = dv, family = binomial())
  c(est = -coef(g)[["log_alt"]], se = sqrt(vcov(g)["log_alt", "log_alt"]))
}
xr_b <- xr[match(xb$hospitalization_id, xr$hospitalization_id), ]  # redraw covariates, base order
jobs <- expand.grid(r = seq_len(NC) - 1, w = names(mag), stringsAsFactors = FALSE)
cm <- do.call(rbind, mclapply(seq_len(nrow(jobs)), function(i) {
  w <- jobs$w[i]; r <- jobs$r[i]; sd0 <- 20261216 + 100 * r + match(w, names(mag))
  set.seed(sd0); dp <- rbinom(nrow(xb), 1, plogis(qlogis(0.193205944798301) + lp(mag[[w]], xb)))   # planting code
  set.seed(sd0); dr <- rbinom(nrow(xr_b), 1, plogis(qlogis(0.193) + lp(mag[[w]], xr_b)))           # redraw code
  ep <- f04(xb, dp); er <- f04(xr_b, dr)
  data.frame(world = w, draw = r, deaths_plant = sum(dp), deaths_redraw = sum(dr), n_differ = sum(dp != dr),
             est_plant = ep[["est"]], est_redraw = er[["est"]])
}, mc.cores = CORES))
write.csv(cm, file.path(od, "reconcile_common.csv"), row.names = FALSE)
jobs <- expand.grid(r = seq_len(NF) - 1, w = names(mag), stringsAsFactors = FALSE)
fr <- do.call(rbind, mclapply(seq_len(nrow(jobs)), function(i) {
  w <- jobs$w[i]; r <- jobs$r[i]; set.seed(5e6 + 1e4 * match(w, names(mag)) + r)
  dr <- rbinom(nrow(xr), 1, plogis(qlogis(0.193) + lp(mag[[w]], xr))); e <- f04(xr, dr)
  data.frame(world = w, seed = 5e6 + 1e4 * match(w, names(mag)) + r, est = e[["est"]], se = e[["se"]], deaths = sum(dr))
}, mc.cores = CORES))
write.csv(fr, file.path(od, "reconcile_fresh.csv"), row.names = FALSE)
