# =============================================================================
# Planted synthetic CLIF: do the two-term joint models recover the planted strain?
# =============================================================================
# INJURY_SURROGATE_PLAN.md, amendment 1, change 3. Run per planted world (site
# synthetic_clif_x<k>_<world>, tables <root>/<world>) after scripts 01-03, 21 (with
# PBWPFVC_SYNTH_MARKER_GUARD=0) and 22 (twoterm forms), and after injury_jm.R.
#
# For every two-term fit this script computes the fit's own estimand: the same
# fixed-effects formula fitted by least squares, on the fit's own rows, to the planted
# strain signal alone, at each row's actual draw time (the period's minimum platelet or
# maximum creatinine draw, from cohort_labs_clean) measured from intubation:
#   signal = sign x beta x strain x min(time since intubation, time off the ventilator)
# with strain and beta exactly as make_planted_clif.R planted them. It then sets the joint
# model's posterior (injury_jm_<site>.csv) beside it: b2 and b1 in the direction of
# injury, their 95% credible intervals, whether each covers its own estimand, and R-hat.
# Output: <results>/<site>/surrogate/injury_planted_recovery_<site>.csv (synthetic only)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(readr); library(splines) })
source("utils/config.R")
source(here::here("code", "20_biotrauma_grid.R"))
source(here::here("code", "supplement", "causal_common.R"))
site <- config$site_name
world <- sub("^synthetic_clif_x[0-9]+(_s[0-9]+)?_", "", site)     # _s<n>: a planting from another seed
LAMBDA <- c(null = NA, pfvc = "ldisc", pfvc_age25 = "ldisc25", va = "ldisc_va", tlc = "ldisc_tlc", frc = "ldisc_frc")
if (!world %in% names(LAMBDA)) stop("not a planted world site: ", site)
BETA <- as.numeric(Sys.getenv("PBWPFVC_PLANT_BETA", "0.15"))
SIGN <- c(platelets = -1, creatinine = 1); LAB <- c(platelets = "platelet_count", creatinine = "creatinine")
FORM_LAMBDA <- c(twoterm_pfvc = "ldisc_sd", twoterm_va = "ldisc_va_sd")

P <- as.data.frame(load_causal_patients(config, vent_only = TRUE)) %>% filter(vent == 1)
lam <- LAMBDA[[world]]
if (!is.na(lam)) P <- P[is.finite(P[[lam]]), , drop = FALSE]
centre <- function(x) x - mean(x, na.rm = TRUE)
P$strain <- if (is.na(lam)) 0 else centre(P$lv0) + centre(P[[lam]])
beta <- if (is.na(lam)) 0 else BETA
scale <- read_csv(list.files(final_dir_for("injury"), pattern = paste0("^jm_scale_.*_", site, "\\.csv$"), full.names = TRUE)[1], show_col_types = FALSE)
sd_of <- c(ldisc_sd = scale$sd_ldisc, ldisc_va_sd = scale$sd_ldisc_va)
t0_21 <- read_parquet(file.path(config$output_dir, "jm_surv_7d.parquet")) %>% select(hospitalization_id, t0)
labs <- read_parquet(file.path(config$output_dir, "cohort_labs_clean.parquet")) %>% filter(lab_category %in% LAB)
jm <- read_csv(file.path(final_dir_for("surrogate"), paste0("injury_jm_", site, ".csv")), show_col_types = FALSE)

files <- list.files(config$output_dir, pattern = "^jm_fit_(platelets|creatinine)_main_.*_twoterm_(pfvc|va)_.*\\.rds$", full.names = TRUE)
out <- bind_rows(lapply(files, function(f) {
  b <- readRDS(f); m <- sub("^jm_fit_([a-z]+)_main_.*", "\\1", basename(f)); sg <- SIGN[[m]]; form <- regmatches(basename(f), regexpr("twoterm_[a-z0-9]+", basename(f)))
  ld <- as.data.frame(b$long_data)
  # the draw behind each period's value (21: periods from 21's t0 by result time; min / max)
  pick <- labs %>% filter(lab_category == LAB[[m]]) %>% inner_join(t0_21, by = "hospitalization_id") %>%
    mutate(period = floor(as.numeric(difftime(lab_result_dttm, t0, units = "hours")) / 24),
           v = if (sg < 0) lab_value_numeric else -lab_value_numeric) %>%
    group_by(hospitalization_id, period) %>% slice_min(v, n = 1, with_ties = FALSE) %>% ungroup() %>%
    select(hospitalization_id, vent_day = period, draw = lab_collect_dttm)
  ld <- ld %>% left_join(pick, by = c("hospitalization_id", "vent_day"))
  i <- match(ld$hospitalization_id, P$id)
  te <- as.numeric(difftime(ld$draw, P$t0[i], units = "days"))
  ld$signal <- sg * beta * P$strain[i] * pmin(pmax(te, 0), dplyr::coalesce(P$t_off_d[i], Inf))
  ok <- is.finite(ld$signal)
  ls <- FORM_LAMBDA[[form]]
  if (beta == 0) { own2 <- 0; own1 <- 0 } else {
    cf <- coef(lm(update(b$lme_formula, signal ~ .), data = ld[ok, , drop = FALSE]))
    cl <- cf[[paste0(ls, ":vent_day")]] %||% cf[[paste0("vent_day:", ls)]]
    cp <- cf[["lpbw_sd:vent_day"]] %||% cf[["vent_day:lpbw_sd"]]
    own2 <- -sg * (-cl / sd_of[[ls]]); own1 <- -sg * (cp / scale$sd_log_pbw + cl / sd_of[[ls]])
  }
  adj <- if (isTRUE(b$adjusted)) "adjusted" else "unadjusted"
  j <- jm %>% filter(marker == m, form == !!form, part == "divergence", adjustment == adj)
  if (nrow(j) != 1) return(NULL)
  inj <- function(x) -sg * x
  tibble(site = site, world = world, beta = beta, marker = m, adjustment = adj, form = form,
         b2 = inj(j$b2), b2_lo = pmin(inj(j$b2_lo), inj(j$b2_hi)), b2_hi = pmax(inj(j$b2_lo), inj(j$b2_hi)), b2_own = own2,
         b1 = inj(j$b1), b1_lo = pmin(inj(j$b1_lo), inj(j$b1_hi)), b1_hi = pmax(inj(j$b1_lo), inj(j$b1_hi)), b1_own = own1,
         b2_covers_own = own2 >= pmin(inj(j$b2_lo), inj(j$b2_hi)) & own2 <= pmax(inj(j$b2_lo), inj(j$b2_hi)),
         b1_covers_own = own1 >= pmin(inj(j$b1_lo), inj(j$b1_hi)) & own1 <= pmax(inj(j$b1_lo), inj(j$b1_hi)),
         rhat_b2 = j$rhat_b2, rows_with_draw_time = mean(ok), n_patients = j$n_patients, n_deaths = j$n_deaths, n_rrt = j$n_rrt)
}))
write_csv(out, file.path(final_dir_for("surrogate"), paste0("injury_planted_recovery_", site, ".csv")))
message("injury_planted_jm [", site, "]: ", nrow(out), " fits")
print(as.data.frame(out %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% select(marker, adjustment, form, b2, b2_lo, b2_hi, b2_own, b2_covers_own, b1, b1_own, rhat_b2)))
