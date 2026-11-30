# =============================================================================
# Injury markers, longitudinal and lagged: does a day's strain predict injury on the
# following days? (no joint models; fast; preliminary)
# =============================================================================
# Run after the prep and surrogate stages. The runner's stage: --stages injury_lag.
#
# Ventilated patients, on the ventilator, days 0-6 after intubation.
#   Daily exposure  the day's median set VT; strain for each size s is log(VT / s), for
#                   PBW, PFVC, PFVC at 25, alveolar volume, TLC and FRC (each on the ages
#                   its equation covers). Daily PEEP and FiO2 (medians) are the
#                   time-varying severity.
#   Daily marker    the day's worst value of the log marker (platelets min, creatinine,
#                   OSI and CO2 clearance max, compliance min), as script 21 does; the
#                   outcome is its change from the day before, dy(d) = y(d) - y(d-1), so
#                   each patient's own level drops out.
#   Lag L (1-3)     dy(d) on the strain of day d-L, with that day's PEEP and FiO2, day
#                   since intubation (factor), baseline SOFA and SF, [+ adjustment].
#                   One model per lag. Standard errors clustered by patient.
#     (a) per size  strain_s(d-L): the lag-response curve of each size
#     (b) two-term  log VT(d-L) + b1 log PBW + b2 log alt: if alt is the size that sets
#                   the strain, b1 = 0 and b2 = -(the VT coefficient)
#     (c) within    log VT(d-L) with a level per patient (fixed effects): only the
#                   patient's own day-to-day VT changes, so sizes drop out
# Adjustment: none, then age, sex, race and height, each alone (not for (c)).
# Caveat: compliance (VT / driving pressure) and CO2 clearance (VE x PaCO2) contain VT
# by construction, and a patient's VT persists from day to day, so their lagged VT
# associations (above all the within-patient curve) are partly arithmetic, not injury.
# The trajectories are of patients still ventilated: later days are a selected group.
# Coefficients are per 0.1 log units of strain, in the direction of injury (falling
# platelets and compliance count as injury), as % change in the marker per day.
#
# Outputs (final/surrogate/, masked when written: counts under min_cell_size read "<10"):
#   injury_lag_<site>.csv                 (a) and (c), every lag, size and adjustment
#   injury_lag_twoterm_<site>.csv         (b)
#   injury_lag_trajectory_<site>.csv      mean change from day 0 by day and early-strain tertile
#   injury_lag_fig1_lag_response_<site>.png
#   injury_lag_fig2_trajectories_<site>.png
# Usage: uvr run code/supplement/injury_lag.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(arrow) })
source("utils/config.R")
source(here::here("code", "20_biotrauma_grid.R"))
source(here::here("code", "supplement", "causal_common.R"))
source(here::here("code", "supplement", "surrogate_common.R"))   # masking
source(here::here("code", "supplement", "injury_common.R"))

t_start <- Sys.time()
site <- config$site_name
out_dir <- final_dir_for("surrogate")
min_cell <- suppressWarnings(as.integer(config$min_cell_size %||% MIN_CELL)); if (is.na(min_cell)) min_cell <- MIN_CELL
write_out <- function(x, name) {
  x <- assert_export_safe(mask_export(x %>% mutate(site = site, .before = 1), min_cell), min_cell, name)
  readr::write_csv(x, file.path(out_dir, paste0("injury_lag", name, "_", site, ".csv"))); invisible(x)
}
MARKERS <- c("platelets", "creatinine", "osi", "co2", "compliance")
LABELS <- c(platelets = "Platelets (fall)", creatinine = "Creatinine (rise)", osi = "OSI (rise)",
            co2 = "CO2 clearance (rise)", compliance = "Compliance (fall)")
SIZES <- c(pbw = "PBW", pfvc = "PFVC (GLI 2012)", pfvc_age25 = "PFVC at age 25", pva = "Alveolar volume (GLI 2017)",
           ptlc = "TLC (GLI 2021)", pfrc = "FRC (GLI 2021)")
ADJ <- c(none = "", age = " + splines::ns(age10, 4)", sex = " + sex_category", race = " + race_category",
         height = " + splines::ns(height_cm, 3)")
LAGS <- 1:3; DAYS <- 0:(ON_DAYS - 1)

patients <- as.data.frame(load_causal_patients(config))
vp <- patients %>% filter(vent == 1)
# the alternative sizes are NA outside the ages their equations cover
for (s in names(SIZES)) vp[[s]][!is.finite(vp[[s]]) | vp[[s]] <= 0] <- NA
message("injury_lag [", site, "]: ", nrow(vp), " ventilated patients")

# ---- daily ventilator settings ------------------------------------------------------
vent_daily <- read_parquet(file.path(config$output_dir, "resp_support_waterfall_clean.parquet"),
                           col_select = c("hospitalization_id", "recorded_dttm", "tidal_volume_set", "peep_set", "fio2_set")) %>%
  rename(id = hospitalization_id) %>% filter(id %in% vp$id) %>%
  inner_join(vp %>% select(id, t0, t_off_d), by = "id") %>%
  mutate(t = as.numeric(difftime(recorded_dttm, t0, units = "days")), day = floor(t)) %>%
  filter(day %in% DAYS, is.na(t_off_d) | t < t_off_d) %>%
  group_by(id, day) %>%
  summarise(vt = stats::median(tidal_volume_set[tidal_volume_set >= 200 & tidal_volume_set <= 1000], na.rm = TRUE),
            peep = stats::median(peep_set, na.rm = TRUE), fio2 = stats::median(fio2_set, na.rm = TRUE), .groups = "drop") %>%
  filter(is.finite(vt)) %>%
  mutate(fio2 = ifelse(fio2 > 1, fio2 / 100, fio2), log_vt = log(vt))
message("  daily VT: ", nrow(vent_daily), " patient-days")

# cluster-robust (by patient) coefficient and SE for one term of an lm
cl_fit <- function(f, d, term) {
  fit <- tryCatch(stats::lm(f, data = d), error = function(e) NULL)
  if (is.null(fit)) return(c(est = NA, se = NA, n = NA, n_pat = NA))
  X <- stats::model.matrix(fit); keep <- !is.na(stats::coef(fit)); X <- X[, keep, drop = FALSE]
  if (!term %in% colnames(X)) return(c(est = NA, se = NA, n = NA, n_pat = NA))
  cl <- d$id[as.integer(rownames(X))]
  bread <- solve(crossprod(X)); u <- rowsum(X * stats::resid(fit), cl)
  G <- nrow(u); V <- bread %*% crossprod(u) %*% bread * G / max(G - 1, 1)
  c(est = unname(stats::coef(fit)[[term]]), se = sqrt(V[term, term]), n = nrow(X), n_pat = G)
}

res <- list(); two <- list(); traj <- list()
for (m in MARKERS) {
  t0 <- Sys.time()
  sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
  panel <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
  if (is.null(panel) || !nrow(panel)) next
  daily <- panel %>% filter(phase == "on", id %in% vp$id, is.finite(y)) %>% mutate(day = floor(t)) %>% filter(day %in% DAYS) %>%
    group_by(id, day) %>% summarise(y = if (sign > 0) max(y) else min(y), .groups = "drop") %>%
    arrange(id, day) %>% group_by(id) %>%
    mutate(dy = ifelse(lag(day) == day - 1, y - lag(y), NA_real_)) %>% ungroup()
  # lagged exposures and severity: the day d-L values joined to day d
  base <- daily %>% filter(is.finite(dy)) %>%
    left_join(vp %>% select(id, pbw, all_of(setdiff(names(SIZES), "pbw")), sofa_z, sf_z, age10, sex_category, race_category, height_cm), by = "id")
  for (L in LAGS) {
    d <- base %>% left_join(vent_daily %>% mutate(day = day + L) %>% select(id, day, log_vt, peep, fio2), by = c("id", "day")) %>%
      filter(is.finite(log_vt), is.finite(peep), is.finite(fio2)) %>% mutate(dayf = factor(day), dy_inj = 100 * sign * dy)
    if (nrow(d) < 50) next
    cov <- "peep + fio2 + dayf + sofa_z + sf_z"
    for (a in names(ADJ)) {
      # (a) each size's strain
      for (s in names(SIZES)) {
        ds <- d %>% filter(is.finite(.data[[s]])) %>% mutate(strain = log_vt - log(.data[[s]]))
        r <- cl_fit(stats::as.formula(paste("dy_inj ~ strain +", cov, ADJ[[a]])), ds, "strain")
        res[[length(res) + 1]] <- tibble(marker = m, model = "per size", size = s, lag = L, adjustment = a,
                                         est = 0.1 * r[["est"]], se = 0.1 * r[["se"]], n = r[["n"]], n_patients = r[["n_pat"]])
      }
      # (b) two-term: log VT + log PBW + log alt
      for (s in setdiff(names(SIZES), "pbw")) {
        ds <- d %>% filter(is.finite(.data[[s]])) %>% mutate(log_pbw = log(pbw), log_alt = log(.data[[s]]))
        f <- stats::as.formula(paste("dy_inj ~ log_vt + log_pbw + log_alt +", cov, ADJ[[a]]))
        rv <- cl_fit(f, ds, "log_vt"); r1 <- cl_fit(f, ds, "log_pbw"); r2 <- cl_fit(f, ds, "log_alt")
        two[[length(two) + 1]] <- tibble(marker = m, alt = s, lag = L, adjustment = a, n = rv[["n"]], n_patients = rv[["n_pat"]],
                                         g_log_vt = 0.1 * rv[["est"]], se_g = 0.1 * rv[["se"]], b1 = 0.1 * r1[["est"]], se_b1 = 0.1 * r1[["se"]],
                                         b2 = 0.1 * r2[["est"]], se_b2 = 0.1 * r2[["se"]])
      }
    }
    # (c) within-patient: a level per patient, so only the patient's own VT changes count
    r <- cl_fit(stats::as.formula(paste("dy_inj ~ log_vt + factor(id) +", cov)), d, "log_vt")
    res[[length(res) + 1]] <- tibble(marker = m, model = "within patient (VT changes)", size = "any", lag = L, adjustment = "none",
                                     est = 0.1 * r[["est"]], se = 0.1 * r[["se"]], n = r[["n"]], n_patients = r[["n_pat"]])
  }
  # trajectories: change from day 0 by day, by tertile of early strain (days 0-1 mean)
  early <- vent_daily %>% filter(day <= 1) %>% group_by(id) %>% summarise(log_vt0 = mean(log_vt), .groups = "drop")
  y0 <- daily %>% filter(day == 0) %>% select(id, y0 = y)
  dd <- daily %>% inner_join(y0, by = "id") %>% inner_join(early, by = "id") %>% left_join(vp %>% select(id, all_of(names(SIZES))), by = "id")
  for (s in names(SIZES)) {
    x <- dd %>% filter(is.finite(.data[[s]])) %>% mutate(strain0 = log_vt0 - log(.data[[s]]))
    tert <- x %>% distinct(id, strain0) %>% mutate(tertile = dplyr::ntile(strain0, 3)) %>% select(id, tertile)
    traj[[length(traj) + 1]] <- x %>% inner_join(tert, by = "id") %>% group_by(day, tertile) %>%
      summarise(n = n_distinct(id), mean_change = 100 * mean(y - y0), se = 100 * stats::sd(y - y0) / sqrt(n()), .groups = "drop") %>%
      mutate(marker = m, size = s, .before = 1)
  }
  message("  ", m, ": ", sum(is.finite(daily$dy)), " daily changes, ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")
}

res <- bind_rows(res) %>% mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * stats::pnorm(-abs(est / se)))
two <- bind_rows(two) %>% mutate(p_b1 = 2 * stats::pnorm(-abs(b1 / se_b1)), p_b2 = 2 * stats::pnorm(-abs(b2 / se_b2)))
traj <- bind_rows(traj)
write_out(res, ""); write_out(two, "_twoterm")
traj_out <- write_out(traj, "_trajectory")

# ---- figures -------------------------------------------------------------------------
cols <- c(PBW = "black", `PFVC (GLI 2012)` = "#D55E00", `PFVC at age 25` = "#E69F00", `Alveolar volume (GLI 2017)` = "#009E73",
          `TLC (GLI 2021)` = "#0072B2", `FRC (GLI 2021)` = "#CC79A7", `within patient (VT changes)` = "grey55")
pd <- res %>% filter(is.finite(est)) %>%
  mutate(series = ifelse(model == "per size", SIZES[size], model), marker = factor(LABELS[marker], levels = LABELS),
         adjustment = factor(adjustment, levels = names(ADJ)))
pd <- bind_rows(pd %>% filter(model == "per size"),
                # the within-patient curve has no adjustment variants: draw it in every column
                purrr::map_dfr(names(ADJ), function(a) pd %>% filter(model != "per size") %>% mutate(adjustment = factor(a, levels = names(ADJ)))))
p1 <- ggplot(pd, aes(x = lag + (as.integer(factor(series, levels = names(cols))) - 4) * 0.07, y = est, ymin = lo, ymax = hi, colour = series)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_line(linewidth = 0.4) + geom_pointrange(size = 0.15) +
  facet_grid(marker ~ adjustment, scales = "free_y") + scale_colour_manual(values = cols, breaks = names(cols)) +
  scale_x_continuous(breaks = LAGS) +
  labs(x = "lag (days from the strain to the change in the marker)", y = "% change in the marker per day, toward injury, per 0.1 log units of strain (95% CI)",
       colour = NULL, title = "Lag-response: does a day's strain predict injury 1-3 days later? (no joint model; preliminary)",
       subtitle = "Each size's strain log(VT/size) on the change in the daily marker; columns: adjustment. Grey: within-patient VT changes only (sizes drop out).") +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, paste0("injury_lag_fig1_lag_response_", site, ".png")), p1, width = 14, height = 11, dpi = 150)

# trajectories for PBW and the two best-supported alternatives (largest mean lag-1..3
# unadjusted effect toward injury, averaged over markers)
best <- res %>% filter(model == "per size", adjustment == "none", size != "pbw") %>% group_by(size) %>%
  summarise(z = mean(est / se, na.rm = TRUE), .groups = "drop") %>% arrange(desc(z)) %>% slice_head(n = 2) %>% pull(size)
tp <- traj_out %>% mutate(n_num = suppressWarnings(as.numeric(n))) %>% filter(size %in% c("pbw", best), is.finite(n_num), is.finite(mean_change)) %>%
  mutate(size = factor(SIZES[size], levels = SIZES), marker = factor(LABELS[marker], levels = LABELS),
         tertile = factor(tertile, levels = 1:3, labels = c("low", "middle", "high")))
p2 <- ggplot(tp, aes(day, mean_change, colour = tertile, fill = tertile)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = mean_change - 1.96 * se, ymax = mean_change + 1.96 * se), alpha = 0.12, colour = NA) +
  geom_line() + geom_point(size = 0.8) + facet_grid(marker ~ size, scales = "free_y") +
  scale_colour_manual(values = c(low = "#0072B2", middle = "grey45", high = "#D55E00"), aesthetics = c("colour", "fill")) +
  scale_x_continuous(breaks = DAYS) +
  labs(x = "day since intubation", y = "change in the log marker from day 0 (%), mean (95% CI)", colour = "early strain\n(days 0-1)", fill = "early strain\n(days 0-1)",
       title = "Marker trajectories by tertile of early strain (no adjustment; preliminary)",
       subtitle = paste0("PBW and the two alternatives with the strongest lagged association here: ", paste(SIZES[best], collapse = ", "),
                         ". Survivors on the ventilator only: later days are a selected group.")) +
  theme_bw(base_size = 9)
ggsave(file.path(out_dir, paste0("injury_lag_fig2_trajectories_", site, ".png")), p2, width = 11, height = 11, dpi = 150)
message("injury_lag [", site, "]: done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min -> ", out_dir)
