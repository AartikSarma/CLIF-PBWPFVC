# =============================================================================
# injury_common: PBW against the GLI sizes, in the injury slopes (sourced; no files)
# =============================================================================
# Sourced after causal_common.R (and causal_generator.R for the simulation). Plan:
# INJURY_SURROGATE_PLAN.md. It reuses PR #52's longitudinal designs: every design is
# a regression of the log marker's SLOPE, within patient-phase, on patient covariates.
#
# The two-term slope. In a design whose slope has lambda (ldisc, centred) and the dose
# lv_on (index log VT/PBW, on the ventilator), ldisc is replaced by (lpbw + ldisc):
#     slope = g * lv_on + c * lpbw + d * lambda_alt + ...
# with lpbw = log PBW and lambda_alt = log PBW - log alt (both centred). Rewritten in
# the PI's two-term form with log VT as the dose (log VT = lv + log PBW):
#     slope = g * log VT + b1 * log PBW + b2 * log alt
#     b2 = -d,   b1 = c + d - g                                 (VT held)
# and with VT/PBW as the dose (the figure-4 form): b1_vtpbw = c + d.
# Planted strain beta per log unit of VT / true size, with alt the truth:
#     b1 = 0, b2 = -beta (log VT form); b1_vtpbw = +beta.
# With the dose dropped, b1 = c + d estimates beta times the site's dosing slope.
# =============================================================================

ALL_INJURY_CANDIDATES <- c(pfvc = "ldisc", pfvc_age25 = "ldisc25", pva = "ldisc_va", ptlc = "ldisc_tlc")   # FRC dropped (2026-12-10): it rises with age
# PFVC alone by default; the other candidates are sensitivity analyses (lib/sizes.R)
source(file.path("code", "lib", "sizes.R"))
INJURY_CANDIDATES <- ALL_INJURY_CANDIDATES[active_size_names(names(ALL_INJURY_CANDIDATES))]
INJURY_LABELS <- c(pfvc = "PFVC (GLI 2012)", pfvc_age25 = "PFVC at age 25", pva = "Alveolar volume (GLI 2017)",
                   ptlc = "TLC (GLI 2021)")
# the generator's name for each candidate as the planted truth (causal_generator.R)
INJURY_GENERATOR <- c(pfvc = "gli", pfvc_age25 = "age25", pva = "va", ptlc = "tlc")
# its confounding index with exactly that candidate's demographic proportions
INJURY_INDEX <- c(pfvc = "gli", pfvc_age25 = "gli_age25", pva = "va", ptlc = "tlc")

# The outcomes. control: the no-support cohort has the outcome, so the control and
# within-person designs (and PR #52's decision rule) can be fitted. sign: direction of
# injury. simulate: the planted-truth generator is calibrated to it (injury_sim.R).
INJURY_OUTCOMES <- tibble::tribble(
  ~marker,       ~sign, ~control, ~family,    ~simulate, ~label,
  "platelets",   -1,    TRUE,     "gaussian", TRUE,      "Platelets (log)",
  "creatinine",  +1,    TRUE,     "gaussian", TRUE,      "Creatinine (log)",
  "pressor_dose", +1,   TRUE,     "poisson",  FALSE,     "Vasopressor dose (log mean, zeros kept)",
  "pressor_any", +1,    TRUE,     "gaussian", FALSE,     "Any vasopressor (linear probability)",
  "osi",         +1,    FALSE,    "gaussian", TRUE,      "Oxygen saturation index (log)",
  "co2",         +1,    FALSE,    "gaussian", TRUE,      "CO2 clearance, log(VE x PaCO2)",
  "compliance",  -1,    FALSE,    "gaussian", TRUE,      "Compliance over time, log(VT / driving pressure)")

# designs: with a control (the rule's designs) and on the ventilator only
INJURY_DESIGNS_CONTROL <- c("unadjusted", "adjusted", "control_did", "within_onoff", "off_reversal",
                            "free_age", "free_age_did", "free_sex_did", "free_race_did", "free_height_did")
INJURY_DESIGNS_VENT <- c("unadjusted", "adjusted", "free_age", "free_sex", "free_race", "free_height")
# the designs the two-term model and the pairwise comparison are read on
INJURY_TWOTERM_DESIGNS_CONTROL <- c("unadjusted", "control_did", "free_age_did")
INJURY_TWOTERM_DESIGNS_VENT <- c("unadjusted", "free_age")
injury_designs <- function(marker, vtpbw = TRUE, set = c("all", "twoterm")) {
  set <- match.arg(set)
  ctrl <- INJURY_OUTCOMES$control[INJURY_OUTCOMES$marker == marker]
  keep <- if (set == "all") { if (ctrl) INJURY_DESIGNS_CONTROL else INJURY_DESIGNS_VENT } else
    { if (ctrl) INJURY_TWOTERM_DESIGNS_CONTROL else INJURY_TWOTERM_DESIGNS_VENT }
  causal_designs(vtpbw) %>% dplyr::filter(design %in% keep)
}

# The patients with lambda set to one candidate (centred on the ventilated), keeping
# only those for whom it is defined (TLC stops at 80: the valid range).
with_alt <- function(patients, alt) {
  x <- patients[[INJURY_CANDIDATES[[alt]]]]
  out <- patients[!is.na(x), , drop = FALSE]
  out$ldisc <- out[[INJURY_CANDIDATES[[alt]]]] - mean(out[[INJURY_CANDIDATES[[alt]]]][out$vent == 1])
  out
}

# ---- The two-term slope ------------------------------------------------------------
twoterm_design <- function(design) {
  design$formula <- gsub("\\bldisc\\b", "(lpbw + ldisc)", design$formula)
  design
}
fit_twoterm <- function(design, patients, panel, family = "gaussian", column = "y") {
  dname <- design$design; has_dose <- grepl("lv_on", design$formula)
  na <- tibble::tibble(design = dname, n_patients = NA_integer_, b1 = NA_real_, se_b1 = NA_real_, b2 = NA_real_,
                       se_b2 = NA_real_, b1_vtpbw = NA_real_, se_b1_vtpbw = NA_real_, g = NA_real_, p_b1 = NA_real_,
                       p_b2 = NA_real_, dose = has_dose)
  dd <- twoterm_design(design)
  prep <- tryCatch(prepare_design(dd, patients, panel, raw = family == "poisson"), error = function(e) list(ok = FALSE))
  if (!isTRUE(prep$ok)) return(na)
  fit <- fit_coefs(prep, align_outcome(prep, panel, column), family)
  if (is.null(fit)) return(na)
  nm <- names(fit$beta); key <- sorted_term(nm)
  pos <- function(term) { w <- which(key == sorted_term(term)); if (length(w) == 1) w else NA_integer_ }
  kd <- pos(design$target); kc <- pos(sub("ldisc", "lpbw", design$target, fixed = TRUE)); kg <- pos("lv_on")
  if (is.na(kd) || is.na(kc)) return(na)
  b <- fit$beta; V <- fit$V
  lin <- function(w) { idx <- which(w != 0); est <- sum(w[idx] * b[idx]); se <- sqrt(as.numeric(t(w[idx]) %*% V[idx, idx, drop = FALSE] %*% w[idx])); c(est, se) }
  w <- numeric(length(b))
  w2 <- w; w2[kd] <- -1                                         # b2 = -d
  wv <- w; wv[kc] <- 1; wv[kd] <- 1                             # b1 (VT/PBW form, or no dose) = c + d
  w1 <- wv; if (!is.na(kg)) w1[kg] <- -1                        # b1 (log VT form) = c + d - g
  r2 <- lin(w2); r1 <- lin(w1); rv <- lin(wv)
  tibble::tibble(design = dname, n_patients = prep$n_patients, b1 = r1[1], se_b1 = r1[2], b2 = r2[1], se_b2 = r2[2],
                 b1_vtpbw = rv[1], se_b1_vtpbw = rv[2], g = if (is.na(kg)) NA_real_ else b[[kg]],
                 p_b1 = 2 * stats::pnorm(-abs(r1[1] / r1[2])), p_b2 = 2 * stats::pnorm(-abs(r2[1] / r2[2])),
                 dose = !is.na(kg))
}

# ---- Head-to-head in the slope (SURROGATE_PLAN.md amendment 1) -----------------------
# Two alternatives in one slope model: lpbw + lambda_i + lambda_j, so
#   b0 log PBW + bi log alt_i + bj log alt_j  with  bi = -coef(lambda_i), bj = -coef(lambda_j).
# i "adds" when bi != 0. A pair whose lambda difference has less than IDENTIFIABLE_SD
# left beside log PBW (and the design's freed input) is not identifiable.
H2H_FLOOR <- 0.02
fit_h2h_slope <- function(design, patients, panel, alt_i, alt_j, family = "gaussian", column = "y") {
  dname <- design$design
  out <- tibble::tibble(design = dname, alt_i = alt_i, alt_j = alt_j, b_i = NA_real_, se_i = NA_real_,
                        b_j = NA_real_, se_j = NA_real_, p_i_adds = NA_real_, p_j_adds = NA_real_,
                        pair_sd = NA_real_, verdict = NA_character_)
  ci <- INJURY_CANDIDATES[[alt_i]]; cj <- INJURY_CANDIDATES[[alt_j]]
  pats <- patients[!is.na(patients[[ci]]) & !is.na(patients[[cj]]), , drop = FALSE]
  v <- pats$vent == 1
  pats$lam_i <- pats[[ci]] - mean(pats[[ci]][v]); pats$lam_j <- pats[[cj]] - mean(pats[[cj]][v])
  free <- regmatches(design$formula, regexpr("splines::ns\\(age10, 4\\)|sex_category|race_category|splines::ns\\(height_cm, 3\\)", design$formula))
  rhs <- paste(c("lpbw", free), collapse = " + ")
  pd <- data.frame(diff = (pats$lam_i - pats$lam_j)[v], pats[v, , drop = FALSE])
  out$pair_sd <- stats::sd(stats::resid(stats::lm(stats::as.formula(paste("diff ~", rhs)), data = pd)))
  dd <- design
  dd$formula <- gsub("\\bldisc\\b", "(lpbw + lam_i + lam_j)", design$formula)
  dd$target <- sub("ldisc", "lam_i", design$target, fixed = TRUE)
  prep <- tryCatch(prepare_design(dd, pats, panel, raw = family == "poisson"), error = function(e) list(ok = FALSE))
  if (!isTRUE(prep$ok)) return(out)
  fit <- fit_coefs(prep, align_outcome(prep, panel, column), family)
  if (is.null(fit)) return(out)
  key <- sorted_term(names(fit$beta))
  ki <- which(key == sorted_term(dd$target)); kj <- which(key == sorted_term(sub("lam_i", "lam_j", dd$target, fixed = TRUE)))
  if (length(ki) != 1 || length(kj) != 1) return(out)
  bi <- -fit$beta[[ki]]; bj <- -fit$beta[[kj]]; si <- sqrt(fit$V[ki, ki]); sj <- sqrt(fit$V[kj, kj])
  pi <- 2 * stats::pnorm(-abs(bi / si)); pj <- 2 * stats::pnorm(-abs(bj / sj))
  out$b_i <- bi; out$se_i <- si; out$b_j <- bj; out$se_j <- sj; out$p_i_adds <- pi; out$p_j_adds <- pj
  out$verdict <- if (out$pair_sd < H2H_FLOOR) "not identifiable" else
    dplyr::case_when(pi < 0.05 & pj >= 0.05 ~ "i preferred", pj < 0.05 & pi >= 0.05 ~ "j preferred",
                     pi < 0.05 & pj < 0.05 ~ "both add", TRUE ~ "not separable")
  out
}
injury_pairs <- function() utils::combn(names(INJURY_CANDIDATES), 2, simplify = FALSE)

# ---- New outcome panels -------------------------------------------------------------
# CO2 clearance: log(VE x PaCO2), the bin median, on the ventilator. Each arterial
# PaCO2 is paired with the nearest charted minute ventilation within an hour. The
# published ventilatory ratio divides by PBW and is not used.
load_co2_panel <- function(config, patients, complete = TRUE) {
  bin <- PRESSOR_BIN_H / 24
  vent <- patients %>% dplyr::filter(vent == 1) %>% dplyr::select(id, t0, t_off_d)
  ve <- read_parquet(file.path(config$output_dir, "resp_support_waterfall_clean.parquet"),
                     col_select = c("hospitalization_id", "recorded_dttm", "minute_vent_obs")) %>%
    dplyr::rename(id = hospitalization_id) %>%
    dplyr::filter(id %in% vent$id, !is.na(minute_vent_obs), minute_vent_obs > 0, minute_vent_obs < 40) %>%
    dplyr::transmute(id, s = as.numeric(recorded_dttm), ve = minute_vent_obs, s_ve = s)
  labs <- read_parquet(file.path(config$output_dir, "cohort_labs_clean.parquet"))
  value <- intersect(c("lab_value_numeric", "lab_value"), names(labs))[1]
  pc <- labs %>% dplyr::filter(lab_category == "pco2_arterial", hospitalization_id %in% vent$id) %>%
    dplyr::transmute(id = hospitalization_id, s = as.numeric(lab_result_dttm), paco2 = suppressWarnings(as.numeric(.data[[value]]))) %>%
    dplyr::filter(is.finite(paco2), paco2 > 10, paco2 < 150)
  ve <- data.table::as.data.table(ve); pc <- data.table::as.data.table(pc)
  data.table::setkeyv(ve, c("id", "s")); data.table::setkeyv(pc, c("id", "s"))
  pts <- ve[pc, roll = "nearest", on = c("id", "s")]
  tibble::as_tibble(pts) %>% dplyr::filter(!is.na(ve), abs(s - s_ve) <= 3600) %>%
    dplyr::inner_join(vent, by = "id") %>%
    dplyr::mutate(t = (s - as.numeric(t0)) / 86400, phase = phase_of(t, 1, t_off_d)) %>%
    dplyr::filter(phase == "on") %>%
    dplyr::group_by(id, phase, k = floor(t / bin)) %>%
    dplyr::summarise(t = (k[1] + 0.5) * bin, y = log(stats::median(ve * paco2)), .groups = "drop") %>%
    dplyr::select(id, phase, t, y) %>% complete_phases(complete) %>% dplyr::arrange(id, phase, t)
}
# Compliance over time: log(VT / (plateau - PEEP)), the bin median, on the ventilator,
# at the rows with a charted plateau and the set VT and PEEP in force.
load_compliance_panel <- function(config, patients, complete = TRUE) {
  bin <- PRESSOR_BIN_H / 24
  vent <- patients %>% dplyr::filter(vent == 1) %>% dplyr::select(id, t0, t_off_d)
  read_parquet(file.path(config$output_dir, "resp_support_waterfall_clean.parquet"),
               col_select = c("hospitalization_id", "recorded_dttm", "tidal_volume_set", "plateau_pressure_obs", "peep_set")) %>%
    dplyr::rename(id = hospitalization_id) %>%
    dplyr::filter(id %in% vent$id, !is.na(plateau_pressure_obs), !is.na(tidal_volume_set), !is.na(peep_set),
                  tidal_volume_set >= 200, tidal_volume_set <= 1000, plateau_pressure_obs > peep_set, plateau_pressure_obs <= 60) %>%
    dplyr::inner_join(vent, by = "id") %>%
    dplyr::mutate(t = as.numeric(difftime(recorded_dttm, t0, units = "days")), phase = phase_of(t, 1, t_off_d),
                  crs = tidal_volume_set / (plateau_pressure_obs - peep_set)) %>%
    dplyr::filter(phase == "on", is.finite(crs), crs > 2, crs < 200) %>%
    dplyr::group_by(id, phase, k = floor(t / bin)) %>%
    dplyr::summarise(t = (k[1] + 0.5) * bin, y = log(stats::median(crs)), .groups = "drop") %>%
    dplyr::select(id, phase, t, y) %>% complete_phases(complete) %>% dplyr::arrange(id, phase, t)
}
load_injury_outcome <- function(config, patients, marker, complete = TRUE) {
  switch(marker,
         co2 = load_co2_panel(config, patients, complete),
         compliance = load_compliance_panel(config, patients, complete),
         load_causal_outcome(config, patients, marker, complete))
}

# ---- One outcome at one site (the same code for real and synthetic sites) ---------
# Returns:
#   designs   each design's lambda gradient on each candidate, VT held and dropped
#   rule      PR #52's decision rule per candidate (outcomes with a control only)
#   twoterm   b1 and b2 per candidate and two-term design, VT held and dropped
#   h2h       every pair of candidates in one slope model (VT held)
analyse_injury_outcome <- function(patients, panel, marker, column = "y") {
  m <- INJURY_OUTCOMES[INJURY_OUTCOMES$marker == marker, ]
  fam <- m$family; sign <- m$sign
  des <- list(held = injury_designs(marker, TRUE), dropped = injury_designs(marker, FALSE))
  two <- list(held = injury_designs(marker, TRUE, "twoterm"), dropped = injury_designs(marker, FALSE, "twoterm"))
  designs <- list(); rule <- list(); twoterm <- list(); h2h <- list()
  for (a in names(INJURY_CANDIDATES)) {
    pa <- with_alt(patients, a)
    fits <- lapply(names(des), function(v) {
      ds <- des[[v]]
      dplyr::bind_rows(lapply(seq_len(nrow(ds)), function(i) {
        prep <- prepare_design(ds[i, ], pa, panel, raw = fam == "poisson")
        fit_design(prep, if (prep$ok) align_outcome(prep, panel, column) else NULL, fam) %>%
          dplyr::mutate(n_patients = prep$n_patients)
      })) %>% dplyr::mutate(vtpbw = v)
    })
    names(fits) <- names(des)
    designs[[a]] <- dplyr::bind_rows(fits) %>% dplyr::mutate(alt = a, .before = 1)
    if (m$control) {
      r <- triangulation_supports_both(fits$held, fits$dropped, sign)
      rule[[a]] <- tibble::tibble(alt = a, rule = names(r), supports = unname(r))
    }
    twoterm[[a]] <- dplyr::bind_rows(lapply(names(two), function(v) dplyr::bind_rows(lapply(seq_len(nrow(two[[v]])), function(i)
      fit_twoterm(two[[v]][i, ], pa, panel, fam, column))) %>% dplyr::mutate(vtpbw = v))) %>% dplyr::mutate(alt = a, .before = 1)
  }
  for (i in seq_len(nrow(two$held))) for (pp in injury_pairs())
    h2h[[length(h2h) + 1]] <- fit_h2h_slope(two$held[i, ], patients, panel, pp[1], pp[2], fam, column)
  list(designs = dplyr::bind_rows(designs) %>% dplyr::mutate(marker = marker, .before = 1),
       rule = dplyr::bind_rows(rule) %>% dplyr::mutate(marker = marker, .before = 1),
       twoterm = dplyr::bind_rows(twoterm) %>% dplyr::mutate(marker = marker, .before = 1),
       h2h = dplyr::bind_rows(h2h) %>% dplyr::mutate(marker = marker, .before = 1))
}

# ---- AKI: the two-term exposure on the illness-death hazards ------------------------
# causal_illness_death.R's states (AKI = KDIGO stage 2 or worse, or RRT started; death
# with and without it), with the two-term slope's terms on each transition's log hazard
# (Cox, the cohort a stratum). Strain raises the AKI hazard: with alt the truth and log
# VT held, b2 = -beta_h and b1 = 0 on the AKI transition (beta_h > 0).
INJURY_AKI_DESIGNS <- c("unadjusted", "control_did", "free_age_did")
INJURY_AKI_TRANSITIONS <- c("injury", "death without injury")
fit_aki_twoterm <- function(design, states, transition = "injury") {
  dname <- design$design
  out <- tibble::tibble(design = dname, transition = transition, n_patients = NA_integer_, n_events = NA_integer_,
                        b1 = NA_real_, se_b1 = NA_real_, b2 = NA_real_, se_b2 = NA_real_, b1_vtpbw = NA_real_, se_b1_vtpbw = NA_real_)
  states$lv_on <- states$lv0; states$on <- 1
  arms <- design$arms[[1]]
  d <- transition_rows(states[states$arm %in% arms, , drop = FALSE], transition)
  out$n_patients <- nrow(d); out$n_events <- sum(d$event)
  if (any(table(factor(d$arm[d$event == 1], levels = arms)) < MIN_EVENTS)) return(out)
  dd <- twoterm_design(design)
  rhs <- update(as.formula(dd$formula), ~ . - vent)
  form <- as.formula(paste("survival::Surv(start, stop, event) ~", paste(deparse(rhs[[2]], width.cutoff = 500), collapse = " "),
                           "+ survival::strata(vent)"))
  fit <- tryCatch(suppressWarnings(survival::coxph(form, data = d, ties = "efron")), error = function(e) NULL)
  if (is.null(fit)) return(out)
  b <- stats::coef(fit); V <- stats::vcov(fit); key <- sorted_term(names(b))
  pos <- function(term) { w <- which(key == sorted_term(term)); if (length(w) == 1 && !is.na(b[[w]])) w else NA_integer_ }
  kd <- pos(design$target); kc <- pos(sub("ldisc", "lpbw", design$target, fixed = TRUE)); kg <- pos("lv_on")
  if (is.na(kd) || is.na(kc)) return(out)
  lin <- function(w) { idx <- which(w != 0); c(sum(w[idx] * b[idx]), sqrt(as.numeric(t(w[idx]) %*% V[idx, idx, drop = FALSE] %*% w[idx]))) }
  w <- numeric(length(b)); w2 <- w; w2[kd] <- -1; wv <- w; wv[kc] <- 1; wv[kd] <- 1; w1 <- wv; if (!is.na(kg)) w1[kg] <- -1
  r2 <- lin(w2); r1 <- lin(w1); rv <- lin(wv)
  out$b1 <- r1[1]; out$se_b1 <- r1[2]; out$b2 <- r2[1]; out$se_b2 <- r2[2]; out$b1_vtpbw <- rv[1]; out$se_b1_vtpbw <- rv[2]
  out
}
analyse_aki <- function(patients, states) {
  dplyr::bind_rows(lapply(c(held = TRUE, dropped = FALSE), function(v) {
    ds <- causal_designs(v) %>% dplyr::filter(design %in% INJURY_AKI_DESIGNS)
    dplyr::bind_rows(lapply(names(INJURY_CANDIDATES), function(a) {
      st <- with_alt(states, a)
      dplyr::bind_rows(lapply(seq_len(nrow(ds)), function(i) dplyr::bind_rows(lapply(INJURY_AKI_TRANSITIONS, function(tr)
        fit_aki_twoterm(ds[i, ], st, tr))))) %>% dplyr::mutate(alt = a, .before = 1)
    })) %>% dplyr::mutate(vtpbw = if (v) "held" else "dropped")
  }))
}

# ---- Before and after intubation (09_pre_post_intubation.R) ---------------------------
# The within-patient negative control. Lung size can act through strain only once the
# ventilator is on, so it should not predict how a marker moves in the days before
# intubation. Each ventilated patient's slope of the marker is read twice, in the pre
# phase ([-PRE_DAYS, 0) days from the first invasive-ventilation record) and in the on
# phase ([0, min(extubation, ON_DAYS))), within patient-phase as every design here is:
#     slope = on * (severity + adjustment + exposure) + lv_on
# so the exposure's coefficient is its pre-intubation gradient, and on:exposure is how
# much the gradient changes at intubation (the estimate). Only patients with both phases
# (two measurements at least MIN_SPAN_D apart in each) enter.
# Exposures, as the joint models' two forms, both per log unit of a SMALLER predicted lung:
#   twoterm_pfvc   ldisc = log(PBW / PFVC) beside log PBW (lpbw): at a fixed PBW
#   pfvc           lsmall = -log PFVC (centred), with no PBW term: PFVC alone
PREPOST_FORMS <- c(twoterm_pfvc = "ldisc", pfvc = "lsmall")
PREPOST_FORM_LABELS <- c(twoterm_pfvc = "PBW/PFVC at a fixed PBW", pfvc = "PFVC alone")
PREPOST_ADJ <- c(severity = "", severity_age = "splines::ns(age10, 4)", severity_sex = "sex_category",
                 severity_race = "race_category", severity_height = "splines::ns(height_cm, 3)")
PREPOST_SEVERITY <- "sofa_z + sf_z"    # index SOFA and S/F, as the slopes of 06
prepost_arms <- function(form) setdiff(names(PREPOST_ADJ), if (form != "pfvc") "severity_height")
# The windows after intubation. Primary: as long as the window before (PRE_DAYS, 72 h),
# so the two slopes cover stretches of the same length; a 7-day slope averages the
# steep first days with a later plateau or recovery. Sensitivity: to extubation or
# ON_DAYS (day 7), the window of 06 and the joint models. Either ends at extubation.
PREPOST_WINDOWS <- c(matched = PRE_DAYS, to_day7 = ON_DAYS)
prepost_window_label <- function(w) if (w == "matched")
  sprintf("%g h before and %g h after intubation (primary)", 24 * PRE_DAYS, 24 * PRE_DAYS) else
  sprintf("%g h before intubation, to day %g after (sensitivity)", 24 * PRE_DAYS, ON_DAYS)
# a panel cut to one window after intubation: on-phase rows from t = 0 to the window's
# end (a pressor bin counts by its midpoint, so a whole bin inside it), then each
# patient-phase checked again for two measurements MIN_SPAN_D apart
prepost_window_panel <- function(panel, window) {
  d <- PREPOST_WINDOWS[[window]]
  complete_phases(panel[panel$phase != "on" | panel$t < d, , drop = FALSE])
}
with_lsmall <- function(patients) {
  lp <- log(patients$pfvc)
  patients$lsmall <- -(lp - mean(lp[patients$vent == 1], na.rm = TRUE))
  patients
}
# One marker, exposure form and adjustment: the gradient before intubation, on the
# ventilator, and the change between them, each in the direction of injury (sign: the
# marker's injury direction) per log unit of a smaller predicted lung.
fit_prepost <- function(patients, panel, form, arm, family = "gaussian", sign = 1, vtpbw = TRUE) {
  x <- PREPOST_FORMS[[form]]
  expo <- if (form == "twoterm_pfvc") "lpbw + ldisc" else "lsmall"
  rhs <- paste(c(PREPOST_SEVERITY, if (nzchar(PREPOST_ADJ[[arm]])) PREPOST_ADJ[[arm]], expo), collapse = " + ")
  design <- tibble::tibble(design = paste(form, arm), arms = list("ventilated"), phases = list(c("pre", "on")),
                           formula = paste0("~ on * (", rhs, ")", if (vtpbw) " + lv_on" else ""),
                           target = paste0("on:", x), sign = 1, fails_if = "")
  na <- tibble::tibble(form = form, adjustment = arm, n_patients = NA_integer_, n_obs = NA_integer_,
                       period = c("before intubation", "on the ventilator", "change at intubation"),
                       estimate = NA_real_, se = NA_real_)
  prep <- tryCatch(prepare_design(design, patients, panel, raw = family == "poisson"), error = function(e) list(ok = FALSE))
  if (!isTRUE(prep$ok)) { if (!is.null(prep$n_patients)) na$n_patients <- prep$n_patients; return(na) }
  fit <- fit_coefs(prep, align_outcome(prep, panel), family)
  na$n_patients <- prep$n_patients; na$n_obs <- prep$n_obs
  if (is.null(fit)) return(na)
  key <- sorted_term(names(fit$beta))
  kx <- which(key == sorted_term(x)); kd <- which(key == sorted_term(design$target))
  if (length(kx) != 1 || length(kd) != 1) return(na)
  b <- fit$beta; V <- fit$V
  na$estimate <- sign * c(b[[kx]], b[[kx]] + b[[kd]], b[[kd]])
  na$se <- sqrt(c(V[kx, kx], V[kx, kx] + V[kd, kd] + 2 * V[kx, kd], V[kd, kd]))
  na
}
# How many ventilated patients each marker can use: a pre phase (two values at least
# MIN_SPAN_D apart before intubation), an on phase, both, and (vasopressor dose) a pre
# phase with any dose above zero, the only pre phases its conditional model reads.
prepost_coverage <- function(patients, panel, marker) {
  v <- patients$id[patients$vent == 1]
  p <- panel[panel$id %in% v, , drop = FALSE]
  ids <- function(ph) unique(p$id[p$phase == ph])
  pre <- ids("pre"); on <- ids("on")
  pos_pre <- unique(p$id[p$phase == "pre" & p$y > 0])
  tibble::tibble(marker = marker, n_ventilated = length(v), n_pre = length(pre), n_on = length(on),
                 n_both = length(intersect(pre, on)),
                 n_both_pre_nonzero = if (marker == "pressor_dose") length(intersect(intersect(pre, on), pos_pre)) else NA_integer_,
                 n_pre_measurements = sum(p$phase == "pre"),
                 pre_days = PRE_DAYS)
}
