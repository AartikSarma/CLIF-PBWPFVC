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

# ---- Before and after intubation: precision ------------------------------------------
# The smallest true effect a two-sided 5% test finds with 80% power at this standard
# error. A flat pre-intubation gradient is evidence only against gradients larger than it.
mde80 <- function(se) (stats::qnorm(0.975) + stats::qnorm(0.80)) * se

# ---- The day-by-day profile (09) ------------------------------------------------------
# fit_prepost() compares two slopes and needs two measurements in each period. The
# profile reads the same question one day at a time from every ventilated patient with a
# measurement in each period:
#     y_ij = a_i + day + day * (severity + adjustment + exposure) + on-ventilator day * lv0
# with one intercept per patient (a_i, so everything fixed about a patient drops out),
# days cut at whole 24 h from intubation, and the last 24 h before intubation (day -1) as
# the reference. The exposure's coefficient on day d is how much further apart patients
# with a smaller and a larger predicted lung are on day d than on day -1, toward injury,
# per log unit. Under strain the days before -1 are flat and the gap grows from day 0.
# Least squares (vasopressor dose: conditional Poisson, one intercept per patient), with
# standard errors clustered by patient. Rows returned:
#   day             one per day except the reference
#   mean on the ventilator   the mean of the coefficients of days 0 to ON_DAYS - 1
#   and on every row p_pretrend, the Wald test that the days before -1 are all zero
# It does not separate strain from an illness that steepens at intubation: that is what
# the comparison event below is for.
PROFILE_REF <- -1L
# group = 0 reads the comparison-event patients instead, and severity names the severity terms.
fit_prepost_profile <- function(patients, panel, form, arm, family = "gaussian", sign = 1, vtpbw = TRUE,
                                group = 1, severity = PREPOST_SEVERITY) {
  x <- PREPOST_FORMS[[form]]
  days <- setdiff(seq(-ceiling(PRE_DAYS), ceiling(ON_DAYS) - 1L), PROFILE_REF)
  out <- tibble::tibble(form = form, adjustment = arm, day = c(days, NA_integer_),
                        summary = c(rep("day", length(days)), "mean on the ventilator"),
                        estimate = NA_real_, se = NA_real_, p_pretrend = NA_real_, n_patients = NA_integer_, n_obs = NA_integer_,
                        n_patients_day = NA_integer_)
  pats <- patients[patients$vent == group, , drop = FALSE]; vtpbw <- vtpbw && group == 1
  p <- panel[panel$id %in% pats$id & panel$phase %in% c("pre", "on"), , drop = FALSE]
  has_both <- intersect(unique(p$id[p$phase == "pre"]), unique(p$id[p$phase == "on"]))
  p <- p[p$id %in% has_both, , drop = FALSE]
  if (length(has_both) < MIN_PATIENTS) { out$n_patients <- length(has_both); return(out) }
  i <- match(p$id, pats$id)
  rhs <- paste(c(severity, if (nzchar(PREPOST_ADJ[[arm]])) PREPOST_ADJ[[arm]],
                 if (form == "twoterm_pfvc") "lpbw + ldisc" else "lsmall"), collapse = " + ")
  C <- stats::model.matrix(stats::as.formula(paste("~", rhs)), data = pats)[i, , drop = FALSE]
  if (vtpbw) C <- cbind(C, lv0 = pats$lv0[i])
  day <- pmax(floor(p$t), min(days))
  # patients with a value on each day (the reference day's count is not a row)
  out$n_patients_day[seq_along(days)] <- vapply(days, function(d) length(unique(p$id[day == d])), integer(1))
  X <- do.call(cbind, lapply(days, function(d) {
    keep <- if (d < 0) colnames(C) != "lv0" else rep(TRUE, ncol(C))
    M <- C[, keep, drop = FALSE] * (day == d); colnames(M) <- paste0("d", d, "|", colnames(M)); M }))
  g <- match(i, unique(i)); n_g <- tabulate(g)
  centre <- function(m) m - (rowsum(m, g, reorder = TRUE) / n_g)[g, , drop = FALSE]
  Z <- centre(X); keep <- which(colSums(Z^2) > 1e-10); q <- qr(Z[, keep, drop = FALSE]); keep <- keep[q$pivot[seq_len(q$rank)]]
  Z <- Z[, keep, drop = FALSE]
  prep <- list(ok = TRUE, Z = Z, ZtZ_inv = solve(crossprod(Z)), centre = centre, cluster = g, group = g,
               Zraw = X[, keep, drop = FALSE], df_resid = nrow(Z) - ncol(Z) - max(g))
  fit <- tryCatch(fit_coefs(prep, p$y, family), error = function(e) NULL)
  out$n_patients <- length(has_both); out$n_obs <- nrow(p)
  if (is.null(fit)) return(out)
  k <- match(paste0("d", days, "|", x), names(fit$beta)); ok <- !is.na(k)
  out$estimate[seq_along(days)[ok]] <- sign * fit$beta[k[ok]]
  out$se[seq_along(days)[ok]] <- sqrt(diag(fit$V)[k[ok]])
  pre <- k[ok & days < 0]
  if (length(pre)) {
    w <- tryCatch(as.numeric(t(fit$beta[pre]) %*% solve(fit$V[pre, pre, drop = FALSE], fit$beta[pre])), error = function(e) NA_real_)
    out$p_pretrend <- stats::pchisq(w, length(pre), lower.tail = FALSE)
  }
  post <- k[days >= 0]
  if (!anyNA(post)) {
    out$estimate[nrow(out)] <- sign * mean(fit$beta[post])
    out$se[nrow(out)] <- sqrt(sum(fit$V[post, post]) / length(post)^2)
  }
  out
}

# ---- The comparison event: high-flow oxygen or NIV, never intubated (09) ---------------
# If the lung-size gradient steepens at intubation because the illness does, it should
# steepen too when other hypoxemic patients get worse and start high-flow nasal oxygen or
# non-invasive ventilation but are never intubated: the same demographics, a worsening
# illness, and no set tidal volume. The estimate is the change at intubation minus the
# change at that event. (NIV does deliver pressure, and HFNC patients can breathe hard, so
# a small gradient there is possible: subtracting it makes this contrast conservative.)
# Who: the never-intubated extraction (controls/nosupport/: an ICU stay, room air or nasal
# cannula before any advanced support, no invasive ventilation in the stay, in the raw
# record or in the cleaned one: waterfall_imv_ids), at the first
# COMPARISON_DEVICES row; SF below 315 at an SpO2 of 97 or less within 24 h of it (the
# ventilated cohort's gate); one stay per patient (the last); no patient of the ventilated
# cohort. CPAP is left out: it is often a home sleep-apnea device. t0 is the event;
# follow-up ends at the last such row, as it ends at extubation for the ventilated.
# Severity: SOFA is not scored for these stays, so both arms of this contrast are adjusted
# for S/F alone (sf_c: the ratio, standardised over both arms together).
# device names by CLIF version, as the waterfall stores them (lower case)
COMPARISON_DEVICES <- list("2.1" = c("high flow nc", "nippv"), "3.0" = c("hfnc", "nippv"))
load_comparison_event <- function(config, vent_patients) {
  dir <- file.path(config$output_dir, "controls", "nosupport")
  version <- as.character(config$clif_version)
  devices <- COMPARISON_DEVICES[[version]]
  if (is.null(devices)) stop("clif_version '", version, "': no device names for the comparison event; use one of ", paste(names(COMPARISON_DEVICES), collapse = ", "))
  need <- file.path(dir, c("cohort_demographics.parquet", "cohort_heights_clean.parquet", "cohort_vitals_clean.parquet", "resp_support_waterfall_clean.parquet"))
  if (!all(file.exists(need))) stop("no never-intubated extraction in ", dir, ": run code/01_build_cohorts.R first")
  wf <- read_parquet(need[4], col_select = c("hospitalization_id", "recorded_dttm", "device_category", "fio2_set")) %>%
    dplyr::mutate(device_category = tolower(device_category))
  ev <- wf %>% dplyr::filter(device_category %in% devices) %>%
    dplyr::group_by(hospitalization_id) %>% dplyr::summarise(t0 = min(recorded_dttm), t_off = max(recorded_dttm), .groups = "drop")
  # a stay whose cleaned record shows invasive ventilation is not clearly never
  # intubated (waterfall_imv_ids, lib/causal_common.R): it leaves, and is counted
  drop_ids <- intersect(ev$hospitalization_id, waterfall_imv_ids(dir))
  ev <- ev[!ev$hospitalization_id %in% drop_ids, , drop = FALSE]
  # S/F after the event: each SpO2 (97 or less) with the last FiO2 of the 4 h before it
  fio2 <- data.table::as.data.table(wf %>% dplyr::filter(hospitalization_id %in% ev$hospitalization_id, !is.na(fio2_set), fio2_set > 0) %>%
                                      dplyr::transmute(id = hospitalization_id, s = as.numeric(recorded_dttm), fio2 = dplyr::if_else(fio2_set > 1, fio2_set / 100, fio2_set)))
  spo2 <- data.table::as.data.table(read_parquet(need[3]) %>%
    dplyr::filter(vital_category == "spo2", !is.na(vital_value), vital_value >= 50, vital_value <= 97) %>%
    dplyr::inner_join(ev, by = "hospitalization_id") %>%
    dplyr::filter(recorded_dttm >= t0, as.numeric(difftime(recorded_dttm, t0, units = "hours")) <= 24) %>%
    dplyr::transmute(id = hospitalization_id, s = as.numeric(recorded_dttm), spo2 = vital_value))
  data.table::setkeyv(fio2, c("id", "s")); data.table::setkeyv(spo2, c("id", "s"))
  sf <- tibble::as_tibble(fio2[spo2, roll = 4 * 3600, on = c("id", "s"), mult = "last"]) %>%
    dplyr::mutate(sf_ratio_raw = spo2 / fio2) %>% dplyr::filter(is.finite(sf_ratio_raw), sf_ratio_raw < 315) %>%
    dplyr::group_by(id) %>% dplyr::slice_min(s, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>% dplyr::select(id, sf_ratio_raw)
  days <- function(a, b) as.numeric(difftime(a, b, units = "days"))
  sex_code <- c(Male = 1, Female = 2); race_code <- c(WHITE = 1, BLACK = 2, OTHER = 5)     # rspiro's codes, as derive_variables.R
  read_parquet(need[1]) %>% dplyr::mutate(death_dttm = dplyr::if_else(deceased == 1 & is.na(death_dttm), discharge_dttm, death_dttm)) %>%
    dplyr::select(hospitalization_id, patient_id, admission_dttm, discharge_dttm, death_dttm, age_at_admission, sex_category, race_category) %>%
    dplyr::inner_join(ev, by = "hospitalization_id") %>%
    dplyr::inner_join(read_parquet(need[2]), by = "hospitalization_id") %>%
    dplyr::inner_join(sf, by = c("hospitalization_id" = "id")) %>%
    dplyr::filter(!patient_id %in% vent_patients$patient_id, sex_category %in% names(sex_code), race_category %in% names(race_code),
                  height_cm >= 150, height_cm <= 210, is.finite(age_at_admission)) %>%
    dplyr::group_by(patient_id) %>% dplyr::slice_max(admission_dttm, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
    dplyr::mutate(pbw = ifelse(sex_category == "Male", 50, 45.5) + 2.3 * (height_cm / 2.54 - 60),
                  pfvc = rspiro::pred_GLI(age = age_at_admission, height = height_cm / 100, gender = unname(sex_code[sex_category]),
                                          ethnicity = unname(race_code[race_category]), param = "FVC")) %>%
    dplyr::filter(is.finite(pfvc), pfvc > 0, pbw > 0) %>%
    dplyr::transmute(id = hospitalization_id, patient_id, arm = "HFNC or NIV", vent = 0, t0, t_off_d = days(t_off, t0),
                     stay_end_d = days(discharge_dttm, t0), death_d = days(death_dttm, t0),
                     pre_avail_d = pmin(pmax(days(t0, admission_dttm), 0), PRE_DAYS),
                     age10 = age_at_admission / 10, sex_category = factor(sex_category, levels = c("Male", "Female")),
                     race_category = factor(race_category, levels = c("WHITE", "BLACK", "OTHER")), height_cm, pbw, pfvc,
                     sf_ratio_raw, lv0 = 0) %>%
    structure(n_excluded_imv = length(drop_ids))
}
# the two arms in one patient table, every size term centred on the ventilated
with_comparison_event <- function(vent_patients, comparison) {
  v <- vent_patients[vent_patients$vent == 1, , drop = FALSE]
  keep <- intersect(names(comparison), names(v))
  d <- dplyr::bind_rows(v[keep], comparison[keep]); on <- d$vent == 1
  mid <- function(x) x - mean(x[on])
  d$lpbw <- mid(log(d$pbw)); d$ldisc <- mid(log(d$pbw / d$pfvc)); d$lsmall <- mid(-log(d$pfvc))
  d$sf_c <- as.numeric(scale(d$sf_ratio_raw))
  d
}
# the change at the comparison event, the change at intubation, and their difference, all
# from one model with S/F as the severity term in both arms
fit_prepost_comparison <- function(both, panel, form, arm, family = "gaussian", sign = 1, vtpbw = TRUE) {
  x <- PREPOST_FORMS[[form]]
  rhs <- paste(c("sf_c", if (nzchar(PREPOST_ADJ[[arm]])) PREPOST_ADJ[[arm]], if (form == "twoterm_pfvc") "lpbw + ldisc" else "lsmall"), collapse = " + ")
  out <- tibble::tibble(form = form, adjustment = arm,
                        quantity = c("change at intubation", "before HFNC or NIV", "change at HFNC or NIV", "difference in changes"),
                        estimate = NA_real_, se = NA_real_, n_ventilated = NA_integer_, n_comparison = NA_integer_)
  design <- tibble::tibble(design = "comparison", arms = list(c("ventilated", "HFNC or NIV")), phases = list(c("pre", "on")),
                           formula = paste0("~ on * vent * (", rhs, ")", if (vtpbw) " + lv_on" else ""), target = paste0("on:vent:", x), sign = 1, fails_if = "")
  ids <- function(a) { p <- panel[panel$id %in% both$id[both$arm == a], ]; length(intersect(p$id[p$phase == "pre"], p$id[p$phase == "on"])) }
  out$n_ventilated <- ids("ventilated"); out$n_comparison <- ids("HFNC or NIV")
  prep <- tryCatch(prepare_design(design, both, panel, raw = family == "poisson"), error = function(e) list(ok = FALSE))
  fit <- if (isTRUE(prep$ok)) fit_coefs(prep, align_outcome(prep, panel), family) else NULL
  if (is.null(fit)) return(out)
  pos <- function(term) match(sorted_term(term), sorted_term(names(fit$beta)))
  kp <- pos(x); kc <- pos(paste0("on:", x)); kd <- pos(design$target)
  if (anyNA(c(kp, kc, kd))) return(out)
  b <- fit$beta; V <- fit$V
  out$estimate <- sign * c(b[[kc]] + b[[kd]], b[[kp]], b[[kc]], b[[kd]])
  out$se <- sqrt(c(V[kc, kc] + V[kd, kd] + 2 * V[kc, kd], V[kp, kp], V[kc, kc], V[kd, kd]))
  out
}
# The same contrast from the day-by-day profiles, which read many more patients: the
# lung-size gap that opened after intubation (the mean over days 0 to ON_DAYS - 1, against
# the last 24 h before) minus the gap that opened after HFNC or NIV. The two groups share no
# patient, so the profiles are fitted apart and their variances add. It cancels a gradient
# that the illness has in both groups, whether steady or steepening at the event.
fit_profile_comparison <- function(both, panel, form, arm, family = "gaussian", sign = 1, vtpbw = TRUE) {
  full <- list(`1` = fit_prepost_profile(both, panel, form, arm, family, sign, vtpbw, 1, severity = "sf_c"),
               `0` = fit_prepost_profile(both, panel, form, arm, family, sign, vtpbw, 0, severity = "sf_c"))
  one <- function(group) { d <- full[[as.character(group)]]; d[d$summary != "day", , drop = FALSE] }
  v <- one(1); h <- one(0)
  # each group's day-by-day gaps (S/F as severity), kept for the by-site figure
  days <- dplyr::bind_rows(full[["1"]] %>% dplyr::mutate(group = "ventilated"), full[["0"]] %>% dplyr::mutate(group = "HFNC or NIV (never intubated)"))
  out <- tibble::tibble(form = form, adjustment = arm,
                 quantity = c("mean gap after intubation", "mean gap after HFNC or NIV", "difference in mean gaps"),
                 estimate = c(v$estimate, h$estimate, v$estimate - h$estimate), se = c(v$se, h$se, sqrt(v$se^2 + h$se^2)),
                 n_ventilated = v$n_patients, n_comparison = h$n_patients)
  structure(out, days = days)
}

# ---- Renal replacement in the before/after design (09) --------------------------------
# As the joint model (joint_model/panel.R, 21a): renal replacement is the first CRRT
# record or dialysis procedure of the stay (script 01's cohort_crrt and cohort_dialysis).
# Creatinine after it is the machine's, not the kidney's, so each patient's creatinine
# stops at its start, and a patient with ESRD has no creatinine at all. ESRD is
# lib/renal.R's definition (N18.6 or 585.6), read for `ids` from the site's
# hospital_diagnosis table; without that table, cohort_esrd's broader set stands in and
# a message says so. Both extractions are read (ventilated and never intubated). A site
# without a table has no record of that kind.
load_rrt_records <- function(config, ids = NULL) {
  dirs <- c(config$output_dir, file.path(config$output_dir, "controls", "nosupport"))
  read_all <- function(file, cols) purrr::map_dfr(dirs, function(d) {
    f <- file.path(d, file); if (file.exists(f)) read_parquet(f, col_select = dplyr::all_of(cols)) else NULL })
  start <- read_all("cohort_crrt.parquet", c("hospitalization_id", "recorded_dttm")) %>%
    dplyr::bind_rows(read_all("cohort_dialysis.parquet", c("hospitalization_id", "recorded_dttm")))
  start <- if (nrow(start)) start %>% dplyr::filter(!is.na(recorded_dttm)) %>% dplyr::group_by(id = hospitalization_id) %>%
    dplyr::summarise(rrt_start = min(recorded_dttm), .groups = "drop") else tibble::tibble(id = character(), rrt_start = as.POSIXct(character()))
  esrd <- if (!is.null(ids)) read_esrd_ids(config, ids) else NULL
  if (is.null(esrd)) {
    message("  ESRD: no hospital_diagnosis table read; cohort_esrd's broader codes (N18.5, N18.6, Z99.2 and ICD-9) stand in")
    esrd <- read_all("cohort_esrd.parquet", "hospitalization_id")
    esrd <- if (nrow(esrd)) esrd$hospitalization_id else character()
  }
  list(start = start, esrd = unique(as.character(esrd)))
}
# A creatinine panel (id, phase, t days from the patient's t0, y) cut at renal replacement:
# rows at or after its start leave, and ESRD patients leave. complete_phases() runs again,
# since a cut can leave a phase with one measurement. The counts ride along as attributes,
# per group (vent 1 / 0): ESRD patients left out, and patients whose creatinine stopped early.
cut_at_rrt <- function(panel, patients, rrt, complete = TRUE) {
  pats <- patients[, c("id", "vent", "t0")]
  s <- dplyr::inner_join(rrt$start, pats, by = "id") %>%
    dplyr::transmute(id, t_rrt = as.numeric(difftime(rrt_start, t0, units = "days")))
  p <- dplyr::left_join(panel, s, by = "id")
  esrd <- p$id %in% rrt$esrd
  late <- !esrd & !is.na(p$t_rrt) & p$t >= p$t_rrt
  vent_of <- function(ids) pats$vent[match(unique(ids), pats$id)]
  counts <- function(ids, g) sum(vent_of(ids) == g)
  out <- p[!esrd & !late, setdiff(names(p), "t_rrt"), drop = FALSE] %>% complete_phases(complete)
  structure(out, n_esrd = c(vent = counts(p$id[esrd], 1), comparison = counts(p$id[esrd], 0)),
            n_cut = c(vent = counts(p$id[late], 1), comparison = counts(p$id[late], 0)))
}

# ---- Is the post-event change a matter of the pre-event level? (09) -------------------
# The day-by-day model gives each patient their own intercept, so differences in the level
# of a marker before the event never show. This check shows them, and asks whether the
# change after the event depends on them. For the ventilated (event: intubation) and the
# never intubated (event: HFNC or NIV) apart, per 0.1 log units of a smaller predicted lung:
#   level, last 24 h          the lung-size gap in the log marker in the 24 h before the event
#   level, days -3 to -2      the same, 72 to 24 h before
#   change, by baseline       the mean gap of days 0 to 6 against day -1 (the profile's summary),
#                             within strata of the days -3 to -2 level. That baseline is not the
#                             reference day, so a stratum cut on it builds in less regression to
#                             the mean than a cut on day -1 would
#   change, all with baseline the same, every patient with a days -3 to -2 level, unstratified
#   change + baseline x day   sensitivity: the profile with that baseline's own term on every
#                             day. It conditions on values the pre-event days are read from,
#                             so its pre-event days are flat by construction; read days 0 to 6
# The level gaps are least squares, one row per patient (mean log value in the window), with
# HC1 standard errors. "difference" rows are ventilated minus never intubated. Sign as the
# profile's: toward injury (creatinine up, platelets down).
BASELINE_STRATA <- list(creatinine = c(0, 1, 1.5, Inf), platelets = c(0, 150, 300, Inf))
BASELINE_WINDOWS <- list(`level, last 24 h` = c(-1, 0), `level, days -3 to -2` = c(-3, -1))
baseline_levels <- function(panel) {
  lv <- function(w) panel[panel$t >= w[1] & panel$t < w[2], c("id", "y")] %>%
    dplyr::group_by(id) %>% dplyr::summarise(y = mean(y), .groups = "drop")
  list(b1 = lv(BASELINE_WINDOWS[[1]]), b32 = lv(BASELINE_WINDOWS[[2]]))
}
prepost_baseline_check <- function(both, panel, form, arm, marker, sign = 1, family = "gaussian", vtpbw = TRUE) {
  x <- PREPOST_FORMS[[form]]
  rhs <- paste(c("sf_c", if (nzchar(PREPOST_ADJ[[arm]])) PREPOST_ADJ[[arm]], if (form == "twoterm_pfvc") "lpbw + ldisc" else "lsmall"), collapse = " + ")
  G <- c(`1` = "ventilated", `0` = "HFNC or NIV (never intubated)")
  row <- function(part, group, est, se, n, stratum = NA_character_)
    tibble::tibble(form = form, adjustment = arm, part = part, group = group, stratum = stratum, estimate = est, se = se, n_patients = as.integer(n))
  lev <- baseline_levels(panel)
  out <- list()
  # the level gaps, per group and window
  for (w in names(BASELINE_WINDOWS)) {
    b <- if (w == names(BASELINE_WINDOWS)[1]) lev$b1 else lev$b32
    est <- list()
    for (g in c(1, 0)) {
      d <- dplyr::inner_join(both[both$vent == g, , drop = FALSE], b, by = "id")
      r <- if (nrow(d) >= MIN_PATIENTS) tryCatch({
        f <- stats::lm(stats::as.formula(paste("y ~", rhs)), data = d)
        c(sign * stats::coef(f)[[x]], sqrt(sandwich::vcovHC(f, type = "HC1")[x, x]))
      }, error = function(e) c(NA_real_, NA_real_)) else c(NA_real_, NA_real_)
      est[[as.character(g)]] <- r
      out[[length(out) + 1]] <- row(w, G[[as.character(g)]], r[1], r[2], nrow(d))
    }
    out[[length(out) + 1]] <- row(w, "difference", est[["1"]][1] - est[["0"]][1], sqrt(est[["1"]][2]^2 + est[["0"]][2]^2), NA)
  }
  # the change after the event, among patients with a days -3 to -2 level
  change <- function(pats, part, stratum = NA_character_, severity = "sf_c") {
    v <- fit_prepost_profile(pats, panel, form, arm, family, sign, vtpbw, 1, severity = severity)
    h <- fit_prepost_profile(pats, panel, form, arm, family, sign, vtpbw, 0, severity = severity)
    v <- v[v$summary != "day", ]; h <- h[h$summary != "day", ]
    dplyr::bind_rows(row(part, G[["1"]], v$estimate, v$se, v$n_patients, stratum), row(part, G[["0"]], h$estimate, h$se, h$n_patients, stratum),
                     row(part, "difference", v$estimate - h$estimate, sqrt(v$se^2 + h$se^2), NA, stratum))
  }
  wb <- dplyr::inner_join(both, lev$b32 %>% dplyr::rename(base = y), by = "id")
  out[[length(out) + 1]] <- change(wb, "change, all with a days -3 to -2 level")
  cuts <- BASELINE_STRATA[[marker]]
  if (!is.null(cuts)) {
    s <- cut(exp(wb$base), cuts, right = FALSE)
    for (k in levels(s)) out[[length(out) + 1]] <- change(wb[!is.na(s) & s == k, , drop = FALSE], "change, by days -3 to -2 level", k)
  }
  wb$base_z <- as.numeric(scale(wb$base))
  out[[length(out) + 1]] <- change(wb, "change + baseline x day (sensitivity)", severity = "sf_c + base_z")
  dplyr::bind_rows(out)
}
# The marker by quartile of the exposure, per group and window: patients and the median
# (and quartiles) of the patient's mean value, on the marker's own scale. A cell under
# min_cell patients shows no value.
prepost_baseline_quartiles <- function(both, panel, form, min_cell) {
  x <- PREPOST_FORMS[[form]]; lev <- baseline_levels(panel)
  purrr::map_dfr(names(BASELINE_WINDOWS), function(w) {
    b <- if (w == names(BASELINE_WINDOWS)[1]) lev$b1 else lev$b32
    purrr::map_dfr(c(1, 0), function(g) {
      d <- dplyr::inner_join(both[both$vent == g, c("id", x)], b, by = "id")
      if (nrow(d) < 4) return(NULL)
      d$q <- dplyr::ntile(d[[x]], 4)
      d %>% dplyr::group_by(quartile = q) %>%
        dplyr::summarise(n_patients = dplyr::n(), exposure_lo = min(.data[[x]]), exposure_hi = max(.data[[x]]),
                         median = stats::median(exp(y)), q25 = stats::quantile(exp(y), 0.25), q75 = stats::quantile(exp(y), 0.75), .groups = "drop") %>%
        dplyr::mutate(dplyr::across(c(median, q25, q75, exposure_lo, exposure_hi), ~ dplyr::if_else(n_patients < min_cell, NA_real_, .x)),
                      form = form, window = w, group = c(`1` = "ventilated", `0` = "HFNC or NIV (never intubated)")[[as.character(g)]], .before = 1)
    })
  })
}
