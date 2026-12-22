# Plan: is PBW a biased surrogate for lung size?

This plan was written before any code for it existed and before any run. It
synthesises three independent advisor reviews (epidemiology and causal inference,
respiratory physiology, simulation and reporting) of the PI's request. Anything
changed after the first synthetic run will be listed in the report's "deviations"
section with its reason.

## 1. The claim, made testable

**The claim.** PBW's error relative to true lung size V is systematic in the
demographics. Formally, E[log PBW − log V | age, sex, race, height] is not constant.

**What can be tested.** V is not observed. The claim is therefore tested through
measurements that should scale with V, by comparing PBW against five alternative
sizes:
- `pfvc`: GLI 2012 FVC;
- `pfvc_age25`: GLI 2012 FVC at age 25;
- `pva`: GLI 2017 alveolar volume;
- `ptlc`: GLI 2021 TLC;
- `pfrc`: GLI 2021 FRC.

**Primary model.** For an outcome Y that should scale with lung size, with the PI's
two-term form:

    Y = b1·log PBW + b2·log alt + covariates

This is the same model as `(b1+b2)·log alt + b1·λ`, with `λ = log(PBW/alt)`, the
strain error. It gives three tests:
- `b1 = 0`: PBW adds nothing once alt is known;
- `b2 = 0`: alt adds nothing once PBW is known;
- `b1 = −b2`: only the ratio matters. A λ-only model makes this restriction silently.

All three are reported, along with b2/(b1+b2), alt's weight in a geometric blend.

**What is identified.** Every size is a fixed function of age, sex, race and height.
The data can therefore say which formula's demographic form fits the outcome better.
They cannot separate a size effect from direct demographic effects. For mechanics
that is persuasive, because few non-size paths run from height to compliance. For
mortality it is weak. Mortality is triangulation, not proof.

## 2. Adjustment sets and identifiability

Each set is fitted separately:
- none;
- age (natural spline, 4 df);
- sex;
- height (spline);
- race.

(Age + race was dropped in amendment 4.)

Not fitted:
- sex + height: it leaves log PBW with no variation;
- all four inputs: λ is then identified only by formula nonlinearity.

Both are refused with a message, not fitted.

**Identifiability table.** For each site, alt and adjustment set: the residual SD of
λ and of log alt after adjustment, and the partial R². A row whose residual SD of λ
is under 0.02 (2%) is shown greyed and not interpreted.

"One at a time" is labelled as a display of fragility, not as confounding control.

## 3. Triangulation channels, ranked

**C1. Compliance (primary).**
- Model: log Crs ~ log VT + b1·log PBW + b2·log alt + PEEP + log S/F + ns(BMI, 3) +
  adjustment.
- Conditioning on log VT removes mathematical coupling. Since Crs = VT/dp, a naive
  model without log VT gives PBW a spurious win at the dosing slope. The naive model
  is shown beside it as a coupling demonstration.
- The test of b2 = 1 (proportional scaling) was dropped 2026-12-17, with every other
  test of which size fits best: mechanics differ by age and sex for reasons other
  than lung size, so a better fit does not say which size is right. gamma = -b2 is
  read as the association of PBW's error with compliance.
- Sample: the ungated table, so the 6–8 mL/kg gate is not a collider.
- Healthier-lung stratum, as a sensitivity: PEEP ≤ 8 and S/F > 315.

**C2. Spontaneous tidal volume on pressure support (co-primary, new).**
- The patient, not the clinician, chooses this tidal volume.
- Model: log VT_obs ~ b1·log PBW + b2·log alt + PS level + PEEP + adjustment.
- Sample: rows at PS ≤ 8 and PEEP ≤ 8.
- The test of b2 = 1 was dropped 2026-12-17 (see C1).
- Titration trap: clinicians set PS to reach about 7 mL/kg PBW. As a check, the
  contrast is re-estimated by PS level.

**C3. Normalised elastance.** Dropped 2026-12-17 as uninterpretable: lung mechanics
differ by age and sex for reasons other than lung size, so the size that leaves the
least demographic gradient is not thereby the right one. Kept below as the record.
- The correct size makes Ers×size least dependent on demographics.
- For each size (PBW and the five alternatives), log(Ers×size) is regressed on age
  (per 10 y), sex, height (per 10 cm) and race, one at a time. The summary is the
  sum of squared standardised gradients.
- The SD of log(Ers×size) is shown, but never on its own: it moves mechanically
  with var(log size).

**C4. Mortality.**
- Ventilated only: logistic death ~ b1·log PBW + b2·log alt + z(log S/F) + SOFA +
  adjustment.
- Ventilated against the no-support control (the informative design):

      death ~ vent × (b1·log PBW + b2·log alt) + vent × ns(age, 4) + race + sex + z(log S/F)

  with severity standardised within cohort. The estimand is the vent interaction.
- No E-values (changed 2026-12-16). λ is an exact function of age, sex, height
  and race, all measured, so there is no unmeasured confounder for an E-value
  to bound. Each fit instead reports the residual SD of λ after log PBW and the
  adjustment, and the share of λ's unadjusted SD that is left: how much of the
  contrast each adjustment leaves to read γ from.
- The observed RR per SD of each demographic is still printed (Table 6b), for
  scale.

**C5. Negative-control outcomes.**
- Index creatinine and platelets on λ. Their exponent on size should be 0.
- A non-zero value measures demographic confounding.

**C6. Dosing rule (descriptive).**
- Slope of log set VT on log PBW, and on log alt.
- 1 means per-kg dosing; 0 means a fixed volume. This sets how λ maps to strain at
  the site.

**C7. Distribution by subgroup (descriptive, true by definition, no p-values).**
- λ by sex × height band, age band and race.
- VT/alt (% of predicted volume) at 6 mL/kg PBW, by subgroup.

**Exploratory, not planted:**
- CO2 clearance, log(VE × PaCO2) on log size. The published ventilatory ratio has
  PBW in its denominator and is not used.

**Not available or not done.** These are listed in the report:
- CT, spirometry, esophageal pressure and measured EELV;
- endotracheal tube size, which is needed for airway resistance;
- pressure-control compliance, the late-SBT window and height-error SIMEX.

## 4. Three synthetic sites

There is one synthetic CLIF dataset. Three sites are built from its per-patient
tables (ventilated, ungated, and the no-support control). Each is a weighted
resample with replacement and new ids. **The sites differ in case mix and dosing,
not in biology:**
- **Site A:** native case mix; VT set at 6–8 mL/kg PBW.
- **Site B:** older, with more Black patients and shorter stature; VT from a coarse
  menu (400/450/500 mL by sex and height band).
- **Site C:** younger; VT at 6 mL/kg PBW with drift by severity; pressure support
  titrated towards 7 mL/kg PBW. This is the titration trap, planted.

**Truth.**
- One shared latent true size: `L = alt_true × exp(N(0, 0.13))`.
- The headline world has `alt_true = pfvc`.
- A "native" world, with nothing planted, is reported beside it.
- For each site, a recovery grid (100 replicates) plants each of pbw, pfvc,
  pfvc_age25, pva and ptlc as the truth. This shows whether the methods name the
  right size and give PBW no win when PBW is the truth.

**Planted equations.** The coefficients go in a truth manifest that only the
recovery script reads.
- **Compliance:** log Crs = c0 + log L − 0.15·z(log S/F) − 0.10·z(BMI) +
  N(0, 0.20). From it, dp = VT/Crs and plateau = PEEP + dp, rounded to the native
  precision. Peak is plateau plus the native peak − plateau gap. Each patient keeps
  their native plateau-missing pattern.
- **Pressure support:** log VT_obs = log(k·L) + N(0, 0.15). At Site C it is shrunk
  40% towards 7 mL/kg PBW.
- **Death:** logit = a + 0.04·(age − 60) − 0.5·z(log S/F) + β·log(VT/L), with
  β = 1.5. The term in VT/L applies to the ventilated only, and its intercept is
  calibrated to the native death rate.

## 5. Outputs

**Code:**
- `code/lib/surrogate_common.R`: sourced; the fits, E-values and masking.
- `code/cohort/extract_surrogate.R`: any site; adds pressure-support VT,
  PaCO2/VE and the control cohort's sizes to a per-patient
  `analysis_surrogate*.parquet`.
- `code/tools/make_synthetic_sites.R`: writes the three synthetic sites (native and
  planted) and their truth manifests. It refuses any base site that is not
  synthetic.
- `code/02_size_comparison.R`: reads only its site's parquet. It is the
  same code for synthetic and real sites and never reads the truth.
- `code/supplement/surrogate_recovery.R`: synthetic only; the recovery grid.
- `code/pooling/surrogate_pool.R`: random effects (REML/Hartung–Knapp) as primary from
  three datasets up, with the common effect as sensitivity, plus leave-one-site-out
  (changed December 22, 2026; `code/lib/pool_effects.R`).
- `code/pooling/surrogate_report.R`: markdown and HTML.
- `code/supplement/surrogate_tests.R`: exact recovery without noise, refusal of the
  all-inputs adjustment, masking and pooling.

**Outputs** go to `final/surrogate/`, a new block. Result CSVs keep raw counts,
following the repository's convention. Counts under 10 are masked in every table
the report displays.

## 6. Pre-stated expectations on the planted synthetic sites

- Compliance and pressure-support VT: b2 ≈ 1 and b1 ≈ 0 for `pfvc`. The naive
  compliance model shows coupling bias towards PBW.
- At Site C, pressure-support VT is biased towards PBW (the titration trap); the
  check by PS level flags it.
- TLC and alveolar volume have about a quarter of PFVC's λ spread, so their
  estimates are imprecise. This is expected, not a failure.
- Native world: no size signal beyond what synthetic CLIF already contains.

## Amendment 1: the PI's decisions on the first synthetic report (2026-11-28)

These were decided after the first synthetic report, which contained only synthetic
data, and before any real-site run.

1. **Direct comparison of the alternatives.** Dropped 2026-12-17 with the other
   tests of which size fits best (see C1); kept below as the record. For every pair of alternatives (i, j),
   an encompassing model is fitted for compliance, pressure-support VT and
   ventilated mortality:

       Y = b0·log PBW + bi·log alt_i + bj·log alt_j + covariates

   Each pair is fitted without adjustment and age-adjusted, on the patients for whom
   both sizes are valid. The output is the Wald test that each alternative adds to
   the other, and the AIC of each two-term model on the same sample. The verdict is:
   - i preferred: i adds to j, and j does not add to i;
   - j preferred: the reverse;
   - both add;
   - not separable: neither adds.

   Pairs are pooled across sites term by term. The recovery grid
   reports how often the true size is preferred.

2. **Valid ranges.** Each analysis uses the patients for whom its sizes are defined,
   instead of one common sample of age ≤ 80:
   - PFVC and PFVC at 25: GLI 2012, the whole cohort (18–89);
   - alveolar volume: GLI 2017, to 90;
   - TLC and FRC: GLI 2021, to 80.

   A head-to-head comparison uses the intersection of the two ranges. The synthetic
   sites are resampled from the whole cohort, ages 18–89. A planted world whose true
   size is undefined for a patient leaves that patient out of that world.

3. **Several planted truths.** Each synthetic site is built once per truth (PFVC,
   PFVC at 25, alveolar volume, TLC and FRC; see amendment 2), as well as the native
   world. The
   site analysis, pooling and head-to-head run in every world. The report keeps the
   PFVC world as the detailed example and adds a truth-by-truth section. The recovery
   grid adds FRC.

4. **Masking for federated export.** Every file the site analysis writes to
   `final/surrogate/` is ready to leave the site:
   - counts of 1 to `min_cell_size − 1` (default 10) are written as "<10";
   - estimates for a subgroup with fewer patients than that are left blank;
   - a check before every write refuses an unmasked small count.

   Pooling needs only coefficients, SEs and covariances, so it works from the masked
   files. This replaces the repository's convention, for this analysis only, of
   writing raw counts and masking later.

5. **Coupling.** Accepted as proposed: the naive compliance model is read beside the
   coupling diagnostic (Table 4d). (Normalised elastance was dropped 2026-12-17.)

## Amendment 2: PBW is never the planted truth (2026-11-29)

The PI's correction: PBW is the biased surrogate in every world, and the question is
which alternative does better. This amendment overrides section 4 and amendment 1
wherever they named PBW as a truth:

- **Planted truths.** Only the alternatives are planted: PFVC, PFVC at 25, alveolar
  volume, TLC and FRC. This applies to the synthetic sites, the pooled worlds and
  the recovery grid. `plant()` refuses PBW.
- **Negative control.** A PBW-scaled outcome is kept in `surrogate_tests.R` only,
  where it checks that the two-term model would report b1 = 1 if an outcome did
  scale with PBW. It is not a site, a recovery truth or part of any report.
- **Earlier report.** In the first synthetic report the headline sections used the
  PFVC-planted world. PBW was one of the five planted truths in its recovery grid:
  the section 9 rows and the leftmost "truth: PBW" panel of the recovery figure.

## Amendment 3 (2026-12-10): FRC dropped

At the PI's request, FRC (GLI 2021) is no longer a candidate size, comparator or planted
truth in any analysis: "FRC goes *up* with age but the functional volume goes *down*", so
it cannot stand for the lung size that sets strain. The candidates are now PFVC, PFVC at
age 25, alveolar volume and TLC. Script 03 still computes `pfrc` (the cohort tables are
unchanged), but nothing reads it as a size. FRC results above and in the synthetic
readings are kept as the record of what was run, and are not to be reported.

## Amendment 4 (2026-12-12): the control, death and the adjustment sets

At the PI's request:

1. **The no-support control.** A control patient is never invasively ventilated at any
   point in the stay (no `imv` device row and no set tidal volume; script 01). The index
   is the first room-air or nasal-cannula row with S/F < 315 after ICU admission, with no
   advanced support before it (script 03), and the control's clock starts there (also on
   the ICU-admission clock of figure 4: `lib/panel_common.R`). Escalation to advanced
   support later is still a competing event. The figure-4 "hypoxemic control" arm (S/F
   band 0-315) is now the control arm itself, so it is off by default
   (`HYPOXEMIC_CONTROL_MARKERS`); injury_quick and injury_lag read the same control.
   Severity (log S/F, `zlsf`) is standardised over both cohorts together, one scale,
   not within each cohort.
2. **Death.** The ventilated vs control difference-in-differences death model is dropped
   (its rows in the mortality table, figure 7 and the report). Death in the ventilated
   cohort stays, as supporting evidence. On the PI's answer to PR 55 ("Merge and drop
   them"), figure 4's ventilated vs control death contrasts go too: strain invariance
   (`xsec_strain_invariance.R`), the 60-day death contrast (`xsec_pfvc_age_control.R`,
   `xsec_mortality_channel_equality.R`, step 2b) with its rows in the checks figure
   (`joint_model/figures.R`), and the mortality part of the flexible-severity contrast
   (`xsec_dml_contrast.R`, step 8e), whose platelet and creatinine slope contrasts and
   overlap weights stay. The scripts stay in the repository but are no longer run.
   The new control is a negative control for the
   platelet and creatinine slopes (injury_quick) and for index creatinine and platelets
   (Table 7a): no tidal volume, so no strain, so gamma should be 0.
3. **Adjustment and sizes.** The age + race set is dropped; age and race are each kept
   alone, still faded where lambda's residual SD is under `IDENTIFIABLE_SD`. GLI Global
   (2022) PFVC, race-neutral, is added as a sensitivity size with its age-25 version
   (`pfvc_gl`, `pfvc_gl_age25`); GLI 2012 PFVC stays the main size. The sensitivity sizes
   enter every grid and are compared head to head only with their GLI 2012 counterparts.
   No size is declared the winner by a single rule; FRC is still not a size and PBW is
   still never a planted truth.

