# Code

Every script here feeds a manuscript figure, runs one, or pools the results.
Scripts are numbered by the block they serve and run in number order.
`00_run_pipeline.R` is the entry point; the top-level [README](../README.md) says
how to run it. Everything reads `config/config.json` through `utils/config.R`,
which also decides where files are written.

**Convergence.** Figure 4's estimates are gated on the lung-size terms the figure reads (for the pfvc form, `log_pfvc_sd` and `log_pfvc_sd:vent_day`): a fit counts as converged when their R-hat is at most 1.1 (`RHAT_GATE`, `20_biotrauma_grid.R`). The R-hat of the hazard links is reported beside it (`hazard_rhat`), and `jm_lme_check_` gives each estimate from the longitudinal model fitted alone, so a reader can see whether the joint model's correction for patients leaving the panel moves the answer.

**Vasopressors.** Vasopressors are a two-part (hurdle) outcome, reported as a pair: on/off (`any_pressor`, every patient-day, a logistic mixed model, in log-odds) and the dose on the days a pressor runs (`pressor_dose`, conditional on being on a pressor that day). Being on a pressor is itself an outcome, so the dose part is read only in the ventilated cohort; the controls, the difference-in-differences and the checks figure use the on/off part.

**Gated and ungated cohorts.** VT/PBW follows both predicted lung size and illness, so entering patients only at VT/PBW 6–8 mL/kg can link the two (`xsec_vtpbw_gate_collider.R`). Every analysis is therefore reported on both cohorts, and the runners do it without being asked: `00_run_pipeline.R` runs 03 a second time and every cross-sectional script a second time with `PBWPFVC_VTPBW_GATE=0`, and `29_run_figure4.R` runs the three ventilated-versus-control supplements on both cohorts (two of them also without the ventilated arm's VT/PBW term) and figure 4's divergences and difference-in-differences on the ungated cohort from the longitudinal submodels alone (its step 8). A site never sets either variable by hand. With `PBWPFVC_VTPBW_GATE=0`, script 03 writes only `analysis_cross_sectional_ungated`, the panels are named `_ungated`, and every aggregate goes to `final/ungated/<block>/` under the paper's file names. `PBWPFVC_JM_NO_DOSE=1` drops the index VT/PBW and its daily change from the longitudinal model and keeps the main fit's rows (tag `nodose_`). With `PBWPFVC_JM_SHAPE_ONLY=1` the two give the longitudinal model alone, by maximum likelihood, in minutes. `PBWPFVC_JM_PLACEBO_N=500` then refits the unadjusted model with log PFVC replaced by GLI's other indices and by 500 placebo formulas, random weightings of the same age, sex, race and height inputs (`placebo_formulas()` in `20_biotrauma_grid.R`; `jm_placebo_` tables). The gate check and the reduction-timing supplement run the same placebos through their unadjusted models. In the three ventilated-versus-control supplements (`xsec_pfvc_age_control.R`, `xsec_mortality_channel_equality.R`, `xsec_strain_invariance.R`) the gate selects the ventilated arm, and the first two take `PBWPFVC_DID_VTPBW=0` to drop the arm's VT/PBW term, writing to a `novtpbw/` subfolder.

**Output file names are an interface between scripts.** The pooling and figure
scripts find their inputs by file-name prefix, so a prefix changes together with
its readers, in one commit. No other site has the code yet, so names are still free
to change; that stops once sites have returned `final/` folders.

## macOS on Apple silicon: one OpenMP runtime per R session

On an Apple silicon Mac (M3 Max, macOS 26) scripts 01 and 03,
`supplement/causal_triangulation.R` and `supplement/xsec_vt_reduction_timing.R` crashed R
with a segfault (`caught segfault ... address 0x8`, no traceback) when the runner started
them. Limiting every threaded library to one thread hid the crash, but threads were not
the cause.

The cause (found Dec 14, 2026 with `code/tools/crash_probe.R`): R 4.6.1 was running
packages that had been built under R 4.6.0. Those packages (data.table, collapse, TMB,
glmmTMB, JMbayes2) link R 4.6.0's `libomp.dylib` by absolute path, while uvr's R site
profile loads the running R's own `libomp.dylib` into every session that reads site files,
which is every step the runner starts. Two OpenMP runtimes in one session crash at the
first threaded call. A `--vanilla` session skips the site profile, so the same script
passed there.

The fix is to run on the R the packages were built with. Either pin that R
(`uvr r pin 4.6.0`, which writes `.r-version`), or rebuild the packages under the R you
run:

```bash
rm -f .r-version                   # if an earlier pin is there
uvr cache clean --r-version 4.6    # drop the builds made under the other 4.6.x
rm -rf .uvr/library
uvr sync
```

The runner checks this on macOS before any step: it stops, naming the packages and the
pin command, if the project library links another R's OpenMP runtime
(`PBWPFVC_SKIP_OPENMP_CHECK=1` skips the check). With R and packages matched, no thread
limit and no export line are needed; every step uses its libraries' threads, and
`--workers` model fits, JMbayes2 chains and other separate R processes run on many cores.
`--thread_limit` (default `none`) remains as a fallback: it limits the named libraries to
one thread inside each step's own process (`datatable`, `omp` for OpenMP and arrow's pool,
`blas`, or `all`).

For a crash like this again, `uvr run code/tools/crash_probe.R` runs each library and call
the pipeline uses in its own child process on synthetic data (a minute or two), reruns any
that crash under each single-library limit, and prints the `--thread_limit` to use.
`-- --script supplement/xsec_vt_reduction_timing.R` reruns that script on the site's own
data under each limit instead. Add `--modes probe,runner` to also start it exactly as the
runner does (without `--vanilla`, so the site and user startup files load), and
`--repeat 5` to run each arm five times for a crash that comes and goes.
`--modes runner,no_init,no_site,no_environ` starts it as the runner does minus one kind of
startup file each, and prints what those files change, to find the one behind a crash.

Linux needs none of this. Windows is untested.

## rspiro: the GitHub build, not CRAN

The GLI reference equations come from rspiro, pinned in `uvr.lock` to the GitHub commit
thlytras/rspiro 8d22e84. CRAN's rspiro has the same version number (0.5) but no
lung-volume equations (`pred_GLIvol`, used for TLC and RV), so a CRAN copy in the project
library passes uvr's version check and fails only at its first call. uvr before 0.4.7
puts it there: its sync installs a same-version binary from Posit Package Manager in
place of a GitHub-pinned package, so reinstalling with an old uvr brings the CRAN copy
back. The runner checks for all three GLI functions after syncing and stops with the fix:

```
uvr upgrade
rm -rf .uvr/library/rspiro
uvr sync
```

Without upgrading uvr, install the pinned commit into the project library directly
(rspiro is pure R, so nothing compiles); an old uvr then leaves it in place:

```
rm -rf .uvr/library/rspiro
Rscript -e 'install.packages("https://github.com/thlytras/rspiro/archive/8d22e84cc5e67b5377443563d3cad314746e8cbe.tar.gz", repos = NULL, type = "source", lib = ".uvr/library")'
```

## Pipeline

| Script | Block | What it does | Writes (prefix) |
|---|---|---|---|
| `00_run_pipeline.R` | | Entry point: installs the packages in `uvr.lock`, runs the requested stages | |
| `01_cohort_identification.R` | prep | Filters the CLIF tables to the eligible cohort (ventilated, or a control cohort under `PBWPFVC_COHORT`) | |
| `02_quality_checks.R` | prep | Outlier thresholds and QC summaries | nothing in `final/`; its summaries stay in `intermediate/summary_stats/` |
| `03_variable_derivation.R` | prep | PBW, PFVC, SOFA, SF and PF ratios, tidal-volume metrics | `attrition_log_`, `dist_` |
| `04_analysis.R` | figures 1–3, tables 1–2 | Demographic bias of PBW, mechanics, mortality regressions and survival (log PFVC the primary size term), negative controls, E-values, and figure 2's delivered-strain distribution and variance decomposition | `table1_`, `regression_results_long_`, `aic_comparison_all_`, `evalues_`, `consort_diagram_`, `negative_control_`, `size_`, `dose_` (figure 2) |
| `05_normalization_analysis.R` | figure 3, supplement | PBW versus PFVC normalization of elastance and mechanical power: discordance, tertile reclassification, prognostic fit | `norm_discordance_`, `norm_prognostic_` |
| `10_panel_common.R` | figure 4 | The daily patient-day panel. Sourced by 21, never run; writes nothing | |
| `20_biotrauma_grid.R` | figure 4 | Time grid, the cohort-restriction knobs and the convergence gate shared by 21–28 and the pooling. Sourced | |
| `21_biotrauma_panel.R` | figure 4 | Longitudinal and survival tables for the joint models | `jm_panel_summary_` |
| `22_biotrauma_fit.R` | figure 4 | One joint model per organ-injury marker | `jm_manifest_`, `jm_estimates_`, `jm_scale_`, `jm_severity_anchor_` |
| `23_biotrauma_report.R` | figure 4 | Level contrasts by horizon, marker movement, the size terms with and without the death correction, hazard associations | `jm_level_contrast_`, `jm_movement_`, `jm_lme_check_`, `jm_association_hr_` |
| `24_biotrauma_figures.R` | figure 4 | Figure 4 and its DiD check, from the aggregate tables only | `biotrauma_fig_main_`, `biotrauma_fig_checks_` |
| `26_measurement_check.R` | figure 4 | Whether a marker is missing in a way that biases the comparison, and why bilirubin is not a figure-4 marker: who enters each marker's analysis by severity and 28-day death, does predicted lung size predict being measured (entry and day by day), and does the platelet divergence survive on bilirubin's sampling frame | `measurement_selection_`, `measurement_model_`, `measurement_frame_` |
| `27_control_comparison.R` | figure 4 | The divergence by lung size, arm by arm: ventilated, its SF strata, and no support read at the ventilated severity, with the severity x divergence test, and the difference-in-differences (ventilated minus control, and minus the control hypoxemic on the index day) | `jm_control_comparison_`, `jm_control_did_`, `jm_hypoxemic_control_did_` |
| `28_height_fingerprint.R` | Claim 5c.2 | The height fingerprint: at a fixed VT/PBW, does the marker follow the ratio's sex-reversed height curve beyond a height function the sexes share? Platelets by default, on the 7-day panel; run for the no-support control first to get the DiD | `fingerprint_`, `fingerprint_ladder_`, `fingerprint_curves_`, `fingerprint_did_` |
| `29_run_figure4.R` | figure 4 | Runs every analysis behind figure 4 and draws it: both cohorts, all arms, the control standardised to the ventilated severity, SF as the positive control, and the channel breakdown (supplement). The comparisons with the control run both arms on the ICU-admission clock (`PBWPFVC_JM_CLOCK=icu`, panel files `jm_*_7d_icu`); every other arm counts from the index | |

## Folders

- `pooling/` holds the coordinator's cross-site pooling. It is never run at a site.
  `pooled_biotrauma.R` and `pooled_displays.R` are tracked; `pooled_estimates.R` is kept
  local and gitignored. `pooled_displays.R` draws figure 1C and the ratio's height
  channel from the GLI and Devine formulas alone, figure 2 from each site's `dose_`
  tables (the variance decomposition pooled exactly from site moments), and figure 3C's
  age-matched head-to-head from each site's `crs_channels_estimates_` and `_tests_`.
  Figure 4's estimates pool per 0.1 log units of PFVC, converted from each site's own
  SD with that site's `jm_scale_{h}_{site}.csv`, by common-effect inverse variance
  (two or three sites cannot support a random-effects variance), gated at rhat <= 1.1.
  Each restricted or sensitivity arm (the file tags `day0_`, `sevstd_`, `sf<lo>to<hi>_`,
  `nolag_`, `rrtcause_`, `offset_`) pools only with the same arm, and the script stops on
  a second copy of any table in a site folder:

  ```bash
  mkdir -p results/fig4/MIMIC results/fig4/UCSF     # results/ is gitignored
  # each site's reviewed injury/ and supplement/ results, as returned
  cp -R <MIMIC results>/injury <MIMIC results>/supplement results/fig4/MIMIC/
  cp -R <UCSF results>/injury  <UCSF results>/supplement  results/fig4/UCSF/
  PBWPFVC_RESULTS_ROOT=results/fig4 uvr run code/pooling/pooled_biotrauma.R
  ```

  The same script pools the supplement's contrasts from each site's `supplement/`: the
  mortality control contrast and its GLI channel breakdown (converted to per 0.1 log
  units with each site's exported SD; the pieces' agreement tested by multivariate
  common-effect pooling of each site's covariance) and the compliance channels (the
  head-to-head AIC differences summed across sites).
- `supplement/` holds standalone supplementary analyses, run by hand and not by the
  pipeline; each is prefixed by the block it supports and writes to `final/supplement/`.
  `xsec_dp_vtpfvc_additive.R` asks whether driving pressure is a sufficient surrogate
  for strain: driving pressure and VT/PFVC as additive predictors of mortality, and
  whether age shifts the balance between them. `xsec_pfvc_age_control.R` asks whether
  log PFVC carries part of age's mortality gradient under ventilation only: the age
  curve with and without log PFVC in the ventilated arm on invasive ventilation at ICU
  admission (`icu_day0`) and the no-support cohort, and the cohort x log PFVC contrast,
  with the control censored at escalation (needs scripts 01-03 run for both cohorts).
  `xsec_intubation_overlap.R` asks whether a propensity score for intubation could
  weight the no-support controls to the ventilated arm: it fits the score from the 24
  hours before ICU admission (ventilated at ICU admission against each control) and
  reports overlap, balance and effective sample size, with no outcome model (run by
  29_run_figure4.R after the anchors).
  `xsec_crs_channels.R` asks whether measured compliance scales like predicted FVC,
  input by input: the Crs exponent through the height, age, sex and race pieces of
  log PFVC, the PFVC-against-PBW head-to-head (everyone, and short women), and the
  height elasticity of Crs by sex beside GLI's and Devine's (figure 3C).
  00_run_pipeline.R's cross_sectional stage runs `xsec_crs_channels.R`,
  `xsec_dp_vtpfvc_additive.R` and `xsec_mortality_prediction.R` after 05.
  `xsec_mortality_prediction.R` asks which dose or mechanics measure predicts death
  best, alone, given VT/PBW, and given VT/PBW, sex and race: VT/PBW, VT/PFVC, VT/PFVC at age 25, Ers scaled by
  each, mechanical power raw and scaled by Crs, PBW, PFVC and PFVC at age 25, and driving
  pressure, by cross-validated AUC on the patients who have every measure.
  `xsec_age_form_check.R` asks whether 04 and 05's linear age leaves curvature that
  log PFVC then carries: it refits every model with a size exposure with
  `ns(age10, 4)` in place of `age10`, nothing else changed, and reports how far each
  size coefficient moves and how much of each claimed AIC advantage survives. Not in
  the runner.
  `xsec_vtpbw_gate_collider.R` asks whether the VT/PBW 6-8 gate makes predicted lung
  size look sicker than it is. VT/PBW rises with the PBW/PFVC ratio and falls with
  illness, so selecting on it or adjusting for it can link the two. On an index chosen
  without the gate (03's `analysis_ungated_index`), it compares the size term's SOFA
  slope with and without the gate and the VT/PBW term, with bootstrap intervals for
  the change, split into respiratory and other SOFA, and then asks the same of
  in-hospital death, with and without 04's severity terms. Run by `00_run_pipeline.R`
  (cross_sectional stage).
  `xsec_vt_reduction_timing.R` follows it up: when clinicians turn the tidal volume
  down in the first 72 hours, which arrow from predicted size carries the reduction?
  The candidates are a high starting setting, a high driving pressure, or a fall in
  compliance (the only one that would mean small lungs caused the illness). It
  tabulates what preceded each first reduction by PFVC quartile, decomposes size's
  link to reductions in a discrete-time hazard, and asks whether size predicts a fall
  in compliance at 24-48 h. Run by `00_run_pipeline.R` (cross_sectional stage).
  `xsec_mortality_channel_equality.R` asks whether sex and race predict death as their
  share of predicted lung size says they should: with age held by `ns(age, 4)`, each
  group's coefficient divided by its GLI shift in log PFVC is tested against the
  height slope (sex, Black, Other, and jointly), in the ventilated arm, the no-support
  control and their difference (needs scripts 01-03 run for both cohorts). Run by
  `29_run_figure4.R` (step 2b).
  `xsec_strain_invariance.R` asks whether ventilation's mortality gradient follows
  the strain error or any index of the same demographics, with severity-only models:
  the site's tidal-volume rule (slope of set VT on PBW before the 6-8 gate), the
  ventilated-minus-control contrast for log PBW/PFVC and log PFVC, and 500 random
  weightings of age, sex, race and height beside GLI's ratio, PFVC and pieces. The
  cross-site test (the contrast against the dosing rule) is a pooling step. Run by
  `29_run_figure4.R` (step 2b).
  `xsec_dml_contrast.R` refits the same ventilated-minus-control contrast with severity
  entered flexibly, still with no demographic term: double machine learning (cross-fitted
  random forest and lasso) and overlap weights to the cohorts' common severity, for
  in-hospital death, 60-day death and death during the exposure (as pseudo-observations)
  and the 7-day platelet and creatinine slopes, along lambda. Run by `29_run_figure4.R`
  (step 8e, gated and ungated).
  `causal_triangulation.R` and `causal_testbed.R` (with the sourced `causal_common.R` and
  `causal_generator.R`) take on the positivity problem directly. At a fixed VT/PBW, VT/PFVC moves only with
  log PBW/PFVC, which age, sex and race explain almost entirely (R² about 0.99), so the
  adjusted contrast rests on height within sex alone and the unadjusted one carries
  every other effect of the demographics. `causal_triangulation.R` estimates one
  quantity, the ventilation-specific change in an outcome's slope per log unit of PBW/PFVC,
  for platelets, creatinine, the vasopressor dose (a model of the expected dose with its
  zero bins kept, and whether any pressor runs) and the oxygen saturation index (on the
  ventilator only), from designs that fail under different assumptions: the
  paper's own (unadjusted, adjusted, height fingerprint, ventilated minus control), and
  three kinds it did not have. The within-person designs compare each ventilated
  patient's days before intubation with their days on the ventilator (`within_onoff`),
  subtract the controls' change around ICU admission (`within_triple`), and compare the
  ventilator days with the days after extubation (`off_reversal`); a patient's
  demographics do not change at intubation, so nothing is adjusted. The ladder
  (`free_age`, `free_sex`, `free_race`, `free_height`, each also as a
  ventilated-minus-control contrast) frees one input at a time and identifies the
  gradient from the other three. Every design is fitted with the index VT/PBW held and
  with it dropped, because holding it lets severity into the estimate where tidal volume
  is chosen by how sick the lung is. With it dropped, lambda alone also assumes tidal
  volume was set at the same multiple of PBW in everyone, so a reported check (not part
  of the decision rule) refits those designs with log PBW freed beside lambda, giving
  the gradient along PFVC at a fixed PBW and a test of the ratio form, and reports how
  closely tidal volume followed PBW (rho, the slope of log VT on log PBW, read in the
  ungated cohort, since the 6-8 mL/kg gate pulls it toward 1). An aeration table adds
  index compliance over predicted lung size (the fraction still aerated) and BMI to the
  held designs, which tests that tidal volume, PBW/PFVC and aeration act with the equal
  weight strain gives them and adjusts the tidal-volume gradient for volumes lowered
  for stiff lungs; a compliance-scaling table asks which predicted volume compliance
  follows. A second table repeats the designs with other
  strain denominators (PFVC at age 25, TLC, alveolar volume) and tests each against
  PFVC in one model, and a third cuts the ventilator days into segments so that a marker
  that responds early and plateaus can be read beside one that responds late.
  `causal_longitudinal.R` compares each ventilated patient with themselves: the
  marker's course against the set tidal volume as it changed over their ventilator
  days, with a patient intercept and slope (so lambda and every fixed trait drop out),
  lagged FiO2, PEEP and pressor dose, and a falsification row on future tidal volume.
  It tests whether tidal volume matters, not which lung size; its specification is
  fixed in its header, and it prints how tidal volume changed before any estimate.
  `causal_practice_cells.R` reads no outcome: it asks whether ICUs and periods differ
  enough in how tidal volume followed PBW (rho, the slope of log VT on log PBW, per
  unit x year) to support a design that uses those differences as an instrument, with
  the spread of rho, the first-stage F and balance on baseline characteristics.
  `causal_testbed.R` is a simulation study of those designs with a planted
  truth; its protocol (aims, data-generating mechanisms, estimand, methods, performance
  measures) is [`supplement/CAUSAL_TESTBED_PROTOCOL.md`](supplement/CAUSAL_TESTBED_PROTOCOL.md).
  It keeps the site's patients and generates the marker, its measurement times and the
  patients' exits (`causal_generator.R`), tuned so that the analysis reads the same
  noise, slopes and sampling off a simulated site as off the real one. Stages: the
  generator reduced to the analysis model (a check of the estimators); a realistic
  generator (curved trajectories, autocorrelated heavy-tailed errors, unmeasured
  severity, variation in true lung size, measurement and exits that depend on the
  marker) under a strain effect and under confounders sized to look the same to the
  unadjusted model; one-at-a-time stress scenarios (strongly informative exits or
  measurement, a tidal volume set by size and severity with and without the 6-8 gate,
  thresholds, saturating or delayed effects, error in charted height, strain on another
  denominator, and more); power by effect size; the segment-by-segment time course
  against a straight line under steady, saturating and delayed effects; four heterogeneous sites pooled; and a
  cross-check of the estimator against a mixed model. It scores each design (bias,
  coverage, rejection rate, minimum detectable effect, each with its Monte Carlo standard
  error) and a decision rule that reads all fifteen estimates together and must hold
  with VT/PBW held and dropped, against relying on the unadjusted model or the control
  contrast alone. Only the two labs are simulated; the vasopressor and OSI models have
  unit tests and no simulation yet.
  `causal_illness_death.R` gives death its own place instead of treating it as censoring:
  each marker becomes an injury state by a threshold (KDIGO stage 2 or renal replacement;
  platelets below 100 or halved; any vasopressor), and the PBW/PFVC gradient is estimated
  on the hazards of injury, of death without injury and of death after injury, by the
  same single-phase designs. Strain predicts a larger gradient on injury than on death
  without injury; frailty predicts one on every route. The testbed's `illness_death`
  stage runs it on simulated sites where death follows the marker, strain directly, or
  age alone.
  `causal_denominator_sim.R` asks which predicted volume sets strain. It plants
  strain on PFVC, PFVC at age 25 or TLC (or plants only a confounder), fits every
  design that reads lambda on each of the three, and scores each design against its
  own estimand: the design fitted to the planted strain alone. It also scores the
  denominator comparison: which candidate is selected, and which survive a test that
  the other two add nothing. Its protocol is
  [`supplement/DENOMINATOR_SIM_PROTOCOL.md`](supplement/DENOMINATOR_SIM_PROTOCOL.md).
  `causal_triangulation.R` runs the same comparison on a site.
  `manuscript_tables.R` reads these result files and builds the manuscript's tables
  1-4, figures 1-3 and supplements S1-S8 in `final/manuscript/`. It fits nothing, so
  the same code serves synthetic and real sites. The order of runs and the readings
  fixed in advance are in
  [`supplement/MANUSCRIPT_ANALYSIS_PLAN.md`](supplement/MANUSCRIPT_ANALYSIS_PLAN.md).
  `causal_tests.R` holds the unit tests and needs no data. All of these are the
  longitudinal model alone, with no joint model for death or liberation. Not in a
  runner; `causal_triangulation.R`, `causal_illness_death.R` and `causal_testbed.R` each
  need scripts 01-03 for the ventilated and no-support cohorts, and write
  `causal_triangulation_`, `causal_illness_death_` and `causal_testbed_` tables.
- `tools/` holds developer tools: `subset_synthetic.R` makes a small synthetic CLIF
  dataset for fast test loops, `calc_external_pfvc.R` computes PFVC, predicted TLC and alveolar volume, and the
  delivered VT on each scale, by arm for an external trial table, `creatinine_positive_control.R` checks that creatinine rises
  where kidney injury is expected (by ESRD, dialysis procedures and pressor dose; aggregates
  only), and `pediatric_pbw_vs_pfvc.R` draws presentation figures comparing six pediatric PBW
  formulas with GLI-2012 predicted FVC at ages 3-18 (formulas and CDC 2000 growth charts in
  `reference-data/cdc_growth_2000/` only; no patient data; writes `figures/pediatric_pbw/`).
- `archive/` is gitignored local scratch.

Every file each script writes to `final/`, its reader and the claim it supports are
listed in `docs/output_manifest.md` (kept outside the repository with the other
manuscript documents).

## Surrogate analysis: is PBW a biased surrogate for lung size?

The plan is `supplement/SURROGATE_PLAN.md`; the synthetic reading is
`supplement/SURROGATE_SYNTHETIC_READING.md`. It compares PBW with PFVC, PFVC at 25,
alveolar volume and TLC through compliance, normalised elastance, spontaneous
tidal volume on minimal pressure support, mortality (with E-values and the no-support
control), negative-control outcomes, the dosing rule and CO2 clearance, and compares every pair
of alternatives directly. Each analysis uses the ages where its sizes are valid
(PFVC 18-89, TLC to 80). FRC is not a candidate anywhere: it was dropped on
2026-12-10 because it rises with age while functional lung volume falls. Outputs go to `final/surrogate/` and are masked for
federated export when written: counts under `min_cell_size` read "<10", and a check
refuses an unmasked one.

**At a real site**, one command runs everything it needs (scripts 01-03 for the
ventilated cohort, gated and ungated; 01-03 for the no-support control; then the two
steps below). About 3 minutes on the 10,000-hospitalization synthetic CLIF 2.1 set;
script 03 for the no-support cohort peaked near 12 GB of memory there:

```bash
uvr run code/00_run_pipeline.R -- --stages prep,surrogate
```

(the same in PowerShell). The steps by hand, after scripts 01-03 have run for the
ventilated cohort with `PBWPFVC_VTPBW_GATE=0` and for `PBWPFVC_COHORT=nosupport`:

```bash
uvr run code/supplement/surrogate_extract.R
```
```bash
uvr run code/supplement/surrogate_analysis.R
```

`PBWPFVC_SURROGATE_BLOCKS=distribution` runs only the outcome-free block first.

**Cohort building is cached.** The runner skips scripts 01-03 (for every cohort) when
their outputs exist and nothing they depend on has changed: the script, `utils/`, this
site's effective settings (site name, CLIF version, tables path, file type, timezone,
min cell size, after command-line overrides), the cohort and gate, the CLIF tables
(names, sizes, modification times) and the step before. Editing `config.json` for
another site does not invalidate this site's cohort. A cached output that holds
hospitalizations the current CLIF tables lack (built from another extract, or another
site's data under the same site name) is never reused: its chain is rebuilt, and without
the prep stage the runner stops and says so. When a step does run, the log says
why (for example `changed: the site settings`). Add `--rebuild` (or `--force`) to rebuild
anyway. To leave cohort building out entirely, drop `prep` from the stages:

```bash
uvr run code/00_run_pipeline.R -- --stages surrogate,injury_quick,injury_lag
```

**Organ-injury markers without joint models** (`supplement/injury_quick.R`, preliminary):
platelet, creatinine, OSI, CO2-clearance and compliance slopes on the ventilator, and
AKI, on log PBW + log alternative, unadjusted and adjusted for age, sex, race and height
alone, with E-values; a masked table and a figure in `final/surrogate/`. Seconds on the
synthetic set; after the prep and surrogate stages:

```bash
uvr run code/00_run_pipeline.R -- --stages injury_quick
```

**Lagged, day-by-day, controlled ventilation** (`supplement/injury_lag.R`, stage `injury_lag`,
preliminary): only exposure days spent entirely on a volume-controlled mode (AC-VC, PRVC;
version-scoped mode map for CLIF 2.1 and 3.0). The change in each daily marker 1-3 days later
on log(VT/PBW), lambda = log(PBW / alternative size) and their interaction, adjusted for the
previous day's marker level, PEEP, FiO2, day, baseline SOFA/SF and log PBW. Collider
sensitivities: without the VT/PBW term, and on days at 5.5-6.5 mL/kg only; plus a
within-patient interaction. Figures: lag-response, by adjustment, and trajectories by lambda
tertile. Platelets only by default for now (`--markers platelets,creatinine,osi,co2,compliance`
for all). The model fits of `injury_quick` and `injury_lag` run in separate R processes
(`--workers N`, default min(4, physical cores - 1); `supplement/parallel_common.R`); each
step's own process uses its libraries' threads too, unless `--thread_limit` says otherwise.

**Across sites** (aggregates only): `code/pooling/surrogate_pool.R`, then
`supplement/surrogate_report.R`. Each reads its settings from environment variables;
see its header.

**Synthetic sites** (synthetic CLIF only): `surrogate_extract.R`, then
`code/tools/make_synthetic_sites.R`, `supplement/surrogate_tests.R`,
`surrogate_analysis.R` for each world: `synth_<A|B|C>_native`, and one planted world
per truth, `synth_<A|B|C>_<pfvc|pfvc_age25|pva|ptlc>`
(`PBWPFVC_SITE_NAME=synth_A_pfvc`). Then pool each world's three sites
(`PBWPFVC_POOL_LABEL=<truth>`), run `supplement/surrogate_recovery.R` (about 45
minutes on 4 workers), and build the report.

In PowerShell, set a variable with `$env:PBWPFVC_SITE_NAME = "synth_A"` before the
same `uvr run` command.

## Where aggregates go

`final/` is sorted by block: `cross_sectional/` (`03`-`05`), `injury/` (`21`-`28`),
`supplement/` and `controls/`. A script never builds the path itself: it calls
`final_dir_for("<block>")` from `utils/config.R`.

## Cohorts and where files go

`PBWPFVC_COHORT` selects the cohort: `imv` (default, the ventilated analytic cohort),
`nosupport` (room air or nasal cannula only: the negative control) or `niv`
(high-flow or noninvasive ventilation first). The noninvasive cohort is built only on
request and is never drawn as a control, because NIPPV delivers large, unlimited
positive-pressure volumes. `utils/config.R` sends
a control cohort's patient-level files to `intermediate/controls/<cohort>/` and all
its aggregates to `final/controls/`, whatever the block, inside the site's one output
folder, and tags the file names `<site>_<cohort>`.

## What was removed, and how to get it back

On 2026-09-24 the 48-hour runs went: `25_injury_at_horizon.R`, `26_quick_lme.R` and
`29_run_biotrauma.sh` (the fixed-horizon comparator, the longitudinal submodel alone
and their runner), with their pooling blocks. So did the VT/PFVC companion fits of
figure 4 (22-24 still accept the `vtpfvc` form). Bring them back from the commit
before their removal with `git log --diff-filter=D -- code/25_injury_at_horizon.R`.

On 2026-09-19 the repository was pruned to the scripts above. Figure 5 (causal
inference) is not in the paper yet, so the target trial emulation and the preference
instrument went, with the sensitivity suite, the one-off diagnostics, the deferred
conditional-bias export, the strain-figure material and the Python report builders.
All of it is in the tag `pre-prune-2026-09-19`, under the names that tag's
`code/README.md` lists:

```bash
git show pre-prune-2026-09-19:code/README.md                 # the index of what was there
git checkout pre-prune-2026-09-19 -- code/33_tte_ceiling.R   # bring one file back
```

Restoring the target trial emulation also needs its block in `utils/config.R`
(`FINAL_BLOCKS` gains `"causal"`) and its stage in `00_run_pipeline.R`; both are in
the tag.
