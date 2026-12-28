# Code

The site pipeline is one cohort-building script and one script per analysis, run in
number order by `00_run_pipeline.R`; the top-level [README](../README.md) says how to run
it. Everything reads `config/config.json` through `utils/config.R`, which also decides
where files are written.

**One lung size by default.** PFVC (GLI 2012) is the only estimate of lung size in the
core. `lib/sizes.R` reads `PBWPFVC_SIZES` (`pfvc` by default; `all`, or a comma list
such as `pfvc,pva`), which `--sensitivity` sets to `all` to add PFVC at age 25, alveolar
volume (`pva`) and TLC (`ptlc`) to 02, 04, 05, 06 and 07. FRC is computed by
`cohort/derive_variables.R` but is never a size reference (it rises with age while
functional lung volume falls).

**One masking rule.** Every table a site exports goes through `lib/masking.R`
(`write_masked_csv()`): a count from 1 to 9 reads `<10` (`MIN_CELL`, or
`min_cell_size` in `config.json`), an estimate for a group that small is blank, and
`assert_export_safe()` refuses a table that still holds a small count.

**Gated and ungated cohorts.** VT/PBW follows both predicted lung size and illness, so
entering patients only at VT/PBW 6-8 mL/kg can link the two
(`supplement/xsec_vtpbw_gate_collider.R`). `03` runs on both (the runner sets
`PBWPFVC_VTPBW_GATE=0` for the second pass; a site never sets it by hand), and the size
analyses (02, 04, 05) read the ungated cohort. With the gate off, aggregates go to
`final/ungated/<block>/` under the same file names.

**Output file names are an interface between scripts.** The pooling and figure
scripts find their inputs by file-name prefix, so a prefix changes together with
its readers, in one commit. The December 2026 trim kept every surviving name.

**Convergence.** The joint models' estimates are gated on the lung-size terms (for the pfvc form, `log_pfvc_sd` and `log_pfvc_sd:vent_day`): a fit counts as converged when their R-hat is at most 1.1 (`RHAT_GATE`, `lib/biotrauma_grid.R`). The R-hat of the hazard links is reported beside it (`hazard_rhat`), and `jm_lme_check_` gives each estimate from the longitudinal model fitted alone.

**Injury summary.** The joint model's summary is the marker difference by predicted lung size averaged over trajectory days 1 to 7 (`jm_mean_gap_`: the area under the difference-by-day curve over those days divided by their number, from the posterior draws, so its interval is exact). With the lung-size term linear in time it equals the level plus 4 times the rate, i.e. the day-4 contrast. **Since December 22, 2026 it is a change since day 0** (the first 24 h after intubation): the day-0 value is the trajectory's first row, where lung size has its own difference, and the summary is how far that difference has moved by days 1 to 7 (`PBWPFVC_JM_BASELINE`, default `outcome`; `free` and `offset` keep the older versions as sensitivities, under their own file tags). A gap already present at intubation is therefore not counted as injury, and is shown beside the estimate (`day0_estimate`). The older version entered the day-0 value as a covariate, which removes only part of a lasting difference in level, because one day's value is a noisy measure of it. The estimate still assumes that the day-0 gap would have stayed constant without the ventilator: see `dev/RIGOR_REVIEW.md`. A patient with no day-0 value leaves that marker's fit (`n_*_after_baseline` in the fit manifest). It replaced the rate per day in panel B of the site and pooled joint-model figures and in the divergence check (December 2026); the rate stays in `jm_estimates_` and `jm_lme_check_`. Results from before December 22 need `--stages joint_model` again, and the models are refitted; the pooling step leaves the older tables out and names the site.

**Joint-model adjustments (December 18, 2026).** Each marker's joint model is fitted four ways, as the mortality analyses adjust: severity only, then that model with one of age (4-df spline), sex or race at a time (`PBWPFVC_JM_ARMS`, default `severity,severity_age,severity_sex,severity_race`). Severity only is the mortality model's set, fixed at day 0: non-respiratory SOFA less the marker's own SOFA component (coagulation for platelets, renal for creatinine, cardiovascular for vasopressor dose; `ANCHOR_DROP`, `lib/biotrauma_grid.R`), so the marker's own day-0 value enters once, through its day-0 covariate, and day-0 log S/F (left out for OSI, which is built on S/F, as its previous-day S/F already is). It has no previous-day S/F or vasopressor terms. The hazard (the dropout model) is unchanged in every arm: non-respiratory SOFA, day-0 S/F, BMI, age, sex and race. Figures 5 and S2 and Tables 6 and S4 show these four arms. The older arms, `unadjusted` (non-respiratory SOFA with previous-day S/F and vasopressor) and `adjusted` (that plus age, sex and race together), are opt-in; their cached fits stay on disk and are not drawn. The opt-in PFVC-at-age-25 joint models (stage `joint_model_age25`, Figure S4) were removed the same day.

**Joint models, two exposures (December 18, 2026).** Stage `joint_model` now fits each marker with two lung-size exposures (`FORMS` in `08_injury_joint_model.R`, default `pfvc,twoterm_pfvc`). PBW/PFVC at a fixed PBW (`twoterm_pfvc`) puts log(VT/PBW), log(PBW/PFVC) and log PBW in the model and reads the log(PBW/PFVC) term (`ldisc_sd`): patients with the same PBW and VT/PBW whose predicted lung is smaller. It needs no assumption about height, but holding PBW fixed leaves less spread in lung size. PFVC alone (`pfvc`, as before) has no PBW term, so it assumes height acts only through PFVC; it adds a fifth column, severity + height (`severity_height`, a 3-df spline in height, `HEIGHT_ARM_FORMS` in `joint_model/fit.R`), which tests that assumption. The height column is left out of PBW/PFVC at a fixed PBW, where height is fixed by PBW and sex. Cached PFVC-alone fits are reused; a site's first run adds 16 PBW/PFVC fits and 4 height fits. Any fit whose lung-size R-hat exceeds 1.1 is refitted once with 4 times the iterations, burn-in and thinning (`PBWPFVC_JM_RETRY_FACTOR`, default 4); a cached fit that failed the gate is refitted that way on the next run. Figure 5 has one page per exposure, Figure S2 shows both, and Tables 6 and S4 have an Exposure column; both are scaled per 10% smaller predicted lung (0.1 log units).

**Before and after intubation (December 18, 2026).** Stage `pre_post` (`09_pre_post_intubation.R`, minutes) is a within-patient negative control for confounding by age or frailty: lung size can act through strain only once the ventilator is on, so it should not predict how a marker moves before intubation. Each ventilated patient's slope of the log marker (vasopressor dose: of its log mean, zeros kept, conditional Poisson) is read in the 3 days before the first invasive-ventilation record (`PBWPFVC_CAUSAL_PRE_DAYS`, the library's pre phase) and, matched, in the 72 h after it (primary; from December 19, 2026, his call to match the windows), with intubation to day 7 as a sensitivity window, each ending at extubation, and the model reads the lung-size gradient in each period and its change at intubation (`fit_prepost`, `lib/injury_common.R`). Markers: platelets, creatinine, vasopressor dose (no OSI, which needs a ventilator). A patient needs two measurements at least 6 h apart in each period, so patients intubated soon after arrival drop out; `prepost_coverage_` counts them, and a vasopressor-dose patient informs the model before intubation only with a dose above zero then. Pooled by the `injury` step into Figure S4 (one page per exposure) and Table S8 (estimates with coverage).

**Before and after intubation, strengthened (December 22, 2026).** The same script now adds: (1) a **day-by-day profile** (`prepost_profile_`): the lung-size gap on each day from 3 before to 7 after intubation, against the last 24 h before it, within patient, with a test that the days before are flat; one measurement in each period is enough, so it reads far more patients. (2) A **comparison event** (`prepost_comparison_`): the same change in hypoxemic patients who start high-flow oxygen or non-invasive ventilation and are never intubated (from the `controls/nosupport/` extraction), and the difference between the two. Worsening illness would open a gap in both groups; a set tidal volume exists only in the ventilated. Its `difference in mean gaps` is the **lead injury result** of the paper (Figure 4 and Table 5, each dataset beside the pool); the joint models, Figure 5 and Table 6, then describe the course on the ventilator. (3) The **smallest true effect** each estimate would find with 80% power (`mde80_01`), so that "flat before intubation" is read with its limits. Pooled into Figure 4 and Table S9.

**Day-by-day pages with age, and daily patient counts (December 28, 2026).** Figure S5's day-by-day pages now come in pairs, S/F only and + age, with one y scale per marker within each pair and the patients with a value that day under the points. 09 now saves those daily counts (`n_patients_day` in `prepost_profile_`) and both comparison groups' day-by-day gaps (`prepost_profile_groups_`), so the never intubated get their own pair of pages. The ventilated pages adjust for index SOFA and S/F, as 09's profile always has; the comparison (Table 5, the never-intubated pages) adjusts for S/F alone, since the never intubated have no SOFA. Rerun `--stages pre_post` for the counts and the never-intubated pages; without it the age page still draws, with no counts.

**The before/after comparison at each site (December 27, 2026).** Table S10 and Figure S5 (`pooling/manuscript_set.R`) show the gap after intubation, the gap after HFNC or NIV and their difference for each dataset and pooled, every marker, exposure and adjustment, and the ventilated day-by-day gap by site. They read the tables 09 already returns: pooling only (`PBWPFVC_POOL_STEPS=manuscript`), no site rerun.

**ESRD means N18.6 or 585.6 in the before/after design (December 27, 2026).** cohort_esrd (identify.R) also takes N18.5, Z99.2 and their ICD-9 codes; at UCSF 669 of 1,411 ventilated stays so coded had no N18.6, and Z99.2 is also coded when dialysis starts during the stay. 09 now reads hospital_diagnosis itself and leaves out only N18.6 / 585.6 stays (`lib/renal.R`, codes matched on letters and digits alone, no present-on-admission condition); dialysis that starts during the stay still ends creatinine at its first record. Without a hospital_diagnosis table, cohort_esrd stands in and the log says so. The joint model keeps cohort_esrd by default (`PBWPFVC_JM_ESRD=cohort`), so its cached creatinine fits stay what they were fitted on; `PBWPFVC_JM_ESRD=n186` applies the same definition there, and needs the creatinine fits refitted (a saved fit is reused by file name whatever the panel). Script 06's slopes never cut creatinine at dialysis or ESRD. Rerun `--stages pre_post`; no cohort rebuild.

**Creatinine in the before/after design stops at renal replacement, and a check of its pre-event level (December 27, 2026).** In 09, as in the joint model, a patient's creatinine stops at the first CRRT record or dialysis procedure and a patient with ESRD has no creatinine, in the ventilated and the never-intubated groups alike (`cut_at_rrt`, `lib/injury_common.R`; `PBWPFVC_PREPOST_RRT=keep` restores the old reading). `prepost_coverage_` counts both, per group. A new table, `prepost_baseline_` (pooled as `pooled_prepost_baseline`), shows creatinine before the event by lung size, the change after it within strata of the days -3 to -2 level, and the change with that level's own term on every day (a sensitivity), as recorded, cut at renal replacement, and with every ESRD or renal-replacement patient left out; `prepost_baseline_quartiles_` gives the medians by exposure quartile. `PBWPFVC_PREPOST_BASELINE` names its markers (default creatinine). Platelets and vasopressor dose are unchanged. Rerun `--stages pre_post`; no cohort or joint-model rerun.

**Never-intubated means never intubated in the cleaned record too (December 27, 2026).** The never-intubated extraction (`controls/nosupport/`) is chosen from the raw respiratory table (no row with device imv or a set tidal volume), but the cleaned record (`utils/process_resp_support_waterfall.R`) labels a row with no device and an invasive ventilator mode (assist control-volume control, SIMV, pressure control) as imv. Such stays used to stop the HFNC/NIV comparison event of 09 altogether ("a never-intubated stay has an invasive-ventilation row"), so Figure 4's second page and its table were not made. They now leave every analysis that needs a never-intubated stay (`waterfall_imv_ids`, `lib/causal_common.R`): the comparison event of 09 (counted in the log and as `n_comparison_excluded_imv` in `prepost_coverage_`) and the no-support control of 06 and 07 (counted in the log and in `injury_quick_panels_`). The cohorts need no rebuild; the joint models are untouched.

**Pooling (December 22, 2026).** One rule, `lib/pool_effects.R`, for every pooled estimate. Three or more datasets: random effects (REML, Hartung-Knapp interval never narrower than the unmodified one) with the 95% prediction interval, and the common effect as the sensitivity. Two datasets: the spread between settings cannot be estimated from two, so the pooled row is the average of those two only, labelled so in the `Pooling` column, and each dataset's own estimate should be read first. With exactly three datasets the interval is wide by design.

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
back. The core needs only `pred_GLI` (predicted FVC), which the CRAN release has; the
sensitivity sizes (`--sensitivity`) and the supplement need `pred_GLIdiff` and
`pred_GLIvol`. The runner checks for the functions the run needs after syncing and stops
with the fix:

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

| Script | Stage | What it does | Writes (prefix) |
|---|---|---|---|
| `00_run_pipeline.R` | | Entry point: installs the packages in `uvr.lock`, checks rspiro and OpenMP, runs the stages, clears a results block before it is rewritten | `run_manifest.json` |
| `01_build_cohorts.R` | `cohorts` | Runs `cohort/identify.R`, `cohort/quality_checks.R` and `cohort/derive_variables.R` for the ventilated cohort (gated, then derive again ungated) and the no-support control, then `cohort/extract_surrogate.R`. Cached: a step whose output is current is skipped, and the log says why one reruns (`PBWPFVC_REBUILD=1`, `PBWPFVC_PLAN=1`) | `attrition_log_`, `dist_` (from derive) |
| `02_size_comparison.R` | `size` | PBW against predicted FVC: the cohort table (T1), where the two disagree by age, sex, race and height (T2, figures 1-2), identifiability (T3); with `--supplement`, the dosing rule (T9) | `surrogate_*_` |
| `03_vt_pfvc_vs_vt_pbw.R` | `vt` | VT/PFVC against VT/PBW as in the original paper: Table 1, mortality (VT/PFVC, VT/PBW, both), AIC, E-values, CONSORT, the delivered-dose distribution; with `--supplement`, Fine-Gray for ventilator-free days and the saturated model | `table1_`, `regression_results_long_`, `aic_comparison_all_`, `evalues_`, `consort_diagram_`, `size_`, `dose_` |
| `04_outcomes.R` | `outcomes` | Mortality on log PBW + log PFVC (T7), the benchmark against VT/PBW (T7b) | `surrogate_*_` |
| `05_mechanics.R` | `mechanics` | Compliance and its coupling (T4), calibration, the tidal volume chosen on minimal pressure support (T5) | `surrogate_*_` |
| `06_injury_slopes.R` | `injury_slopes` | Platelet, creatinine, vasopressor-dose (any vasopressor as a sensitivity) and OSI slopes on the ventilator and AKI, on log PBW + log PFVC, unadjusted and adjusted, with the residual SD of λ left after each adjustment; the hypoxemic never-intubated control as negative control (platelets, creatinine, vasopressor; OSI has no control), both arms on the ICU-admission clock (control index within 6 h of ICU admission, and 24 h as a sensitivity; `PBWPFVC_CONTROL_INDEX_WINDOW_H`); the index markers (T8) | `injury_quick_`, `surrogate_negative_control_` |
| `07_injury_lag.R` | `injury_lag` | The change in each daily marker 1-3 days later on controlled-mode days: log VT/PBW, log PBW/PFVC and their interaction, with collider sensitivities | `injury_lag_` |
| `08_injury_joint_model.R` | `joint_model` | One joint model per marker (platelets; creatinine with dialysis as a third cause; vasopressor dose; OSI; any vasopressor optional; `MARKERS`), severity only and with one of age, sex or race at a time (`PBWPFVC_JM_ARMS`), ventilated cohort, index clock: runs `joint_model/panel.R`, `fit.R`, `report.R` (and `figures.R` with `FIGURE=1`) | `jm_panel_summary_`, `jm_manifest_`, `jm_estimates_`, `jm_scale_`, `jm_level_contrast_`, `jm_mean_gap_`, `jm_movement_`, `jm_lme_check_`, `jm_association_hr_` |
| `09_pre_post_intubation.R` | `pre_post` | Negative control: each ventilated patient's platelet, creatinine and vasopressor-dose slopes in the 72 h before intubation and the 72 h after (primary; to day 7 as a sensitivity window), each to extubation if earlier, by lung size (PBW/PFVC at a fixed PBW; PFVC alone), severity only and with one of age, sex, race (and height for PFVC alone); the change at intubation is the estimate. Also counts the patients with measurements in each period | `prepost_`, `prepost_coverage_` |

The runner's `supplement` stage (off by default; `--supplement` or by name) runs
`supplement/xsec_dp_vtpfvc_additive.R` (driving pressure and VT/PFVC as
additive mortality risks) on both cohorts, and `supplement/xsec_vtpbw_gate_collider.R`
(does the 6-8 gate link predicted size to illness) once. `supplement/measurement_check.R`
(is a marker missing in a way that biases the comparison) is run by hand.

## Folders

- `cohort/`: the cohort scripts that `01_build_cohorts.R` runs. `PBWPFVC_COHORT=nosupport`
  runs one on the control.
- `lib/`: code the analyses source, never run: `sizes.R` (which sizes are active),
  `masking.R`, `surrogate_setup.R` and `surrogate_common.R` (02, 04, 05 and 06's T8),
  `injury_common.R`, `causal_common.R` (the patient table and both clocks for 06 and 07),
  `parallel_common.R` (`--workers`), `panel_common.R` and `biotrauma_grid.R` (the joint
  models), `cohort_cache.R` (is a cached cohort from the current CLIF tables).
- `joint_model/`: the panel, fit, report and figure scripts that `08` runs.
- `supplement/`: the supplementary analyses above.
- `pooling/`: the coordinator's cross-site pooling, never run at a site.
  `run_pooling.R` is the one command: it finds every site folder under the results root
  (`lib/pooling_sites.R`), says which it used and skipped, and runs, in order,
  `surrogate_pool.R` then `surrogate_report.R` for the size, outcome, mechanics and slope
  tables; `pooled_biotrauma.R` for the joint models (per 0.1 log units of PFVC, from each
  site's SD in `jm_scale_`); `pooled_injury.R` for the 06 slopes (each arm, and the
  ventilated-minus-control contrast on the ICU clock) and the 07 day-by-day changes;
  `pooled_displays.R` for the figures drawn from formulas and
  `dose_` tables; and last `manuscript_set.R`, which formats the numbered tables, draws
  Figure 3 and writes `All sites/INDEX.md`. The numbered names, titles and legends of the
  manuscript set live in `lib/manuscript_items.R`. Each also runs alone; optional
  overrides are in its header.
  `pooled_abstract_figure.R` is not run: it reads a `VT/PBW + PBW/PFVC` model and a
  Compliance analysis from `regression_results_long_` that `03` no longer writes.
- `dev/`: development, simulation and synthetic-data scripts (the causal suite, the
  injury and surrogate simulations and recovery checks, `injury_jm.R` for joint models
  with the other sizes, `manuscript_tables.R`) and their protocols; `RIGOR_REVIEW.md`
  and `rigor_*.R` test what the analyses can and cannot rule out; `dev/tools/` holds
  `subset_synthetic.R`, `make_synthetic_sites.R`, `calc_external_pfvc.R`,
  `creatinine_positive_control.R`, `enrollment_feasibility.R` and
  `pediatric_pbw_vs_pfvc.R`. Never run at a site. The dev scripts default to every size
  (`PBWPFVC_SIZES=all`).
- `tools/`: `crash_probe.R` (which library crashes R on a Mac, and which thread limit
  stops it; the Mac notes above use it) and `session_info.R`.
- `plans/`: the analysis plans.
- `archive/` is gitignored local scratch.

**Synthetic sites** (synthetic CLIF only): `cohort/extract_surrogate.R`, then
`dev/tools/make_synthetic_sites.R`, `dev/surrogate_tests.R`, and 02, 04 and 05 for each
world with `PBWPFVC_SIZES=all` (`PBWPFVC_SITE_NAME=synth_A_pfvc`, ...); then pool each
world's sites and run `dev/surrogate_recovery.R`.

## Where aggregates go

`final/` is sorted by block: `cross_sectional/` (03 and the cohort build's tables),
`surrogate/` (02, 04-07), `injury/` (08), `supplement/` and `controls/`. A script never
builds the path itself: it calls `final_dir_for("<block>")` from `utils/config.R`.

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

In December 2026 the pipeline was trimmed to the core above, so that it can run at
several sites. Removed: `05_normalization_analysis.R`, `25_pressor_hurdle.R`,
`27_control_comparison.R`, `28_height_fingerprint.R`, `29_run_figure4.R` (figure 4's 36
fits, its control arms, anchors and difference-in-differences), and the supplements
`xsec_mortality_prediction.R`, `xsec_age_form_check.R`, `xsec_vt_reduction_timing.R`,
`xsec_intubation_overlap.R`, `xsec_dml_contrast.R`, `xsec_pfvc_age_control.R`,
`xsec_strain_invariance.R` and `xsec_mortality_channel_equality.R`; inside the scripts
that stayed, the CO2 block (T10) and 03's sections 4d, 4f, 4f2, 4f3 and 4j. The
scripts that stayed were renamed (`04_analysis.R` is `03_vt_pfvc_vs_vt_pbw.R`,
`supplement/surrogate_analysis.R` is split into 02, 04 and 05, `supplement/injury_quick.R`
is 06, `supplement/injury_lag.R` is 07, 01-03 are `cohort/`, 20-24 are `lib/` and
`joint_model/`). Bring a removed file back from the commit before its removal:

```bash
git log --diff-filter=D --oneline -- code/29_run_figure4.R
git checkout <that commit>^ -- code/29_run_figure4.R
```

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
