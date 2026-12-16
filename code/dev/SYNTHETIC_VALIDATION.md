# Synthetic validation of the core pipeline (methods note)

Every number in this note comes from synthetic data. It is meant as a short supplement on how the
core analyses were checked before any site ran them. It says nothing about real patients.

## Purpose

Before sites run the pipeline, we checked that each core analysis recovers a lung-size effect
when one is present, stays null when none is, and shows what confounding would have to do to
mimic a true effect across outcomes.

## Data and planted worlds

- **Cohort.** The synthetic CLIF 2.1 release (synthetic_clif v0.8.0), 2,355 ventilated adults.
  Patients, demographics and ventilator settings were held fixed across draws.
- **Outcomes.** `make_planted_core.R` replaced the outcomes with planted ones:
  - Death and the daily platelet and creatinine slopes depend on s = log(index VT/PFVC), centered.
  - Compliance and pressure-support VT depend on log PFVC.
  - PBW is never the planted truth.
- **Effect sizes (illustrative).** Each world was null, small or large:
  - death: 0, 1 or 3 log odds per unit of s (odds ratios 1.19 and 1.69 per SD);
  - compliance and pressure-support VT: 0, 0.5 or 1 per unit of log PFVC;
  - marker slopes: 0, 0.05 or 0.15 per day per unit of s.
- **Generation.** Each outcome was drawn independently given the covariates, in the form the
  models assume. Neither selection nor follow-up depended on a planted outcome.
- **Confounded worlds (all null for lung size).**
  - Confounded null: age and Black race raise the risk of death.
  - Nonlinear, height, hinge and sex variants of that world.
  - Confounded compliance: compliance falls with age and rises in Black patients.
  - Shared confounder (`confall`): age and race act on death and compliance, and age acts on
    both marker slopes in the injury direction.

## Replication

- **Pipeline draws.** Scripts 02 to 07 ran on 20 draws of the null, small, large and confounded
  null worlds. Script 08 ran on the first three of these (joint models on 5 draws). Scripts 02
  to 06 ran on 20 draws of the shared-confounder world.
- **Redraws.** Death, compliance, pressure-support VT and the marker slopes were each redrawn
  1,000 times on the cohort of draw 0. Each redraw was refitted with the pipeline's own models,
  run outside the pipeline.
- **Larger cohorts.** Death was also redrawn at 4 and 10 times the cohort by resampling.
- **Joint adjustment.** The death redraws were refitted with joint adjustment for age and race,
  which the pipeline does not do.
- **Measures.** We report bias, empirical and model SEs, coverage and rejection rates, each with
  its Monte Carlo SE.
- **What came later.** The analyses and the null, small and large worlds were fixed before any
  result. The flagging rules, the cross-outcome criterion, the confounded worlds and the redraws
  came later.

## What it showed (synthetic)

- **Recovery over 1,000 redraws.**
  - Mortality averaged 3.01 against a planted 3, with coverage of 94.2%.
  - Compliance averaged 0.994 against 1, with coverage of 94.4%.
  - Marker slopes came within 0.001 of the plant, with coverage of 94.2% to 95.7%.
  - Unadjusted null rejection rates were 4.6% to 5.8%.
  - Adjusted for one demographic at a time, marker-slope coverage was 92.8% to 96.0%.
- **Day-by-day models (07).** Over 20 draws they covered the plant in 85% to 100% of draws.
  The band model's SEs fell 21% to 33% short at the large effect.
- **Joint models (08).** Their death hazard never converged, so the joint models remain
  unvalidated.
- **Cross-outcome pattern.** Death, compliance and at least one marker slope all showed the
  effect in:
  - 70.3% of small-effect redraws;
  - every large-effect redraw;
  - no null redraw.
- **Shared confounder.** Confounding of all three outcomes produced the same pattern in 20 of
  20 draws.
- **Partial confounders** (`partial_confounders.R`). Confounding of fewer outcomes produced the
  pattern about as often as the spared outcomes' false-positive rates:
  - 0.3% with death alone;
  - 5.3% with death and compliance;
  - 2.8% with death and the markers;
  - 2.2% with compliance and the markers.
- **Confounding of death alone.** The unadjusted mortality analysis reported a false effect in
  every draw. Compliance and both marker slopes stayed null in all 20 draws.
  - Adjustment for one demographic at a time left the false effect.
  - Joint adjustment for age and race removed it, but cut small-effect detection from 80.3% to
    11.0%.
  - Joint adjustment failed when the demographic effect was sex- or height-linked.
- **Coding errors.** The runs found four errors, now fixed in main (PR #60): the 07 band-model
  cluster ids, the 02 distribution block, the joint-model merge on write, and masking of text
  count columns.

## Decisions for the core (December 16, 2026)

- **Severity-only AIC row in 03 stays.** Script 03 reports the VT/PFVC against VT/PBW comparison
  both fully adjusted and adjusted for SOFA and S/F only. The severity-only row is read beside the
  adjusted one, because under age and race confounding of death it favored VT/PFVC in every
  synthetic redraw.
- **No joint adjustment for age and race in the core.** The pipeline adjusts for one demographic
  at a time. Joint adjustment was tested only in the development redraws, where it removed
  additive confounding of death but cost most of the power and failed under sex- or
  height-linked effects.

## Limits

- Recovery tests whether the code computes what it claims, not whether the models suit real
  data. The planted effects had the models' own form.
- Every cohort was one synthetic site. Pooling across sites was not tested.
- Informative dropout and truncation of follow-up by death were not planted.
- The planted markers enter index SOFA, a covariate in 04 and 06. That route was harmless only
  because death never depended on severity. The redraws kept draw 0's SOFA, so they did not
  test it.
- The cross-outcome result follows from generating the outcomes independently. It shows that
  the pipeline adds no detectable link between outcomes, not how real confounders behave.

## Scripts (`code/dev/`)

| Script | Role |
| --- | --- |
| `make_planted_core.R` | Plants the worlds, including `confall` |
| `planted_core_recovery.R`, `planted_core_replicates.R` | Recovery tables over pipeline draws |
| `cross_outcome.R` | Cross-outcome pattern over pipeline draws |
| `death_redraw.R`, `death_plantseed.R`, `death_reconcile.R` | Death redraws |
| `mech_redraw.R`, `mech_select.R` | Mechanics redraws |
| `marker_redraw.R` | Marker-slope redraws. `MK_DESIGNS` selects the unadjusted or one-at-a-time adjusted 06 designs |
| `partial_confounders.R` | Pairs redraws across worlds to mimic partial confounders |

All are development tools and are off at sites. The full validation write-up and the synthetic
outputs are kept with the project files, not in the repository.
