# Plan: which lung-size estimate predicts organ injury on the ventilator?

This plan was written before any code for it and before any run. It extends
`SURROGATE_PLAN.md` (PR #53: PBW against GLI sizes, cross-sectional) to the outcomes
that unfold over time. It reuses the longitudinal designs and planted-truth generator
of PR #52 (`causal_common.R`, `causal_generator.R`) and the figure-4 joint models
(`22_biotrauma_fit.R`). This branch is stacked on both PRs.

The PI's decisions on this work, 2026-11-29:
- a separate PR;
- joint models for the risk of death, extubation and RRT (RRT for creatinine and
  AKI only);
- TLC, alveolar volume and FRC pooled across races, with a race stratum as a
  sensitivity analysis;
- PBW is never a planted truth (`SURROGATE_PLAN.md`, amendment 2).

## 1. The question and the expected coefficients

**The question.** PBW is the biased surrogate. Strain is tidal volume over true lung
size. If an alternative is closer to true lung size, its ratio to tidal volume should
predict how fast organs are injured on the ventilator. PBW should add nothing once
that alternative is known.

**The model.** The two-term model of PR #53, put into the slope of each marker on
the ventilator:

    slope of log marker = g·log VT + b1·log PBW + b2·log alt + covariates

Index log VT is in the slope, not VT/PBW. If alt is the true size and strain acts as
β per log unit of VT / size:
- g = β;
- b1 = 0;
- b2 = −β.

**Two corrections to what was said before this plan.**
1. With VT/PBW held instead of log VT, as in the existing figure-4 models, the
   truth is b1 = +β and b2 = −β.
2. With no dose term in the slope, b1 is β times the site's dosing slope.

Both parameterisations are reported, and a noise-free unit test pins each.

**Fitting.** The model is fitted as (log PBW, λ = log PBW − log alt), which is far
less collinear than (log PBW, log alt), and transformed to (b1, b2) with the delta
method. This matters most for the joint models' convergence gate (R-hat ≤ 1.1).

**Sign of β** (direction of injury):
- negative for platelets and compliance;
- positive for creatinine, OSI, the CO2-clearance measure, any pressor and the AKI
  hazard.

## 2. Outcomes

| Outcome | Form | Source | Control contrast |
|---|---|---|---|
| Platelets | log value, daily | panel (existing) | yes |
| Creatinine | log value, daily; RRT ends the trajectory | panel (existing) | yes |
| AKI | KDIGO stage ≥ 2 or RRT start, as an event: AKI → death illness-death model | `causal_illness_death.R` definition | yes |
| Any vasopressor | daily on/off (logistic), the existing `any_pressor` | panel (existing) | yes |
| OSI | log OSI, daily | panel (existing) | no (needs mean airway pressure) |
| CO2 clearance | log(VE × PaCO2), daily. The published ventilatory ratio has PBW in its denominator and is not used | new panel columns: minute ventilation, arterial PaCO2 | no |
| Compliance over time | log driving pressure with time-varying log VT (`dp` marker); compliance = VT/dP. Lung size sets the level, strain the decline. Both are pre-stated | panel (existing `dp`), plus time-varying log VT | no |

The vasopressor dose part (`pressor_dose`) is not used for size comparisons. Its
per-kg dosing makes it an artefact against PFVC, as the existing code already notes.

## 3. Designs

**A. Fast designs, the operating-characteristics workhorse.** The longitudinal
designs of `causal_common.R`:
- `unadjusted`;
- `control_did` (ventilated minus no-support control);
- `within_onoff` (before and after intubation);
- `off_reversal`;
- the ladder (`free_age_did`, `free_sex_did`, `free_race_did`, `free_height_did`).

Each design is fitted with the two-term slope on each of the five alternatives. The
direct comparison of PR #53 (every pair of alternatives in one slope model, with the
0.02 identifiability floor) is fitted for `control_did` and `unadjusted`. This
pairwise method replaces PR #52's three-way joint sufficiency test here, as the PI
chose in PR #53.

**B. Joint models, the outcome model for real sites.** These are the existing
JMbayes2 models of `22_biotrauma_fit.R`:
- the longitudinal submodel takes a new size form, `twoterm_<alt>`: log PBW, λ,
  and each × day, with log VT in place of VT/PBW;
- the cause-specific hazards are death and extubation (escalation in the control),
  with RRT as a third cause for creatinine;
- association: the current value of the marker.

Joint models are slow, so they run:
- on real sites;
- on the synthetic native world, as a plumbing check;
- on one planted world (PFVC) at one site, as a recovery check, if the generator's
  output can be cast into the joint-model tables in reasonable time. Otherwise this
  is reported as not done.

The pressor joint model uses `any_pressor` (logistic). The AKI illness-death model
takes the two-term exposure on each transition hazard.

**C. Decision rule.** PR #52's rule applies per outcome, per alternative, with VT
held and dropped. As in PR #52 it is the primary reading of "does this size carry a
strain effect on this outcome". The direct comparison then says which size carries
it. A "named" size is read only where the rule supports. That is PR #52's open
decision 1, applied here as the default; the PI can reverse it.

## 4. Synthetic test (planted truths; PBW never one)

**Generator.** `causal_generator.R` gains two denominators, alveolar volume and
FRC, beside GLI, GLI at 25 and TLC. It is calibrated separately to each continuous
outcome's sampling and noise at synthetic CLIF:
- platelets, creatinine, OSI, CO2 clearance and driving pressure;
- AKI comes from the simulated creatinine trajectory (2× baseline);
- any vasopressor is a thresholded latent pressor-need marker, simulated the same way.

**Scenarios.** PR #52's scenarios, crossed with the five alternatives:
- **Negative:** null, `age_everywhere`, `age_sicker`, `age_ventilation`,
  `sex_ventilation`, `black_ventilation`, `height_ventilation`, `vt_by_severity`.
- **Inseparable:** a ventilation effect in exactly one alternative's demographic
  proportions that is not strain; one per alternative.
- **Positive:** strain on each alternative; with `+ age_everywhere`; with
  `+ vt_by_severity`.

Replicates: 200 per cell, more if the pilot's timing allows. The study is timed by a
pilot first, and run from a frozen worktree.

**Scored, per outcome:**
- each design's injury rate under negative scenarios (target: within 3 Monte Carlo
  SEs of 2.5%);
- the rule's false-positive rate (target ≤ 5%) and power (reported);
- the direct comparison's rate of preferring the planted alternative, of preferring
  a wrong one (target ≤ 5%), and of "not identifiable".

A target that is missed is reported as missed. Nothing is tuned in response.

**Three sites.** The site resampling of PR #53 (A native case mix, B older / more
Black / fixed-menu VT, C younger / severity drift) is applied to the patients the
generator uses, so the report has three sites and a pooled reading.

## 5. Report and exports

**Report.** A report in the format of PR #53, with:
- the headline planted world (PFVC) per outcome;
- a truth-by-truth section;
- the negative and inseparable scenarios;
- the direct comparisons;
- the joint-model rows.

It is published as a mobile-friendly page, like PR #53's.

**Exports.** Every new site export goes to `final/surrogate/` and is masked when
written, with the export check of PR #53. The existing `jm_*` tables are not masked
today. The new two-term joint-model tables are masked; the old ones are left
unchanged and the PR notes this.

## 6. What has been seen on real data (so not outcome-blind there)

**At UCSF and MIMIC-IV:**
- the figure-4 joint models (PFVC form) for platelets, creatinine, pressors, OSI
  and SF;
- PR #52's PFVC designs of `causal_triangulation.R` for platelets and creatinine,
  and its single-candidate denominator fits.

Whether `causal_illness_death.R` and the reference-volume (TLC, alveolar volume,
FRC) joint-model forms were ever run there: the PI does not recall, and has no
access to any results (2026-11-29). They are treated as outcome-blind.

**Not seen at any site:**
- the two-term slope models;
- the direct comparisons;
- CO2 clearance and compliance over time as injury outcomes;
- AKI under the two-term exposure.

## 7. Known limits stated now

- TLC and FRC stop at 80. Comparisons use the overlap of valid ranges.
- Alveolar volume and TLC are nearly the same variable. Their pair is expected to be
  not identifiable.
- PFVC and PFVC at 25 differ only by GLI's age curve. Any age-adjusted design cannot
  separate them.
- CO2 clearance, OSI and compliance have no control contrast, so they rest on the
  ventilated-only designs and `within_onoff`/`off_reversal`.
- Only CLIF 2.1 on Linux will be executed. CLIF 3.0, Windows and macOS are reviewed
  only.

## Amendment 1 (2026-11-29, post hoc): larger synthetic data, enough outcomes

This amendment was written after the first simulation's results were read
(`INJURY_SYNTHETIC_READING.md`). It responds to the PI: "Create larger synthetic data with
enough outcomes. Modify synthetic_clif if the fidelity of simulated data is limiting the
analysis." PBW is still never a planted truth. Nothing below changes a design, a target or
a decision rule. What changes is the size and fidelity of the synthetic data.

**What limited the first run (measured before building anything):**
- **AKI in simulation: fidelity, not size.**
  - Native synthetic CLIF has 461 KDIGO-2 events among ventilated patients and 84 among
    no-support patients within 7 days.
  - The generator's simulated creatinine gives 59 and 10 for the same patients, about 8
    times fewer. Its slopes match creatinine's typical course but not the tail of large
    acute rises.
  - The control designs then fall under the 20-event minimum. The unadjusted AKI hazard
    did work: b2 about -3.7 on the hazard scale under PFVC, detected in 100%.
- **Power for alveolar volume, TLC and FRC: size.** Projected from the replicate z
  values, b2 detection and the pairwise win rate reach about 80-95% at 5 times the
  patients for platelets, creatinine and compliance. OSI needs about 20 times.
- **Joint models on synthetic CLIF: fidelity and size.**
  - Only 529 of 1,430 ventilated patients with a platelet count after day 0 have a
    day-0 value, and 263 have two or more.
  - The platelets fit sees 14 deaths. The creatinine fit sees 23 RRT events.
  - Nothing is planted, so the joint models' recovery has never been tested.

**Changes:**
1. **Generator, AKI fidelity.** An optional acute-rise component for creatinine:
   - each patient has an arm-specific chance of one acute rise (at least a doubling,
     over about a day) at a random time in the window;
   - the chance is calibrated so that simulated 7-day KDIGO-2 incidence per arm matches
     native synthetic CLIF;
   - the rise is independent of strain, so the planted truth and y_strain are unchanged.
     Strain still acts only through the slope, as in section 1.
2. **Size.** `injury_sim.R` gains a size multiplier: site A's patients are resampled k
   times with new ids. The generator is calibrated on the original patients.
   - Outputs, checkpoints and observed-site folders are keyed by size, and the first
     run's results are kept.
   - A reduced grid is run at k = 5: the null plus the five plain strain cells, all
     simulated outcomes, 100 replicates.
3. **Planted synthetic CLIF for the joint models.**
   - A larger CLIF 2.1 dataset is built from the 10k synthetic data: hospitalizations
     are cloned with new ids and shifted times.
   - Platelet and creatinine lab values over the first week of ventilation are
     replaced by draws from the generator, with daily labs and a day-0 baseline, and
     strain planted on PFVC (and a null copy).
   - Scripts 01-03, 21 and 22 then run on it unchanged, which tests whether the two-term
     joint models recover b1 = 0 and b2 = -beta.
   - Deaths, extubation and RRT stay the cloned native events. Duplicated events shrink
     the hazard intervals by about the square root of k without adding information, so
     the hazard part is read for convergence only.

**What size will not fix (stated before the run):**
- Alveolar volume vs TLC stays below the identifiability floor: resampling adds no new
  λ values.
- Ungated naming under the null stays near 6-9%. It is a per-test error rate.
- Under the confounded negatives, the designs that don't adjust for the confounder fail
  more often at larger n, not less. The `vt_by_severity` bias does not shrink.
