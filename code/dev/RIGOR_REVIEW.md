# Scientific-rigor review and ground-truth tests

Every number here comes from synthetic CLIF 2.1 data with planted outcomes, or from the
native synthetic tables, which contain no lung-size effect. None describes real patients.

λ = log(PBW/PFVC). A larger λ means a smaller predicted lung for the same PBW. "Injury
direction" means falling platelets or rising creatinine.

Updated December 22, 2026, after the investigators' reply. Three things changed: the joint models
now estimate the change since day 0, the before-and-after-intubation analysis has two new
parts, and random effects are the primary pooling. One earlier claim is corrected (section 3.3).

## 1. Bottom line

- **The code recovers planted strain.** Slopes, compliance, pressure-support tidal volume and
  mortality are close to the truth when strain is what was planted.
- **The analyses do not yet separate strain from age.** When death or marker slopes depend on age
  and race and strain does nothing, the severity-only results are falsely positive in 100% of
  draws (slope gradient as large as the repository's large plant). Adding age leaves 69% for
  death and 98% to 100% for slopes.
- **No adjustment fixes this**, because λ is made of age, sex, race and height. The tidal-volume
  coefficient is not the way out either: sicker patients are given smaller breaths, and that
  biases it toward benefit (section 3.1).
- **The best design in these data is now the before/after contrast against a comparison event**
  (script 09): the lung-size gap that opens after intubation, minus the gap that opens when
  similar patients start high-flow oxygen or non-invasive ventilation and are never intubated. It
  was falsely positive in 4% to 10% of draws under steady confounding, under illness that steepens in both
  groups alike, and when sicker patients got smaller breaths. Its weakness: if the intubated's illness steepens *more* than the
  comparison group's, part of that looks like strain (section 3.2).
- **The claim "PFVC is a better scaler than PBW" is not testable from mortality here.** With
  demographics in both models, the comparison was a coin toss even with 25,000 patients. It
  needs randomised tidal volumes or measured lung volumes.
- **What the results can support now:** "PBW gives systematically more volume per litre of
  predicted lung to older, female and Black patients", and whether those patients do worse. They
  cannot yet support "because of the volume".

## 2. The core problem

PBW is a function of height and sex. PFVC (GLI 2012) is a function of age, height, sex and
race. So λ is an exact function of age, sex, race and height, and any effect of λ is also an
effect of those four inputs.

- Age alone explains 74% of the variance of λ at a fixed PBW in the synthetic cohort.
- With age, sex, race and PBW in the model, the residual SD of λ is 0.018. The repository's
  own floor for interpreting an estimate is 0.02 (`IDENTIFIABLE_SD`).
- The planned analyses therefore cannot separate "PBW mis-sizes the lung" from "older
  patients do worse" by adjustment. They need a feature that strain has and age does not.

Two features can help. Timing: strain starts at intubation, while age is there before. And the
ventilator itself: patients who worsen without a set tidal volume have the illness but not the
strain. Script 09 now uses both.

Tidal volume is a third feature in principle, since log(VT/PFVC) = log VT − log PFVC. In practice
clinicians choose the dose, and give smaller breaths to sicker patients.

## 3. Findings, most serious first

### 3.1 The mortality analysis cannot reject confounding by age or race

`rigor_mortality_sim.R` redraws death on the synthetic cohort's own covariates and tidal
volumes. γ is what script 04 reports. The "dose test" is the log VT coefficient with age, sex,
race and height all held flexibly. Rejection is two-sided at 5%; 200 draws at one site (2,355
patients), 60 draws at 25,000.

| World (truth) | γ, severity only | γ, + age | log VT coefficient ("dose test") | The same, 25,000 |
|---|---|---|---|---|
| Null | 4% | 5% | 6% | 7% |
| Age and race raise death, **no strain** | **100%** (mean 3.03) | **69%** (mean 1.60) | 7% (mean −0.03) | 2% |
| Strain, θ = 1 | 83% | 35% | 41% | 100% |
| Strain, θ = 2 | 100% | 91% | 86% | 100% |
| Strain, θ = 3 | 100% | 98% | 99% | 100% |
| Sicker patients get smaller breaths, **no strain** | 5% | 4% | **56%, toward benefit** (mean −1.33) | 100%, toward benefit |
| The same, with strain θ = 2 | 100% | 86% | 12% (mean 0.57) | 93% (mean 0.60) |

- **The dose test is not used.** The last two rows are the real clinical situation. There the
  bias runs toward benefit, so a null or negative coefficient says nothing about strain. Only a
  clearly positive one would mean something, as one-sided support. It is not a co-primary result
  and was not added to scripts 04 or 06.
- With all four demographics held, the dose test has about the same power as γ adjusted for age
  alone. The joint adjustment that 04 rejects costs little when the dose is what is tested.
- **Mortality cannot show that PFVC is the better scaler.** With severity only, AIC preferred
  VT/PFVC in every draw under strain (θ = 2), and also in every draw under pure age and race
  confounding. With demographics in both models it was a coin toss (40% to 52% for PFVC under
  strain), even with 25,000 patients.

The native synthetic data show the same thing without any planting. With no lung-size effect
in the data, λ "predicts" death with γ = 2.36 (SE 0.36) under severity adjustment, and still
2.59, 2.61 and 3.21 with sex, height or race added. With age added it is −0.64 (SE 0.69).

`04_outcomes.R` leaves out joint adjustment for age and race because it cut small-effect
detection from 80% to 11%. That loss is not a cost of the adjustment. It is the part of the
signal that the data cannot attribute to lung size.

### 3.2 The slope analysis has the same problem; the before/after contrast now has an answer to it

`rigor_slopes_sim.R` redraws both markers and refits the pipeline's own functions (200 draws).
The table gives the share of draws significant at 5%, as creatinine / platelets.

| World (truth) | Effect per day | 06 slope, severity only | 06 slope, + age | 09 change at intubation (as it was) |
|---|---|---|---|---|
| Null | 0 | 4% / 8% | 6% / 4% | 5% / 6% |
| Strain | 0.05 | 85% / 78% | 36% / 29% | 20% / 14% |
| Strain | 0.15 | 100% / 100% | 100% / 97% | 89% / 59% |
| Older patients worsen anyway, **no strain** | 0.15 | **100% / 100%** | **100% / 98%** | 4% / 9% |
| Illness steepens at intubation, **no strain** | 0.15 | **100% / 100%** | **100% / 98%** | **93% / 68%** |

Script 06 recovers a true effect without bias but cannot tell strain from demographics. Script 09
had two weaknesses: few patients (172 of 2,306 for platelets and 293 for creatinine have two
measurements on both sides of intubation), and an illness that steepens at intubation fooled it.

**What was added to script 09**

1. *Day-by-day profile.* The lung-size gap on each day from −3 to +6, against the last 24 hours
   before intubation, within patient. One measurement on each side is enough, so it reads 1,144
   patients for platelets and 1,292 for creatinine. A test of the days before is reported.
2. *Comparison event.* The same gap in hypoxemic patients who start high-flow oxygen or
   non-invasive ventilation and are never intubated (813 and 1,005 patients). The main estimate is the
   gap after intubation minus the gap after this event.
3. *Smallest detectable effect* beside every estimate.

`rigor_prepost_sim.R` (200 draws, share significant at 5%, creatinine / platelets):

| World (truth) | Effect per day | Slope change at intubation (old) | Slope change minus comparison event | **Gap after intubation minus comparison event (main)** |
|---|---|---|---|---|
| Null | 0 | 6% / 4% | 8% / 7% | **4% / 8%** |
| Older patients worsen anyway, no strain | 0.15 | 8% / 9% | 8% / 9% | **5% / 9%** |
| Illness steepens in both groups, no strain | 0.15 | 95% / 65% | 7% / 5% | **4% / 7%** |
| Sicker patients get smaller breaths, no strain | 0 | 5% / 9% | 10% / 8% | **10% / 7%** |
| Strain | 0.05 | 16% / 15% | 11% / 12% | **25% / 27%** |
| Strain | 0.15 | 92% / 71% | 50% / 35% | **98% / 95%** |
| Strain, and sicker patients get smaller breaths | 0.15 | 80% / 53% | 47% / 34% | **94% / 91%** |
| Illness steepens half as much in the comparison group, no strain | 0.05 | 23% / 15% | 12% / 6% | **14% / 12%** |
| The same | 0.15 | 90% / 65% | 18% / 14% | **44% / 40%** |

- The main estimate recovers the planted effect (0.52 and 0.50 for a truth of 0.50).
- **Its one assumption:** without the ventilator, illness would have widened the gap as much in the
  intubated as in those who started high-flow oxygen or NIV. Intubated patients are sicker, so
  this can fail; the last two rows show the cost. Compare the two groups' S/F, SOFA and gaps
  before the event.
- It still misses a small effect (0.05 per day) in about three of four samples of this size.
- Do not read the profile alone. Its test of the days before caught steady confounding in 86% / 72% of
  draws at 0.15 but only 22% / 14% at 0.05, and it cannot catch steepening at all.
- NIV delivers pressure, and patients on high-flow oxygen can breathe hard. If either injures
  the lung, the difference is too small, not too large.
- The comparison is adjusted for S/F, not SOFA, which is not scored for never-ventilated stays.

### 3.3 The joint models and the day-by-day models read a baseline difference as injury

Script 07, and script 08 until December 22, condition on one earlier marker value (yesterday's, or the day-0 worst
value). If lung size goes with the marker's usual level (creatinine rises with age and is
higher in men; platelets are lower in both), one noisy value does not fully adjust for that
level. The remainder appears as a "gap" that ventilation did not cause. This is a known bias
of baseline adjustment: Glymour et al., Am J Epidemiol 2005
([doi:10.1093/aje/kwi187](https://doi.org/10.1093/aje/kwi187), found through PubMed).

The repository's planted worlds could not show it. They keep native baselines, which are
unrelated to λ in the synthetic tables (creatinine p = 0.27, platelets p = 0.66).

`rigor_plant_levels.R` plants a stable level difference and **no injury**. The level gradient
is 0.5 log units per unit of λ, about 8% per SD.

**Correction.** The first version of this review reported a test of "change from day 0" and called
it unbiased. That test was not valid: the panel removes day 0, so it had fitted the slope over days 1
to 7. The table below is the real test. It runs the pipeline's own code, in both forms, on 20 draws of
each world, without the death and extubation parts. Values are the mean gap over days 1 to 7
per SD of λ, toward injury, severity only.

| World (truth) | Marker | Day-0 value as a covariate (before) | **Change since day 0 (now)** | Significant now, of 20 |
|---|---|---|---|---|
| Null (0) | creatinine | 0.001 | 0.001 | 2 |
| | platelets | 0.001 | 0.000 | 0 |
| Lasting level difference (0) | creatinine | **0.005** | 0.002 | 1 |
| | platelets | 0.002 | −0.001 | 2 |
| Lasting level difference, and acute illness that resolves (0) | creatinine | **0.012** | 0.000 | 0 |
| | platelets | **0.013** | 0.001 | 0 |
| Strain, 0.15 per day (injury present) | creatinine | 0.092 | 0.090 | 20 |
| | platelets | 0.089 | 0.089 | 20 |
| Small-lunged patients arrive *acutely worse*, then recover (0) | creatinine | **−0.039** | **−0.051** | 19, toward benefit |
| | platelets | **−0.038** | **−0.050** | 17, toward benefit |

Bold: more than 3 Monte Carlo SEs from a truth of 0 (Monte Carlo SEs are 0.002 to 0.004).

- **The change since day 0 removes the false gap and keeps the true one.** It is now the default.
- **Its assumption is that the day-0 gap would have lasted.** If patients with small lungs arrive acutely
  worse and then recover, the gap closes by itself and hides injury. If they arrive acutely
  better, it opens by itself and looks like injury. The new form is somewhat more exposed
  than the old one. The day-0 gap is therefore reported beside every estimate; a large one is a
  warning. The before/after contrast helps, because it sees the days before intubation.
- With age added the estimate stays unbiased in the first four worlds but is about half as precise
  (SE 0.031 against 0.015 for creatinine), and strain was found in 20 of 20 draws for creatinine but 11 of 20 for platelets.
- The full joint model, with death and extubation, agreed with its longitudinal part to 0.03 SE in two
  single creatinine fits that passed the R-hat gate: strain 0.080 (0.053 to 0.108); lasting level
  difference with no injury 0.029 (0.000 to 0.058).

Script 07 still conditions on yesterday's value. On 15 earlier draws its false effect was 0.55 / 0.47 % per
day (creatinine / platelets) where the truth was 0, about a third of the large planted effect.
Dropping that covariate (`PBWPFVC_LAG_NO_YPREV=1`) cut it to 0.01 / 0.10 on 8 further draws. Use that
form if 07 is reported.

The day-0 value is also the worst of the first 24 hours *after* the index, so injury in the first
day is counted as baseline in either form.

### 3.4 The within-patient model in script 07 has standard errors that are too small

Over 9 null draws and two markers (18 fits), its nominal 5% test of VT/PBW × λ rejected in 22%,
22% and 50% of fits at lags of 1, 2 and 3 days. The spread of the estimates was 1.7 to 2.2 times
the reported SE. The model spends one parameter per patient on 1.8 days per patient, and the
cluster-robust variance (`cl_terms`) has no small-sample correction. This model is in each site's
returned table but not in the pooled manuscript items. Use a bias-reduced (CR2) variance or a
cluster bootstrap before reading it. Not changed here.

### 3.5 Pooling: random effects are now primary

The common-effect interval is too narrow whenever settings differ. `rigor_pooling_sim.R` gives the
coverage of the mean effect (nominal 95%; 400 draws; mean effect 1; site SE 0.35 at 3,000
patients), with the relative width of the random-effects interval.

| Between-setting SD | 3: common | 3: random (width ratio) | 5: common | 5: random | 11: common | 11: random |
|---|---|---|---|---|---|---|
| 0 | 94% | 100% (2.7×) | 94% | >99% (1.6×) | 95% | 98% (1.3×) |
| 0.2 | 89% | 100% (3.0×) | 89% | 99% (1.8×) | 88% | 96% (1.4×) |
| 0.4 | 69% | >99% (3.6×) | 74% | 96% (2.3×) | 72% | 95% (1.9×) |
| 0.8 | 45% | 96% (5.4×) | 48% | 96% (3.8×) | 47% | 96% (3.2×) |

`code/lib/pool_effects.R` now holds one rule for every pooled table and figure:

- **Three or more datasets:** random effects (REML, Hartung-Knapp), with the 95% prediction
  interval; the common effect is the sensitivity. With exactly three the interval is
  very wide, so only large effects will reach significance. Five or more is a better target.
- **Two datasets, which is the present position for lung size and injury** (the local cohort and MIMIC): random effects
  cannot work. The spread between settings cannot be estimated from two values, and the interval
  was 7 to 18 times wider than the common-effect one. The pooled row is therefore the average of those
  two datasets, labelled "average of 2 datasets". It covers *their* average correctly (94% to 96%) but
  not the effect elsewhere (46% to 94%). Lead with the two separate estimates.
- MIMIC is an older, fixed cohort. A difference between it and the modern one may be a change in
  practice. With two datasets that can be described, not tested.

### 3.6 Agreement across outcomes is not independent evidence

Age worsens death, compliance, platelets and creatinine. `SYNTHETIC_VALIDATION.md` already
shows that one shared confounder gives the full three-outcome pattern in 20 of 20 draws. The
manuscript should not present agreement as support for strain.

### 3.7 The plan and the manuscript set no longer match

- `MANUSCRIPT_ANALYSIS_PLAN.md` fixes the primary estimand as the ventilation-specific change
  in slope against the no-support control, with a decision rule. The current manuscript set
  leads with the joint models' mean gap over days 1 to 7.
- The joint-model arms changed on 16 to 18 December, after some real results had been seen.
- `SYNTHETIC_VALIDATION.md` says the joint models "remain unvalidated". They are Figure 4 and
  Table 5.
- The no-support control arm is empty for the marker slopes in the synthetic cohort (38 or 75
  controls, no estimable fit), so the plan's primary contrast has not been exercised end to end
  on these tables.
- The plan's commands point to `code/supplement/`; the scripts are now in `code/dev/`.

### 3.8 Other threats

- **Post-exposure adjustment.** SOFA uses the 24 hours after the index, so it can contain the
  effect of the first day's tidal volume. For 04 and 06 it also contains platelets and
  creatinine. Use the 24 hours before the index.
- **Model comparison.** AIC with severity only favours VT/PFVC whenever age matters, whatever
  the mechanism (section 3.1).
- **Multiplicity.** Five markers, two exposures, four or five adjustments, three lags and five
  models are reported without a stated primary test or an error-rate rule.
- **Race in PFVC.** The race term moves λ by a fixed amount for each group, so it cannot be told
  apart from any other difference in care or outcome between groups. The pipeline
  can already use GLI Global (race-neutral), off by default (`lib/sizes.R`). Turn it on for the
  primary analysis and report both.
- **Selection.** The VT/PBW 6 to 8 gate conditions on the clinician's dose. Keep the ungated
  cohort beside every primary result, not only in the supplement.

## 4. Proposed analyses

In order of value for the argument.

**Done in this change:** the joint models' change since day 0 (section 3.3), the strengthened
before/after contrast (3.2), random-effects pooling (3.5).

**Not in this paper:** the dose test (3.1), and the ARMA reanalysis, which is a separate planned
paper.

**Still proposed:**

1. **Choose the lead injury result before the next look at real data.** I would lead with script
   09's gap after intubation minus the comparison event. It is the only one here that rejects
   the main alternative explanations, and its assumption can be stated in one sentence. The joint
   model then describes the course on the ventilator.
2. **Use the outside sites as the confirmation.** Only the local cohort and MIMIC have been analysed
   for lung size and injury, so what they show is exploratory. Freeze the code, the primary outcome,
   the estimate, the adjustment set and the pooling rule; register them; then send the code
   out. Few studies of this kind have an untouched confirmation set.
3. **Compare the intubated with the comparison group** before the event: S/F, SOFA, vasopressors, age
   and λ. If they differ a lot, reweight the comparison group to match.
4. **Measure how much confounding is needed.** Estimate γ for death in the never-ventilated
   hypoxemic patients, where strain is impossible. Subtract it, and report the age effect (in
   log-odds per year) that would bring the ventilated estimate to zero. Replace the E-value,
   which assumes an unmeasured confounder; here the confounder is age, which is measured.
5. **Extend the placebo lung-size formulas to death and the slopes.** They exist, opt-in, for the
   joint models. If random weightings of age, height, sex and race predict as well as GLI, the
   result is about demographics, not the lung.
6. **Compare with a measured lung.** Where pulmonary function tests or CT volumes exist, check
   that VT over measured volume predicts better than VT/PFVC, and VT/PFVC better than VT/PBW.
7. **Correct for several primary markers** (Holm), if more than one is named primary.

## 5. Code tests

| Check | Result |
|---|---|
| Scripts 01 to 07 and 09, unmodified, CLIF 2.1 synthetic data | all finish |
| Script 08 before the day-0 change, full joint models (creatinine, PBW/PFVC form, two arms), three worlds | finish; strain found (gap 0.079, 0.053 to 0.104); null world's severity fit failed its R-hat gate (1.98); the death or extubation hazard R-hat was 1.14 to 1.88 |
| End to end from planted CLIF tables, large effect, one draw | compliance 0.97 (SE 0.04) for a truth of 1; pressure-support VT 1.01 (0.05) for 1; platelet slope 0.162 (0.020) and creatinine slope 0.124 (0.023) for 0.15; death γ 3.52 (0.37) for 3, but 4.66 (0.67) with age |
| End to end, age and race confounding, no strain, one draw | false effects as large as the true ones: death γ 3.02 (0.35), platelets 0.167 (0.020), creatinine 0.125 (0.022); severity-only AIC favours VT/PFVC by 46 |
| Pooling, three mock datasets | all 23 manuscript items made; 81 random-effects rows for script 09 match an independent calculation in Python |
| Pooling, two mock datasets | finishes, labelled "average of 2 datasets"; joint-model tables from before the day-0 change are refused and the site named |
| Pooling, sites that returned only script 03 | Tables 1, 3 and S3 made (S1 too when the ungated tables are returned); the rest named as not made |
| Script 09 with its two new parts | finishes in under half a minute |
| Script 08 with the new default: platelets, vasopressor dose, OSI, both exposures, short chains | finishes, with tables and figure |
| `causal_tests.R`, `surrogate_tests.R` | all pass |
| `injury_tests.R` | stops at "pfvc vs ptlc", with and without this change: the optional TLC size is missing for 12% of synthetic patients |
| No-support control slopes (06) | not estimable on this cohort (38 or 75 controls) |
| Within-patient model (07), null draws | **over-rejects**, 22% to 50% at 5% (section 3.4) |
| E-value table (03) | **wrong**, fixed |
| Cohort build, CLIF 3.0 | **fails**, now with a clear message |
| `PBWPFVC_JM_LME_ONLY=1` through script 08 | the fits finish, but the report step looks for the full-model file names and fails; run `joint_model/fit.R` directly |

## 6. Fixed

- **Table S3 (E-values).** The "linear age" and "spline age" columns held the same number
  since the main model took the age spline. The linear column is now a linear-age refit, and the
  E-value belongs to the main (spline) model. The spline values did not change. In the
  synthetic supplement run, the VT/PFVC hazard ratio for liberation was 0.88 (0.81 to 0.97) with
  linear age and 0.91 (0.83 to 1.00) with the spline, a difference the old table hid. The outside
  sites that returned the initial mortality analysis need to rerun it (`--stages cohorts,vt`; the
  commands are in `README.md`). Table 3's estimates are not affected.
- **CLIF 3.0.** The cohort steps match 2.1's category names. On 3.0 no patient got a PBW, and
  the build died inside the GLI equations. It now stops at once and says why. `config/README.md`
  no longer offers 3.0.
- **Table 3 legend.** Ventilator-free days are a Fine-Gray hazard ratio, not a "difference in
  days".

## 7. How to rerun

Build the synthetic cohort first (`code/01_build_cohorts.R`) under a site name that contains
`synth`. Set `PBWPFVC_SITE_NAME` to it. The scripts refuse other sites.

| Script | Tests | Time here (4 cores) |
|---|---|---|
| `rigor_plant_levels.R <seed>` | writes the level worlds as new sites; then run 06 to 09 on each | seconds |
| `rigor_levels_replicate.R <out.csv> <draws>` | the joint model's two day-0 forms over many draws of those worlds | about 25 min for 20 draws |
| `rigor_prepost_sim.R <out.csv> <draws>` | script 09 with its two new parts, seven worlds | about 11 min for 200 draws on one core |
| `rigor_slopes_sim.R <out.csv> <draws>` | 06 and 09 under five worlds | about 6 min for 200 draws |
| `rigor_mortality_sim.R <out.csv> <draws> <draws at 25,000>` | 04 and the dose test | about 20 min |
| `rigor_pooling_sim.R <out.csv>` | common-effect and random-effects intervals | about 6 min for 400 draws |

bash or zsh:

```bash
PBWPFVC_SITE_NAME=synth21 uvr run code/dev/rigor_slopes_sim.R slopes.csv 100
```

PowerShell:

```powershell
$env:PBWPFVC_SITE_NAME = "synth21"; uvr run code/dev/rigor_slopes_sim.R slopes.csv 100
```

## 8. Limits of these tests

- One synthetic site, CLIF 2.1, Linux, R 4.5.2 (the lockfile names 4.6.0). CLIF 3.0 was run and
  stops at the cohort step. Windows and macOS were reviewed, not run.
- The size of the real level gradient, and of the real age effect on death, is not known here.
  The tests show which designs *can* be fooled and by how much per unit, not that the real
  results were.
- The planted effects have the models' own shape, so recovery is a best case.
