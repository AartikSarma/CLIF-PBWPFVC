# Scientific-rigor review and ground-truth tests

Every number here comes from synthetic CLIF 2.1 data with planted outcomes, or from the
native synthetic tables, which contain no lung-size effect. None describes real patients.

λ = log(PBW/PFVC). "Injury direction" means falling platelets or rising creatinine.

## 1. Bottom line

- **The code recovers planted strain.** Slopes, compliance, pressure-support tidal volume and
  mortality are close to the truth when strain is what was planted.
- **The analyses do not yet separate strain from age.** When death or marker slopes depend on age
  and race and strain does nothing, the severity-only results are falsely positive in 100% of
  draws (slope gradient as large as the repository's large plant). Adding age leaves 69% for
  death and 98% to 100% for slopes.
- **There is a usable test the pipeline does not report:** the coefficient on tidal volume
  itself. It stayed near 5% in those false worlds, with the same power as the age-adjusted
  estimate. Its own weakness is confounding by indication.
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

Strain does have one. If harm runs through VT/PFVC, then **tidal volume itself must carry the
effect**: log(VT/PFVC) = log VT − log PFVC, so the two coefficients are equal and opposite.
Age and race can move the PFVC term, but once they are in the model they cannot give log VT a
coefficient. The dose is still there to be used: log(VT/PBW) has an SD of 0.083, and it is still 0.083 after
flexible adjustment for age, sex, race and height.

The pipeline puts log VT in the mortality model but does not report its coefficient.

## 3. Findings, most serious first

### 3.1 The mortality analysis cannot reject confounding by age or race

`rigor_mortality_sim.R` redraws death on the synthetic cohort's own covariates and tidal
volumes. γ is what script 04 reports. The dose test is the log VT coefficient with age, sex,
race and height all held flexibly. Rejection is two-sided at 5%; 200 draws at one site (2,355
patients), 60 draws at 25,000.

| World (truth) | γ, severity only | γ, + age | Dose test | Dose test, 25,000 |
|---|---|---|---|---|
| Null | 4% | 5% | 6% | 7% |
| Age and race raise death, **no strain** | **100%** (mean 3.03) | **69%** (mean 1.60) | 7% (mean −0.03) | 2% |
| Strain, θ = 1 | 83% | 35% | 41% | 100% |
| Strain, θ = 2 | 100% | 91% | 86% | 100% |
| Strain, θ = 3 | 100% | 98% | 99% | 100% |
| Sicker patients get smaller breaths, **no strain** | 5% | 4% | **56%, toward benefit** (mean −1.33) | 100%, toward benefit |
| The same, with strain θ = 2 | 100% | 86% | 12% (mean 0.57) | 93% (mean 0.60) |

- γ is fooled by demographics and not by the choice of dose. The dose test is the reverse. Each
  covers the other's failure, so the two belong side by side.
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

### 3.2 The slope analysis has the same problem, and the before/after contrast is underpowered

`rigor_slopes_sim.R` redraws both markers and refits the pipeline's own functions (200 draws).
The table gives the share of draws significant at 5%, as creatinine / platelets.

| World (truth) | Effect per day | 06 slope, severity only | 06 slope, + age | 09 change at intubation | Log VT coefficient of the same 06 fit |
|---|---|---|---|---|---|
| Null | 0 | 4% / 8% | 6% / 4% | 5% / 6% | 5% / 5% |
| Strain | 0.05 | 85% / 78% | 36% / 29% | 20% / 14% | 35% / 27% |
| Strain | 0.15 | 100% / 100% | 100% / 97% | 89% / 59% | 100% / 100% |
| Older patients worsen anyway, **no strain** | 0.15 | **100% / 100%** | **100% / 98%** | 4% / 9% | 8% / 4% |
| Illness steepens at intubation, **no strain** | 0.15 | **100% / 100%** | **100% / 98%** | **93% / 68%** | 6% / 6% |

- Script 06 recovers a true effect without bias (0.149 for 0.15, coverage 95% to 96%). It cannot tell
  strain from demographics, with or without age.
- Script 09 rejects constant confounding, but it misses a small true effect in 80% to
  86% of draws. It is also fooled when the illness itself steepens at intubation.
- The log VT coefficient rejects both false worlds and has the same power as the age-adjusted
  slope. The pipeline already estimates it (`fit_twoterm` returns it as `g`), but 06 does not
  report it.
- Patients leaving early because they worsen moved 06's estimate by 6% to 12%, toward zero.

Script 09 needs labs both before and after intubation. In the synthetic cohort 172 of 2,306 patients
qualify for platelets and 293 for creatinine. These are the patients who deteriorated on the
ward, so they are also a selected group.

### 3.3 The joint models and the day-by-day models read a baseline difference as injury

Scripts 07 and 08 condition on one earlier marker value (yesterday's, or the day-0 worst
value). If lung size goes with the marker's usual level (creatinine rises with age and is
higher in men; platelets are lower in both), one noisy value does not fully adjust for that
level. The remainder appears as a "gap" that ventilation did not cause. This is a known bias
of baseline adjustment: Glymour et al., Am J Epidemiol 2005
([doi:10.1093/aje/kwi187](https://doi.org/10.1093/aje/kwi187), found through PubMed).

The repository's planted worlds could not show it. They keep native baselines, which are
unrelated to λ in the synthetic tables (creatinine p = 0.27, platelets p = 0.66).

`rigor_plant_levels.R` plants a stable level difference and **no injury**. The level gradient
is 0.5 log units per unit of λ, about 8% per SD.

`rigor_levels_replicate.R` ran the real scripts 07 and 08 on 15 draws of each world. Script 08
was run without its survival part. In the two worlds where the full joint model was also fitted
and passed the R-hat gate, the two agreed to within 0.1 SE. Values are means in the injury direction.

| World (truth) | Marker | 08 mean gap, per SD of λ | 07 λ, % per day per 0.1 | Proposed: change from day 0, per SD |
|---|---|---|---|---|
| Null (0) | creatinine | 0.002 | −0.04 | −0.001 |
| | platelets | 0.003 | −0.02 | 0.001 |
| Level difference, stable (0) | creatinine | 0.006 | **0.26** | −0.001 |
| | platelets | 0.001 | 0.13 | 0.000 |
| Level difference, acute deviation that resolves (0) | creatinine | **0.013** | **0.55** | −0.002 |
| | platelets | **0.012** | **0.47** | 0.005 |
| Strain, 0.15 per day (injury present) | creatinine | 0.093 | 1.73 | 0.091 |
| | platelets | 0.086 | 1.40 | 0.093 |

Bold: more than 4 Monte Carlo SEs from the truth of 0. The largest Monte Carlo SEs in the
no-injury rows are 0.003 for 08, 0.11 for 07 and 0.003 for the proposed estimand.

- With no injury, 08's false gap is about 14% of the gap from the large planted effect (0.15 per
  day). That is about 40% of what the small plant (0.05 per day) would give.
- 07's false effect is about a third of the large plant's, so about as big as the small plant's
  whole effect. Age adjustment does not remove it (0.58 and 0.46).
- At one site the 08 bias is within noise in most draws: 3 of 30 false gaps passed 1.96 SEs
  (SE 0.013). Pooling shrinks the noise but not the bias.
- The full joint model does not protect against it. On one further draw it gave a creatinine gap
  of 0.034 (95% CrI 0.007 to 0.060) with no injury planted, and passed the R-hat gate. That draw
  was larger than average.
- The proposed estimand had no detectable bias and still found the strain in every draw.

The day-0 value is also the worst of the first 24 hours *after* the index, so conditioning on
it removes any early effect of ventilation as well.

### 3.4 The within-patient model in script 07 has standard errors that are too small

Over 9 null draws and two markers (18 fits), its nominal 5% test of VT/PBW × λ rejected in 22%,
22% and 50% of fits at lags of 1, 2 and 3 days. The spread of the estimates was 1.7 to 2.2 times
the reported SE. The model spends one parameter per patient on 1.8 days per patient, and the
cluster-robust variance (`cl_terms`) has no small-sample correction. This model is in each site's
returned table but not in the pooled manuscript items. Use a bias-reduced (CR2) variance or a
cluster bootstrap before reading it. Not changed here.

### 3.5 Common-effect pooling is too confident if sites differ

The pooling scripts report the common-effect interval as primary. `rigor_pooling_sim.R` gives
its coverage of the mean effect (nominal 95%; 500 draws; mean effect 1; site SE 0.35 at 3,000
patients).

| Between-site SD | 3 sites, common | 3 sites, random | 11 sites, common | 11 sites, random |
|---|---|---|---|---|
| 0 | 95% | 95% | 97% | 97% |
| 0.2 | 89% | 93% | 87% | 94% |
| 0.4 | 71% | 93% | 73% | 95% |
| 0.8 | 47% | 92% | 44% | 93% |

With no true effect and a between-site SD of 0.4, the common-effect test is "significant" in 30%
of draws at 3 sites and 26% at 11. The random-effects interval costs little at 11 sites (width
0.43 against 0.37 when the sites agree).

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

1. **Report the dose signature as a co-primary result.** For death and for each marker slope,
   put the log VT coefficient (age, sex, race and height all in the model) beside γ.

   | γ | log VT coefficient | Reading |
   |---|---|---|
   | > 0 | > 0, similar size | what strain predicts |
   | > 0 | interval excludes γ, includes 0 | demographic confounding |
   | > 0 | < 0 | confounding by indication; not interpretable as is |
   | > 0 | interval includes both 0 and γ | cannot tell; say so |

   One site detects θ = 2 in 86% of draws. Pooled data should detect θ = 1.
2. **Change the joint models' estimand to the change from day 0.** Keep day 0 as an outcome row
   and let λ have its own level there; the estimand is how λ's gap grows after day 0. In 07, use
   the change in the marker without yesterday's value as a covariate (`PBWPFVC_LAG_NO_YPREV=1`
   adds this fit). Tested on 8 further draws, λ at lag 1, creatinine / platelets: with no injury
   planted the false effect fell from 0.52 / 0.67 to 0.01 / 0.10 % per day, and with strain
   planted it kept 1.36 / 1.23 of 1.60 / 1.43. With age added, platelets still showed 0.47
   (Monte Carlo SE 0.17) without injury, so it is better but not proven clean.
   Report the λ gradient of the day-0 value beside it (06 already computes it).
3. **Use randomised tidal volumes.** In the ARMA trial (6 against 12 mL/kg PBW), test whether
   the benefit of low tidal volume grows with λ. Randomisation removes confounding by
   indication, and arm-by-age, arm-by-sex and arm-by-race terms show which input carries the
   interaction. This is the only design here that can speak to the scaler itself.
4. **Strengthen the before/after contrast.**
   - Pool it, and state its minimum detectable effect beside every "flat" pre-period.
   - Plot λ's gradient by day from −3 to +7 instead of two averages.
   - Add a placebo event: the start of high-flow oxygen or non-invasive ventilation in patients
     never intubated. A gradient that steepens there too is illness, not the ventilator.
5. **Measure how much confounding is needed.** Estimate γ for death in the never-ventilated
   hypoxemic patients, where strain is impossible. Subtract it, and report the age effect (in
   log-odds per year) that would bring the ventilated estimate to zero. Replace the E-value,
   which assumes an unmeasured confounder; here the confounder is age, which is measured.
6. **Make random effects primary**, with a prediction interval, and keep the common effect as the
   sensitivity.
7. **Extend the placebo lung-size formulas to death and the slopes.** They exist, opt-in, for the
   joint models. If random weightings of age, height, sex and race predict as well as GLI, the
   result is about demographics, not the lung.
8. **Compare with a measured lung.** Where pulmonary function tests or CT volumes exist, check
   that VT over measured volume predicts better than VT/PFVC, and VT/PFVC better than VT/PBW.
9. **Register one updated plan before the next site returns data.** One primary outcome, one
   estimand, one adjustment set, one pooling rule, and Holm correction for co-primary markers.
   Label everything run on data already seen as exploratory.

## 5. Code tests

| Check | Result |
|---|---|
| Scripts 01 to 07 and 09, unmodified, CLIF 2.1 synthetic data | all finish |
| Script 08, full joint models (creatinine, PBW/PFVC form, two arms), three worlds | finish; strain found (gap 0.079, 0.053 to 0.104); null world's severity fit failed its R-hat gate (1.98); the death or extubation hazard R-hat was 1.14 to 1.88 |
| End to end from planted CLIF tables, large effect, one draw | compliance 0.97 (SE 0.04) for a truth of 1; pressure-support VT 1.01 (0.05) for 1; platelet slope 0.162 (0.020) and creatinine slope 0.124 (0.023) for 0.15; death γ 3.52 (0.37) for 3, but 4.66 (0.67) with age |
| End to end, age and race confounding, no strain, one draw | false effects as large as the true ones: death γ 3.02 (0.35), platelets 0.167 (0.020), creatinine 0.125 (0.022); severity-only AIC favours VT/PFVC by 46 |
| Pooling run on three mock sites | finishes; 25 surrogate and 25 slope rows match an independent inverse-variance calculation; Table S8 needs script 09 tables the mock does not make |
| No-support control slopes (06) | not estimable on this cohort (38 or 75 controls) |
| Within-patient model (07), null draws | **over-rejects**, 22% to 50% at 5% (section 3.4) |
| E-value table (03) | **wrong**, fixed |
| Cohort build, CLIF 3.0 | **fails**, now with a clear message |
| `PBWPFVC_JM_LME_ONLY=1` through script 08 | the fits finish, but the report step looks for the full-model file names and fails; run `joint_model/fit.R` directly |

## 6. Fixed in this change

- **Table S3 (E-values).** The "linear age" and "spline age" columns held the same number
  since the main model took the age spline. The linear column is now a linear-age refit, and the
  E-value belongs to the main (spline) model. The spline values did not change. In the
  synthetic supplement run, the VT/PFVC hazard ratio for liberation was 0.88 (0.81 to 0.97) with
  linear age and 0.91 (0.83 to 1.00) with the spline, a difference the old table hid. Sites
  need to rerun script 03 to correct their returned table.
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
| `rigor_levels_replicate.R <out.csv> <draws>` | 07 and 08 over many draws of those worlds | about 20 min for 15 draws |
| `rigor_slopes_sim.R <out.csv> <draws>` | 06 and 09 under five worlds | about 6 min for 200 draws |
| `rigor_mortality_sim.R <out.csv> <draws> <draws at 25,000>` | 04 and the proposed dose test | about 20 min |
| `rigor_pooling_sim.R <out.csv>` | common-effect and random-effects intervals | about 2 min |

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
