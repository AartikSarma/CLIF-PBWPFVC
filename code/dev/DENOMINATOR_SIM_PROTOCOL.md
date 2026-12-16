# Simulation protocol: which lung volume sets strain?

This is the protocol for `causal_denominator_sim.R`, written and committed before its
first full run. It extends `CAUSAL_TESTBED_PROTOCOL.md`, which tested the designs with
strain planted on PFVC only. It follows the same ADEMP layout (Morris, White and
Crowther, *Statistics in Medicine* 2019). Runs of 3 and 20 replicates on synthetic CLIF
were used to find coding errors and to time the study, not to choose scenarios,
designs or thresholds. Anything changed after the first full run will be listed in a
final section, with its reason, as not pre-specified.

## 1. Aims

At a fixed VT/PBW, VT over a predicted lung volume moves only with
λ = log(PBW / predicted volume). Three volumes are candidates for the one that sets
strain:

| Candidate | Equation | Inputs | Note |
|---|---|---|---|
| `pfvc` | GLI 2012 FVC | age, sex, race, height | the primary denominator |
| `pfvc_age25` | GLI 2012 FVC at age 25 | sex, race, height | structural size without the age decline |
| `tlc` | GLI 2021 TLC | age, sex, height | no race term; defined to age 80 |

The simulation asks, for each candidate as the truth:

1. **Detection.** Does each design detect strain when it is planted on that volume, and
   with which analysis denominator? (positive scenarios)
2. **False positives.** Which confounders make a design, or the decision rule, report
   strain when there is none? (negative scenarios)
3. **Discrimination.** Does the denominator comparison name the true volume, and how
   often does it name a wrong one?
4. **Limits.** What cannot be separated by any design at a site of this size? This is
   answered partly before any outcome is simulated, by the identifiability table
   (section 2).

## 2. Identifiability, before any outcome

`denominator_identifiability()` reports, from the site's patients alone:
- each λ's SD in the ventilated;
- the correlations between the three;
- the share of each λ's SD left after each input a design frees (age, sex, race,
  height), after the adjusted design's demographics, and after all four.

On synthetic CLIF (2,036 ventilated, aged 18–80), for example:
- TLC's λ has a quarter of PFVC's SD (0.036 against 0.138), because TLC, like PBW, is
  mostly height and sex.
- PFVC at age 25 keeps almost none of its SD once race is freed (0.55 left), and
  PFVC keeps 0.59 once age is freed.
- PFVC and PFVC at age 25 differ almost only by GLI's age term (R² of the difference on
  demographics 0.99). A design that frees age cannot tell them apart.

These are properties of the equations and the case mix, not findings. Each site
writes its own table (`causal_triangulation_denominator_identifiability_<site>.csv`),
and any design-by-candidate cell with little variation left is read as not
identifiable, not as a null.

## 3. Data-generating mechanisms

The generator is `causal_generator.R`, unchanged except:
- `denominator = "tlc"`: strain follows GLI 2021 TLC;
- the confounding indices `gli_age25`, `tlc`, `black` and `height`;
- it returns, beside each simulated measurement, the planted strain effect alone at
  that time (`y_strain`).

All scenarios use the realistic base of `CAUSAL_TESTBED_PROTOCOL.md`, section 2:
- curved trajectories;
- autocorrelated, heavy-tailed errors;
- an unmeasured severity on the slope;
- unmodelled variation in lung size (SD 0.13);
- measurement, liberation and death that depend on the marker.

The generator is tuned to the site at no effect.

**Sample.** Only patients in whom every candidate is defined, which excludes those
over 80. All nine truth-by-analysis cells therefore use one sample.

**Effect size.** Strain is β × log(VT / true volume) per day on the ventilator, with
β = 0.15 in the direction of injury: the same β per log unit of strain whichever
volume is true. Because TLC's λ varies a quarter as much, the same β gives TLC a
quarter of the signal at a fixed VT/PBW. That is a property of the hypothesis, not a
choice of the simulation, and the power stage (0.5, 2 and 4 times β) shows what it
costs.

**Confounder size.** Each confounder is sized once, in outcome units. Its slope per SD
of its index equals β times the SD of PFVC's λ, so it moves the marker as much as
strain on PFVC does. It is signed so that the unadjusted PFVC model reads it as
injury, and the same size is used for every truth and analysis denominator. This
replaces the testbed's `d = β·var(λ)/cov(λ, index)`, which diverges for an index
nearly uncorrelated with λ.

**Scenarios** (stage `matrix`, 20; stage `power`, 9):

| Kind | Scenario | What is planted |
|---|---|---|
| negative | `null` | nothing |
| negative | `age_everywhere` | an age slope in every phase, both cohorts |
| negative | `age_sicker` | the same, with the control at 30% of it |
| negative | `age_ventilation` | an age slope on the ventilator only |
| negative | `sex_ventilation`, `black_ventilation`, `height_ventilation` | one input's slope on the ventilator only |
| negative | `vt_by_severity` | tidal volume set by predicted size and the unmeasured severity |
| inseparable | `pfvc_ventilation`, `pfvc_age25_ventilation`, `tlc_ventilation` | a ventilation effect in exactly one candidate's proportions that is not strain |
| positive | `strain_<candidate>` | strain on that candidate |
| positive | `strain_<candidate> + age_everywhere` | with the age confounder |
| positive | `strain_<candidate> + vt_by_severity` | with tidal volume set by severity |
| power | `strain_<candidate> x k` | strain at k = 0.5, 2, 4 times β |

The inseparable scenarios are, by construction, strain on a demographic composite
without lung strain. No design separates them from strain. They are reported so that
their rates are not hidden.

## 4. Estimands

**A design's own estimand.** For each design, analysis denominator and VT/PBW
handling (held or dropped), the estimand is the estimate that design returns when
fitted to the planted strain effect alone (`y_strain`), at the same measurement times,
for the same patients. With the true denominator and a linear effect this is β (unit
tests, section 8). With another denominator it is the part of the true strain gradient
that the design sees on that denominator, given whatever else the design holds fixed.
For example, a design that frees age, analysed on PFVC, when strain is on PFVC at age
25, sees the gradient along race, sex and height alone. Bias, coverage and model SE are
scored against this estimand, replicate by replicate, and its mean is reported
(`truth`).

**Detection** is scored separately from bias: the share of sites significant in the
direction of injury (`injury_rate`, one-sided 2.5%), whatever the estimand.

## 5. Methods

**Designs.** The ten designs of `causal_common.R` that read λ:
- `unadjusted` and `adjusted`;
- `control_did`, `within_onoff` and `off_reversal`;
- `free_age`, and `free_age_did`, `free_sex_did`, `free_race_did`, `free_height_did`.

Each is fitted on each candidate's λ, with VT/PBW held and dropped. The fingerprint and
the triple difference do not depend on the denominator and are left to
`causal_testbed.R`.

**Decision rule.** The rule of `CAUSAL_TESTBED_PROTOCOL.md`, section 6, required with
VT/PBW held and with it dropped, applied separately on each analysis denominator.
Beside it, two single-analysis readings: the unadjusted model alone and the control
contrast alone.

**Denominator comparison.** `fit_denominator_comparison()` is run for `unadjusted`,
`control_did` and `off_reversal`, held and dropped. For each design it fits:
- each candidate alone. The **selected** candidate is the one with the smallest
  residual SD; with the other terms identical, this is the largest least-squares t;
- all three in one model, with Wald tests:
  - **sufficiency** of each candidate (2 df: the other two add nothing);
  - **any** (3 df: all three zero).

A candidate is **named** at a site when it is the only one not rejected as sufficient
at 5% (`unique_survivor`).

**Primary reading of the comparison:** `control_did`, VT/PBW held and dropped. The
others are reported beside it.

**Replicates.** 500 per scenario and marker (platelets, creatinine). The Monte Carlo
SE of a 2.5% rate is 0.7 percentage points, and of any rate at most 2.2. Replicate r of
scenario c has seed 20261128 + 100000·c + r.

## 6. Performance measures

Per marker, scenario, VT/PBW handling, analysis denominator and design:
- the measures of the testbed (section 5 there): bias, empirical and model SE,
  coverage, two-sided rejection and MDE, each with its Monte Carlo SE;
- `injury_rate` (one-sided, direction of injury) and `harm_opposite_rate`;
- `n_not_estimable`;
- a verdict per cell, with the testbed's thresholds: biased, undercovers,
  underpowered or ok.

Per scenario and analysis denominator: the rule's "supports" rate, with its Monte
Carlo SE.

Per scenario, comparison design and VT/PBW handling, the shares of sites in which each
candidate is:
- selected;
- rejected as sufficient;
- named.

**What would count as working, fixed now:**

| Question | Target |
|---|---|
| A design is valid for a negative scenario | `injury_rate` within 3 Monte Carlo SEs of 2.5% |
| The rule is valid | "supports" rate at most 5% in every negative scenario |
| The rule has power | "supports" rate at least 80% under `strain_pfvc` on the PFVC analysis |
| The comparison discriminates | the true candidate selected in at least 80% of positive sites, and named in at least 50% |
| Inseparable scenarios | no target; their rates are reported |

A target that is missed is reported as missed. The rule and the comparison are not
changed in response.

## 7. Outputs

`causal_denominator_sim_{identifiability, scenarios, operating, decision,
discrimination, realism}_<site>.csv` and a PDF. Monte Carlo summaries only. On real
data, `causal_triangulation.R` writes the same comparison
(`causal_triangulation_denominator_comparison_<site>.csv`) and identifiability table,
computed by the same functions. `manuscript_tables.R` assembles both into the
manuscript's tables and figures (MANUSCRIPT_ANALYSIS_PLAN.md).

## 8. Verification

`causal_tests.R`, section 14, with no noise and strain planted on each candidate:
- the matched analysis returns β in every design;
- every design's estimate equals its own estimand on every analysis denominator;
- the joint model returns β on the true candidate and zero on the others, and the
  comparison selects the true candidate;
- the new confounding indices are centred.

## 9. Limits

- **Calibration.** Until the study is run at a site with real data, the measurement
  grid, noise and exit rates are those of synthetic CLIF.
- **Hazards.** As in the testbed, death and liberation depend log-linearly on how much
  worse the marker is.
- **Age range.** Patients over 80 are left out, because TLC is not defined for them.
  At sites with many such patients, the PFVC-only analyses of the testbed use more of
  the cohort than this study can.
- **Other denominators.** FRC and alveolar volume, which `causal_triangulation.R` also
  reports, are not simulated.
- **Separability of PFVC and PFVC at age 25.** They differ almost only by GLI's age
  term, so separating them rests on the designs that do not free age. Those designs
  are exactly the ones that age confounding biases. The age confounder scenarios show
  what that costs.
- **Analyses not simulated.** These are reported on real data without simulated
  operating characteristics and are labelled so in every table:
  - the separate-terms and ρ check;
  - the age-mediation split;
  - the aeration designs;
  - the longitudinal tidal-volume design;
  - the practice-cell instrument;
  - the vasopressor and OSI outcomes.

## 10. What has been seen on real data

**Already seen, so not outcome-blind at these sites:**
- At UCSF and at MIMIC-IV, the PFVC designs of `causal_triangulation.R`, including
  its single-candidate denominator fits;
- PFVC at age 25, discussed after those runs;
- the age-mediation, aeration and separate-terms checks;
- at UCSF only, the practice-cell diagnostic.

**Not yet seen at any site:**
- the joint comparison;
- the sufficiency tests;
- the "named" reading;
- the rule applied on each denominator.

These and this protocol are fixed before any of them is run on real data. At every
other site, all of it is outcome-blind.

## 11. Results

Results of the first full run on synthetic CLIF are reported in
`DENOMINATOR_SIM_RESULTS.md`, apart from this protocol and marked as not
pre-specified. Nothing above was changed after that run.
