# Manuscript analysis plan: lung strain and organ injury

This plan fixes the manuscript's tables, figures and readings before the analyses it
lists are run on real data (see section 6 for what has already been seen). The
methods are in `CAUSAL_TESTBED_PROTOCOL.md` (PFVC designs) and
`DENOMINATOR_SIM_PROTOCOL.md` (three candidate denominators). `manuscript_tables.R`
builds every item below from a site's result files with the same code for synthetic
and real sites. A table cannot drift from the plan, because no number in it is typed
by hand.

## Amendment, December 25, 2026: the lead injury result

Where this section and the rest of the plan differ, this section holds.

- **Lead estimate:** the lung-size gap that opens after intubation (mean of days 0 to 6, against the
  last 24 hours before), minus the gap that opens after starting high-flow oxygen or
  non-invasive ventilation in hypoxemic patients who are never intubated. Script 09, `difference in
  mean gaps` in `prepost_comparison_`; Figure 4 and Table 5.
- **Exposure:** λ = log(PBW/PFVC) at a fixed PBW, with the index VT/PBW held. **Adjustment:** S/F. PFVC alone and the
  arms adding age, sex, race or height are secondary.
- **Markers:** platelets primary and creatinine co-primary, as in section 1. Vasopressor dose is secondary.
- **Assumption:** without the ventilator, the gap would have widened equally in both groups. If the
  intubated were worsening faster for other reasons, part of that would look like strain.
- **Second:** the joint models' change since day 0 (Figure 5, Table 6), the course on the ventilator.
- **Pooling:** random effects from three datasets up, with a prediction interval; with two, each
  dataset's estimate first and their average beside it. This replaces the pooling rule in section 5.
- **Why it changed:** in simulation the slopes in section 1 and the joint models could not tell
  strain from age, or from illness that steepens at intubation; this contrast largely could
  (`RIGOR_REVIEW.md`, section 3.2).
- **What was already seen:** earlier injury results in the local cohort and MIMIC, so this estimate is
  exploratory there. Outside sites have not run the injury analyses and can confirm it,
  if this plan is frozen and registered before the code goes out.
- **Two primary markers, one 5% error rate:** Holm's correction, two-sided, on the pooled lead
  estimate. The marker with the smaller p value must reach p < 0.025; only then is the other
  tested, at p < 0.05. The hypothesis is supported if either marker passes *toward injury*. A
  marker that cannot be estimated still counts as one of the two. Confidence intervals are not
  corrected. Every other marker, exposure and adjustment is secondary, with uncorrected p values.

## 1. Question and estimand

**Question.** At a fixed VT/PBW, does a larger tidal volume relative to predicted lung
size (a larger λ = log(PBW / predicted volume)) make the organ-injury markers worsen
faster while patients are ventilated?

**Primary estimand.** The ventilation-specific change in the daily slope of the log
marker per log unit of λ:
- primary marker: platelets (injury negative);
- co-primary marker: creatinine (injury positive);
- predicted volume: PFVC (GLI 2012);
- reported with VT/PBW held and with it dropped.

**Secondary estimand.** Which predicted volume carries the effect: PFVC, PFVC at age
25, or TLC (GLI 2021).

## 2. Run order at a site

**Outcome-blind steps:**
1. Scripts 01–03 for the ventilated cohort and for `PBWPFVC_COHORT=nosupport`.
2. `causal_tests.R`. It must print "all tests passed".
3. `causal_denominator_sim.R` and `causal_testbed.R`. They calibrate to the site's
   sampling and noise but plant their own truth; neither reads the λ–outcome
   association.

**Outcome step:**

4. `causal_triangulation.R`. This is the first and only step that reads the
   association. Its outputs are final once written: no design, threshold or sample is
   changed after it.

**Assembly:**

5. `manuscript_tables.R`.

The two simulation scripts take hours; run them before step 4 so that each site's
operating characteristics are fixed before its estimates exist.

```bash
uvr run code/supplement/causal_tests.R
```
```bash
uvr run code/supplement/causal_denominator_sim.R
```
```bash
uvr run code/supplement/causal_testbed.R
```
```bash
uvr run code/supplement/causal_triangulation.R
```
```bash
uvr run code/supplement/manuscript_tables.R
```

The commands are the same in PowerShell. Settings are environment variables: in bash,
`export PBWPFVC_DENOM_REPS=500`; in PowerShell, `$env:PBWPFVC_DENOM_REPS = "500"`.

## 3. Main tables and figures

| Item | Shows | Built from |
|---|---|---|
| **Table 1** | The cohort by arm (ventilated; no-support control): age, sex, race, height, PBW, PFVC, PFVC at 25, TLC, VT/PBW, VT/PFVC, SOFA, SpO2/FiO2. Counts under 10 masked | `causal_triangulation_cohort_` |
| **Table 2** | Each design, the assumption under which it fails, and its simulated operating characteristics at this site: false-positive rate under the null and under its worst negative scenario, and power, bias and coverage with strain on PFVC | `causal_denominator_sim_operating_` |
| **Table 3** | The site's estimates by design and marker, VT/PBW held and dropped, with the decision rule's verdict | `causal_triangulation_estimates_`, `_rule_` |
| **Table 4** | The three candidate denominators. For each: alone, per log unit and per SD of its λ; in one model; whether the others add to it; which is selected and named; and how often simulation selects and names it when it is true | `causal_triangulation_denominator_comparison_`, `causal_denominator_sim_discrimination_` |
| **Figure 1** | Forest plot of Table 3 | as Table 3 |
| **Figure 2** | Planted-truth simulation: share of sites significant in the direction of injury, by scenario (negative, inseparable, positive), design and analysis denominator | `causal_denominator_sim_operating_` |
| **Figure 3** | Each candidate denominator at the site, per SD of its λ | as Table 4 |

## 4. Supplement

| Item | Shows |
|---|---|
| S1 | Identifiability: what is left of each λ after each freed input (no outcome read) |
| S2 | Every simulated scenario and its parameters |
| S3 | Operating characteristics of every design on every analysis denominator: estimand, bias, SEs, coverage, rejection, MDE, verdict |
| S4 | The decision rule and two single-analysis readings, by scenario and analysis denominator |
| S5 | Discrimination: selected, rejected as sufficient, named |
| S6 | Realism: the simulated sites against the real one |
| S7 | The time course by segment |
| S8 | Analyses without simulated operating characteristics, each labelled NOT SIMULATED: PBW and PFVC as separate terms (ρ), the age-mediation split, the aeration designs |

**Also reported, from the scripts' own outputs:**
- `causal_testbed.R`'s full PFVC study (stress, power, time course, illness-death,
  multisite);
- `causal_longitudinal.R` (within-patient tidal-volume changes; specification fixed in
  its header; not simulated);
- `causal_practice_cells.R` (unit × year instrument; a diagnostic, not an estimate).

## 5. Readings fixed now

**The hypothesis.**
- Supported at a site only if the decision rule holds with VT/PBW held and with it
  dropped, on PFVC (`CAUSAL_TESTBED_PROTOCOL.md`, section 6).
- The estimates are reported with 95% CIs whatever the verdict. The verdict summarises
  them; it does not replace them.

**The rule on the other candidates.** Applied on PFVC at age 25 and on TLC, it is
secondary. A verdict on another denominator is read against that denominator's
simulated power in Table 2 and S4. Where simulated power is under 50%, "does not
support" is reported as uninformative, not as evidence against.

**The denominator.**
- Primary reading: `control_did`, held and dropped.
- A candidate is named when it is the only one whose sufficiency test is not rejected
  at 5%.
- Otherwise the denominators are reported as not separable at this site.
- The selected candidate (smallest residual SD) is reported beside it, never alone.

**Negative scenarios that the rule fails.** If simulation shows a false-positive rate
above 5% for a scenario, every reading of the hypothesis at that site names that
scenario as an alternative explanation that it cannot exclude. This includes the
inseparable scenarios: a ventilation effect in a candidate's own demographic
proportions that is not strain.

**Pooling across sites.**
- Common-effect inverse variance for two or three sites, DerSimonian–Laird for more
  (`CAUSAL_TESTBED_PROTOCOL.md`, section 7).
- The multisite stage showed that the common-effect pool under-covers when the effect
  varies, so with heterogeneity the random-effects interval is the one reported.

## 6. What has already been seen

**Seen, so these readings are not outcome-blind there:**
- At UCSF and MIMIC-IV, the PFVC designs of `causal_triangulation.R` (both markers),
  its single-candidate denominator fits, and the separate-terms, age-mediation and
  aeration checks;
- at UCSF, the practice-cell diagnostic.

**Not seen at any site:**
- Tables 2 and 4;
- Figures 2 and 3;
- supplements S1–S6.

Every reading at every other site is outcome-blind.

## 7. Known limits that the manuscript states

- **Age range.** TLC is not defined over 80, so the denominator comparison uses
  patients aged 18–80. The PFVC analyses use 18–89.
- **Separability of PFVC and PFVC at age 25.** They differ almost only by GLI's age
  term, so they can be told apart only by designs that do not free age.
- **TLC's signal.** TLC's λ varies about a quarter as much as PFVC's at a fixed
  VT/PBW, so a strain effect on TLC is hard to detect at any one site.
- **Inseparable paths.** No design separates strain from a ventilation effect that
  follows a candidate's demographic proportions for another reason.
- **Calibration.** The simulation is calibrated to the site's sampling and noise. On
  synthetic CLIF those are synthetic.
