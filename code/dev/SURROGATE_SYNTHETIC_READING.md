> **2026-12-10: FRC dropped.** FRC is no longer a candidate in any analysis (it rises with age while functional lung volume falls; the plan's latest amendment). The FRC results below are the record of what was run and are not to be reported.

**This report is synthetic.** Synthetic CLIF has no respiratory physiology. The
numbers show whether the methods behave as intended. They say nothing about
patients.

**Design.**
- **PBW is the biased surrogate in every world and is never the truth.** The
  question each world answers is which alternative does better.
- There are three sites, all resamples of synthetic CLIF (ages 18–89). Each has:
  - a native world, in which nothing is planted;
  - five planted worlds, one per alternative: PFVC, PFVC at 25, alveolar volume, TLC
    and FRC. In each, the planted size × lognormal noise (SD 0.13) is the true lung
    size. It sets compliance, spontaneous tidal volume and the strain term in death.
- Sections 1–9 show the PFVC-planted world in detail. Section 10 compares all five
  planted truths, and section 11 is the recovery grid.
- The plan and its two amendments (`SURROGATE_PLAN.md`) were fixed before the runs
  they govern. Deviations are listed at the end.

**How to read the models.**
- The two-term model is Y = b1·log PBW + b2·log alt. If alt is the size Y scales
  with, b1 = 0 (PBW adds nothing) and b2 = 1.
- The direct comparison (section 7) puts two alternatives in one model. It says
  which one carries the signal, or that they cannot be told apart.

**Valid ranges.**
- Each analysis uses the ages where its sizes are defined: PFVC and PFVC at 25 to
  89, alveolar volume to 90, TLC and FRC to 80.
- A comparison of two sizes uses the overlap of their ranges.
- A planted world leaves out the patients its truth does not cover. The TLC and FRC
  worlds stop at 80.

**Masking.** Every site file is masked when it is written: counts of 1–9 read "<10",
subgroups under 10 are blanked, and a check refuses an unmasked count. Pooling and
this report run from those files alone.

### What the synthetic sites show (PFVC planted, sections 1–9)

1. **Distribution (Figure 1, Table 2).** The bias is built into the formulas.
   - Against PFVC, PBW over-states lung size by about 10% in older patients, Black
     patients and tall women.
   - It under-states lung size by 10–20% in young patients and short men.
   - Against TLC and alveolar volume the subgroup differences are a quarter as
     large and run mainly through sex and height.

2. **Compliance (Table 4).**
   - **Pooled estimates:** b1 = −0.01 (−0.11 to 0.09) and b2 = 0.98 (0.95 to 1.01)
     unadjusted. Under every single-input adjustment, b2 stays within 0.06 of 1 and
     b1 within 0.10 of 0.
   - **Native world:** every estimate is near 0.
   - **Coupling was not tested.** Both synthetic worlds set driving pressure =
     VT / Crs, so there is no coupling to find. On real data, Table 4d (the
     coefficient on log VT in log Crs) is the diagnostic.

3. **Normalised elastance (dropped 2026-12-17; the record of the last run).** The planted size leaves almost no
   demographic gradient in log(Ers × size): a sum of squared t of 2–8, against
   640–840 for PBW and 320–1,070 for the other alternatives. It carries the same
   coupling risk as compliance, so on real data it is read only beside Table 4d.

4. **Spontaneous tidal volume (Table 5).**
   - Sites A and B recover (0, 1).
   - At site C, pressure support was planted as titrated 40% towards 7 mL/kg PBW,
     and the estimate is b1 = 0.40, b2 = 0.57. The trap shows as between-site
     heterogeneity (I² 88–98%) in the pooled estimate; the PS-level split does not
     flag it.

5. **Mortality (Table 6).** Strain was planted at 1.5 log-odds per log unit of
   VT / true size.
   - **Ventilated only, unadjusted:** γ = 4.0–5.2, driven by age.
   - **With age adjusted:** γ = 1.6–2.3. The pooled b2 is −1.91 (−2.48 to −1.34),
     which covers −1.5.
   - **Against the no-support control:** the pooled b2 is −1.24 (−2.01 to −0.47)
     unadjusted and −2.35 (−3.74 to −0.95) age-adjusted.
   - **Native world:** an unadjusted "signal" of the same kind (b2 −2.3) appears and
     vanishes with age adjustment or the control contrast.
   - **E-values:** 1.2–1.9 per 0.1 log units of λ, beside an observed age benchmark
     of about 1.5 per SD.

6. **Direct comparison (section 7).**
   - **Compliance and spontaneous VT:** PFVC is preferred over every other
     alternative, unadjusted and age-adjusted.
   - **Mortality, age-adjusted:** PFVC is preferred over every other alternative.
   - **Two pairs are reported as not identifiable instead of being forced:**
     - PFVC against PFVC at 25 once age is adjusted for. They differ only by GLI's
       age curve, which the age adjustment absorbs.
     - Alveolar volume against TLC under every adjustment. They are nearly the same
       variable: the SD of their log ratio is about 0.01 once PBW is held.
   - **Between two wrong alternatives** the verdict is usually "both add", the
     signature of a model in which neither is the truth.

7. **Standard errors on native outcomes are too small.** Each site draws 4,000
   patients with replacement from the same 2,355. Native outcomes are copied with
   the patient, so the CIs, p-values and I² are not valid for:
   - the native world;
   - the negative-control and CO2 rows of every world.

   Planted outcomes get fresh noise for each copy, so their rows and the recovery
   grid are unaffected.

8. **Negative controls and CO2.** These were not planted, so any exponent here is
   synthetic CLIF's own structure.

### Different planted truths (section 10)

- **Compliance.** With each alternative planted in turn, the planted alternative
  reads close to (0, 1) on compliance, pooled and unadjusted:
  - PFVC −0.01 / 0.98;
  - PFVC at 25 −0.04 / 1.00;
  - alveolar volume −0.03 / 0.96;
  - TLC 0.12 / 0.96;
  - FRC 0.19 / 0.97.

  The other alternatives miss, in the misspecification pattern.
- **Direct comparison (Table 10b).** The planted alternative is preferred in nearly
  every identifiable pair that contains it. The exceptions are FRC-planted worlds:
  there FRC against PFVC, PFVC at 25 or alveolar volume reads "both add".
- **Mortality.** It discriminates weakly at this size. Age-adjusted comparisons are
  mostly "not separable".

### Recovery (section 11; 100 replicates × 5 truths × 3 sites)

- **Compliance** recovers every planted alternative. The true (0, 1) is covered
  94–95% of the time on average, unadjusted and age-adjusted, and at least 88% in
  every cell.
- **Mortality**, age-adjusted or against the control, covers the planted effect 95%
  of the time.
- **Spontaneous tidal volume** covers the truth 95% of the time at sites A and B,
  and 14% at site C. Site C is the planted titration trap.
- **Direct comparison (compliance).** In every pair that contains the planted
  alternative, it is preferred in 93–98% of replicates. The wrong alternative is
  never preferred; the rest are "both add".
  - The one exception is alveolar volume against TLC. That pair is reported as not
    identifiable in 100% of replicates, whichever of the two is planted.
  - Spontaneous VT behaves the same way: the truth is preferred in 85% of
    replicates overall, including the titrated site C.
- **Reading.** At three sites of 4,000 ventilated patients, the methods name the
  better alternative when one is true. They say plainly when two alternatives cannot
  be told apart. They never pick the wrong one.

### Deviations from the plan, and expectations that failed

**Changed after the first run:**
- The healthier-lung stratum is "PEEP ≤ 8 and S/F in the site's top third". The
  planned S/F > 315 left no one, because the cohort is hypoxemic by entry.
- The native world keeps each patient's compliance and recomputes driving pressure
  from the site's VT.
- Figure 1 shows λ centred, in percent.
- **Amendment 1 (the PI's decisions):**
  - direct comparison of alternatives;
  - each analysis on its sizes' valid range, replacing the age ≤ 80 common sample;
  - a planted world per truth;
  - masking of every exported file.
- **Amendment 2 (the PI's correction):** PBW is never a planted truth.
  - The first report's recovery grid had planted PBW as one of its five truths, as
    a negative control: the "truth: PBW" panel and rows.
  - PBW-scaled outcomes now exist only in the unit tests.
- **Identifiability floor for pairs.** A pair whose log ratio has under 0.02 SD
  left, given PBW and the adjustment, is "not identifiable". This applies the plan's
  identifiability floor to the new comparison.

**Coded differently from the plan:**
- The ventilated-only mortality model has log VT and severity, and no SOFA.
- The control contrast has no separate race and sex terms.
- The identifiability table has no partial R².

**Pre-stated expectations that failed:**
- *The naive compliance model shows coupling.* The synthetic worlds cannot produce
  coupling.
- *The PS-level check flags titration at site C.* It does not, because the planted
  titration does not depend on PS level.

**Not run:**
- pressure-control compliance;
- airway resistance;
- the late-SBT window;
- height-error SIMEX;
- CLIF 3.0 (the extract step has its mode map), Windows and macOS.
