**This report is synthetic.** Synthetic CLIF has no respiratory physiology. The
three sites are resamples of it, and each has two worlds:

- **Native:** nothing is planted.
- **Planted:** a latent true lung size, PFVC × lognormal noise (SD 0.13), sets
  compliance, spontaneous tidal volume and the strain term in death.

The numbers therefore show whether the methods behave as intended. They say nothing
about patients. The plan was fixed before any of this was run (`SURROGATE_PLAN.md`).
Deviations from it are listed at the end of this section.

**How to read the two-term model.** The model is Y = b1·log PBW + b2·log alt. When
the alternative is the size that Y scales with, b1 = 0 and b2 = 1. Any other
alternative is misspecified, and the pattern of (b1, b2) shows how. The model
answers the question "is PBW a biased surrogate?" directly: b1 = 0 means PBW adds
nothing once the alternative is known.

### What the synthetic sites show

1. **Distribution (Figure 1, Table 2).** The bias is built into the formulas.
   Against PFVC, PBW over-states lung size by about 10% in older patients, in Black
   patients and in tall women. It under-states lung size by 10–20% in young patients
   and short men. Against TLC and alveolar volume the subgroup differences are a
   quarter as large, and they run mainly through sex and height.

2. **Compliance (Table 4).** With PFVC planted, the pooled estimates are b1 = 0.02
   (−0.08 to 0.12) and b2 = 0.99 (0.96 to 1.03) unadjusted, and stay within 0.06 of
   (0, 1) under every single-input adjustment. TLC and alveolar volume give b2 well
   above 1 and b1 below 0: the misspecification pattern. In the native world every
   estimate is near (0, 0).
   - **Coupling was not tested.** The naive model, without log VT, did not favour
     PBW, but it could not have. Both synthetic worlds set driving pressure =
     VT / Crs, so driving pressure follows VT exactly and there is no coupling to
     find. On real data, where driving pressure responds less than one-for-one, the
     naive model is expected to pull b1 towards the site's dosing slope. That is why
     the primary model conditions on log VT. Table 4d gives the only coupling
     diagnostic a real site has: the coefficient on log VT in log Crs.
   - **PFVC at 25 cannot be told apart from PFVC.** Analysed on PFVC at 25 with PFVC
     planted, the result is also near (0, 1). The two differ only by GLI's age term,
     which is nearly uncorrelated with log PBW. The two-term model answers PBW against
     one alternative; it cannot rank alternatives that differ in a direction PBW does
     not span (see "decisions").

3. **Normalised elastance (Table 4 of section 4).** The planted size leaves almost
   no demographic gradient in log(Ers × size): a sum of squared t of 2–9, against
   530–740 for PBW and 360–1,250 for the other alternatives. This was the most
   discriminating channel here, but it carries the same coupling risk as compliance:
   Ers × PBW = dP / (VT/PBW). Where driving pressure does not follow VT (Table 4d
   near 1), a site that doses by mL/kg PBW gives Ers × PBW a flat demographic
   profile by arithmetic. On real data, read this channel only beside Table 4d.

4. **Spontaneous tidal volume (Table 5).**
   - At sites A and B it recovers (0, 1).
   - At site C, where pressure support was planted as titrated 40% towards
     7 mL/kg PBW, it returns b1 = 0.35 and b2 = 0.63. The titration trap is detected,
     not hidden: it shows as between-site heterogeneity in the pooled estimate.
   - The check by PS level does not separate it, because the planted titration does
     not depend on PS level. On real data a titration trap would need the
     per-site comparison, not the PS-level split.

5. **Mortality (Table 6).** Strain was planted at 1.5 log-odds per log unit of
   VT / true size (OR 1.16 per 0.1 log units).
   - **Ventilated only, unadjusted:** strongly over-estimated (γ 3.5–5.3), because
     age drives both PFVC and death.
   - **With age adjusted** (γ 0.7–1.9) **or against the no-support control**
     (γ 1.1–1.9): the CIs cover 1.5.
   - **Native world:** the same unadjusted "signal" appears (b2 −1.9) and vanishes
     with age adjustment and in the control contrast. Without either, the mortality
     reading is age.
   - **E-values:** 1.2–1.9 per 0.1 log units. The observed age benchmark is RR 1.5
     per SD. As the plan expected, a bare E-value would mislead here.

6. **Standard errors on native outcomes are too small.** Each site draws 4,000
   patients, with replacement, from the same 2,081, so patients repeat within a site
   and across sites. Planted outcomes get fresh noise for each copy; native outcomes
   are copied with the patient. The CIs, p-values and I² are therefore not valid for:
   - every row in the native world;
   - the negative controls and CO2 rows at the planted sites.

   For example, native spontaneous VT on TLC has opposite-signed CIs excluding 0 by
   PS level, which is an artefact of duplicated patients. The planted rows, and the
   recovery grid, are unaffected.

7. **Negative-control outcomes and CO2 clearance.** These were not planted. Any
   exponent there is synthetic CLIF's own structure, for example platelets on PBW at
   site A. On real data these rows estimate how much demographic confounding the
   other channels carry.

8. **Recovery (section 9; 100 replicates × 5 truths × 3 sites, 1,500 replicates).**
   - **Compliance** recovers every truth. The true values are covered 93–96% of the
     time, with and without age adjustment. When PBW is the truth, b1 = 1 and b2 = 0
     on every alternative, and PBW's coefficient is detected in 83% of sites.
   - **Mortality with age adjusted, or against the control,** covers the planted
     effect 93–98% of the time.
     - Telling PBW and an alternative apart through death has little power: when PBW
       is the truth, the control contrast rejects b1 = 0 in only 11% of sites.
   - **Spontaneous tidal volume** covers the truth at sites A and B. At site C the
     titration trap biases it (b1 ≈ 0.4, b2 ≈ 0.6; coverage 0–18%). That is the
     planted trap, so the 62–82% average coverage across sites is expected.
   - **Ranking alternatives.** With PFVC planted, analysing on PFVC at 25 rejects
     b1 = 0 in only 2% of sites. With TLC planted, analysing on alveolar volume
     rejects it in 19%. The model separates PBW from lung size, but it does not
     separate alternatives that differ only by age (PFVC and PFVC at 25), or that are
     nearly the same variable (TLC and alveolar volume).

### Deviations from the plan, and expectations that failed

**Changed after the first run:**
- **Healthier-lung stratum.** The plan's "S/F > 315" left no patients, because the
  ventilated cohort is hypoxemic by entry. It was replaced by "PEEP ≤ 8 and S/F in
  the site's top third".
- **Native world.** It keeps each patient's own compliance and recomputes driving
  pressure from the site's VT. The first build kept driving pressure, and so
  inherited synthetic CLIF's 1:1 scaling of driving pressure with its own VT.
- **Figure 1.** It shows λ centred on the cohort mean, in percent, because the raw
  level of λ is set by units (kg against litres).

**Coded differently from the plan:**
- **Ventilated-only mortality model.** It has log VT and severity, but no SOFA. Log
  VT is in it so that the size terms read the denominator of strain.
- **Control contrast.** It has no separate race and sex terms; the size terms
  interact with ventilation.
- **Identifiability table.** It reports the residual SD and the share of λ left,
  but not the partial R².

**Pre-stated expectations that failed:**
- *The naive compliance model shows coupling bias towards PBW.* It did not, because
  the synthetic worlds cannot produce coupling (point 2).
- *The PS-level check flags the titration trap at site C.* It did not, because the
  planted titration does not depend on PS level. The trap shows only as between-site
  heterogeneity.

**Not run:**
- **Ages 81–89.** Every analysis, including the PFVC rows, uses ages 18–80 (the
  common sample, because TLC and FRC stop at 80). No full-age sensitivity analysis
  for PFVC, PFVC at 25 and alveolar volume was run.
- **Planned exclusions** (`SURROGATE_PLAN.md`, section 3): pressure-control
  compliance, airway resistance, the late-SBT window and height-error SIMEX.
- **Other platforms and versions.** CLIF 3.0 (the extract step has its mode map but
  was not executed), Windows and macOS.
