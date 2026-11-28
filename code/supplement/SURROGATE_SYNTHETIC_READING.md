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
   - **Coupling.** The naive model, without log VT, did not favour PBW here. Synthetic
     CLIF's driving pressure rises about 1:1 with set VT, so coupling cannot appear.
     On real data, where driving pressure responds less than proportionally, the
     naive model is expected to move b1 towards the dosing slope. The primary model
     conditions on log VT for that reason.
   - **PFVC at 25 cannot be told apart from PFVC.** Analysed on PFVC at 25 with PFVC
     planted, the result is also near (0, 1). The two differ only by GLI's age term,
     which is nearly uncorrelated with log PBW. The two-term model answers PBW against
     one alternative; it cannot rank alternatives that differ in a direction PBW does
     not span (see "decisions").

3. **Normalised elastance (Table 4 of section 4).** The planted size leaves almost
   no demographic gradient in log(Ers × size): a sum of squared t of 2–9, against
   530–740 for PBW and 360–1,250 for the other alternatives. This was the most
   discriminating channel in the synthetic data.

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

6. **Negative-control outcomes and CO2 clearance.** These were not planted. Any
   exponent there is synthetic CLIF's own structure, for example platelets on PBW at
   site A. On real data these rows estimate how much demographic confounding the
   other channels carry.

7. **Recovery (section 9; 100 replicates × 5 truths × 3 sites, 1,500 replicates).**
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

### Deviations from the plan

- **Healthier-lung stratum.** The plan's "S/F > 315" left no patients, because the
  ventilated cohort is hypoxemic by entry. It was replaced by "PEEP ≤ 8 and S/F in
  the site's top third".
- **Native world.** It keeps each patient's own compliance and recomputes driving
  pressure from the site's VT. The first build kept driving pressure, and so
  inherited synthetic CLIF's 1:1 scaling of driving pressure with its own VT.
- **Figure 1.** It shows λ centred on the cohort mean, in percent, because the raw
  level of λ is set by units (kg against litres).
