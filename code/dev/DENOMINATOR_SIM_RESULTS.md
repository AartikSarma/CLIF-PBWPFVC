# Results: denominator simulation on synthetic CLIF

**Not pre-specified.** This file reports the first full run of
`causal_denominator_sim.R` against the targets fixed in
`DENOMINATOR_SIM_PROTOCOL.md`, section 6. Nothing in the rule, the comparison or the
targets was changed in response. Readings that the protocol did not fix are marked as
such.

**Provenance.**
- Code at commit 1615a16; seed 20261128; 500 replicates per scenario and marker.
- 29 scenarios; platelets and creatinine; 198 minutes on 4 PSOCK workers.
- Data: synthetic CLIF 2.1 (`synthetic_clif`), 4,755 patients aged 18–80, of whom
  2,036 were ventilated.
- Executed: CLIF 2.1 on Linux. Reviewed, not executed: CLIF 3.0, Windows and macOS.
- Monte Carlo SE: about 0.7 points for a 2.5% rate and at most 2.2 points for any
  rate. The validity limit for a 2.5% rate is 2.5 + 3 × 0.7 = 4.6%.

All numbers below come from `causal_denominator_sim_{decision, operating,
discrimination}_synthetic_clif.csv`.

## 1. Scorecard

| Target (protocol section 6) | Result | Met? |
|---|---|---|
| Rule valid: "supports" ≤ 5% in every negative scenario | Highest rates over the eight negative scenarios, rule held and dropped:<br>• PFVC: 3.0% (creatinine, `age_ventilation`) and 0.6% (platelets);<br>• PFVC at 25: **5.4%** (creatinine, `black_ventilation`, MCSE 1.0) and 1.8% (platelets);<br>• TLC: 1.2% and 0.8%.<br>Under `null`: 0–0.6% | Met on PFVC and TLC. Missed by one cell on PFVC at 25, within its Monte Carlo error |
| Rule power ≥ 80% under `strain_pfvc` on PFVC | 89.6% (creatinine), 82.8% (platelets) | Met |
| Comparison: true candidate selected ≥ 80% and named ≥ 50% (control_did) | See below | Met for PFVC and for PFVC at 25 in the base scenarios. Missed for TLC |
| Design valid for a negative scenario | See section 3 | Most designs fail at least one scenario, as designed |

**Discrimination when the truth is the candidate.** Each cell gives the selected rate
and the named rate, for creatinine / platelets, under control_did with VT/PBW dropped.
Here "named" is the share of sites that name the true candidate (`survivor_<true>`),
not the share that name any candidate.

| Truth | 1 × β | + age_everywhere | + vt_by_severity |
|---|---|---|---|
| PFVC | 100 / 100% selected; 95 / 96% named | 100 / 100%; 92 / 94% | 100 / 100%; 95 / 94% |
| PFVC at 25 | 95 / 96%; 66 / 80% | **0 / 0%**; 74 / 82% | 62 / 63%; 34 / 26% (PFVC wrongly named in 22 / 12%) |
| TLC | 61 / 71%; **13 / 21%** | **0 / 0%**; 13 / 18% | 19 / 21%; 10 / 13% (PFVC wrongly named in 57 / 58%) |

At 4 × β, TLC is named in 74–76% of sites.

## 2. The decision rule

- **The rule versus single analyses.** In every negative scenario the rule's
  false-positive rate is at most 5.4%. The unadjusted model alone and the control
  contrast alone each reach 100% in at least one negative scenario. Requiring every
  rung is what controls false positives.
- **Requiring both held and dropped.** Under `vt_by_severity` on PFVC (creatinine),
  the rule with VT/PBW held alone supports in 6.6% of sites. Requiring held and
  dropped together brings this to 0%.
- **Power depends on confounding.** For platelets with `strain_pfvc + age_everywhere`,
  power falls to 68%.
- **Other candidates as the truth.** Strain on PFVC at 25 is detected on its own
  denominator in 39–44% of sites, and strain on TLC in 3–7%. Under section 5 of the
  analysis plan, "does not support" on those candidates is uninformative at a site of
  this size.
- **Inseparable scenarios.** As expected, the rule "supports" a ventilation effect in
  a candidate's own proportions at 92–95% on that candidate. No design can tell this
  from strain.

## 3. Designs (Figure 2, S3)

**The primary design.** `control_did` on PFVC with strain on PFVC:
- bias under 0.012 against a truth of 0.149;
- coverage 96.2% (platelets) and **90.4% (creatinine)**. The verdict reads "ok"
  because it is within the testbed's threshold, but 90.4% is below nominal and is
  reported as it is.

`off_reversal` under-covers for creatinine (89.2%).

**Negative scenarios on PFVC (injury rate, VT/PBW held).** Each design fails the
scenarios its own assumption does not cover:
- `control_did` fails the ventilation-only paths (`age_ventilation`,
  `black_ventilation`, `sex_ventilation`) and `vt_by_severity`.
- Each `free_<input>_did` fails every ventilation-only path except its own input's.
- `adjusted` is valid everywhere except `vt_by_severity` (7.0%), but it has about 17%
  power.

No single design is valid in every negative scenario. The rule's validity comes from
requiring designs whose failures do not overlap.

## 4. Readings the protocol did not anticipate (not pre-specified)

1. **"Named" names a candidate in negative scenarios.** The named reading is not gated
   on the rule supporting, nor on the 3-df "any" test. Under control_did it names:
   - TLC in 55–64% of sites under `sex_ventilation`;
   - TLC in 20–28% under `height_ventilation`;
   - PFVC at 25 in 15–35% under `black_ventilation`;
   - PFVC in 18–32% under `age_sicker`.

   In each case a non-strain ventilation effect follows one input, and the candidate
   that carries most of that input absorbs it. The plan reads the denominator
   comparison regardless of the rule's verdict. As fixed, a "named" candidate at a
   site where the rule does not support should not be read as evidence about strain.
   Whether to gate the named reading on the rule's verdict is a decision for the PI.
   It has not been changed here.

2. **"Selected" picks PFVC whenever age confounding is present.** When the truth is
   PFVC at 25 or TLC and an age slope is added in every phase, PFVC is selected in
   100% of sites, even under control_did.

   The cause is in the design, not a coding error. control_did's slope model is
   `~ vent * (severity) + λ + vent:λ`, so the λ main term fits the slope in the
   no-support control too. PFVC's λ carries age, so it absorbs the age slope there
   and has the smallest residual SD. The protocol's sentence "with the other terms
   identical, this is the largest least-squares t" holds only when λ has no effect
   outside ventilation.

   The sufficiency tests, which compare the ventilation terms, are unaffected: the
   true candidate is still named in 74–82% (PFVC at 25) and 13–18% (TLC). This
   diagnosis comes from reading the design's formula; it was not confirmed by a
   separate noise-free run. The plan already reports "selected" only beside "named",
   never alone.

3. **TLC cannot be identified at this site's size at 1 × β.** Its λ has a quarter of
   PFVC's SD (protocol section 2). It is named in 13–21% of sites and detected by the
   rule in 3–7%. Tidal volume set by severity pushes the comparison towards PFVC
   (57–58% of sites wrongly name PFVC).

## 5. What the synthetic site itself shows

Synthetic CLIF has no planted effect.
- **Table 3.** The decision rule does not support the hypothesis for either marker.
  Sample: ages 18–89.
- **Table 4.** No candidate is named under any comparison design. Sample: ages 18–80,
  so Tables 3 and 4 use different samples.

## 6. Not re-run

The PFVC-only testbed (`causal_testbed.R`) was not re-run after its performance code
moved into `causal_generator.R`. Its CSVs on this workspace come from a 2-replicate
smoke test and must be regenerated before use. No manuscript table reads them.
