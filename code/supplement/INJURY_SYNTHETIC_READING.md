**What this is.** A simulation on synthetic CLIF (CLIF 2.1 data; no patient data), run once from a frozen worktree (commit e984542) and read after the fact. Nothing was tuned in response to it. In every world PBW is the biased surrogate. Strain was planted on each of five alternatives in turn (PFVC, PFVC at 25, alveolar volume, TLC, FRC), at beta = 0.15 per log unit of VT / true size. There are also PR #52's eight negative scenarios and five inseparable ones.

**Headline.**

1. **The two-term slope recovers the planted strain whichever size is the truth.**
   - With VT held, b2 on the true size is within about 0.01 of its own estimand (0.15) in every outcome, with b1 near 0.
   - Coverage is 89–95% in the adjusted designs.
   - The unadjusted design undercovers (66–81%) because the age confounding in `+ age_everywhere` biases it.
2. **Whether the truth can be detected and named depends on the candidate, not the outcome.** At one site of about 2,300 ventilated patients:
   - **PFVC.** Detection and naming are close to certain:
     - the rule supports strain in 81–100% of replicates;
     - the rule-gated pairwise comparison names PFVC in 91–92% and a wrong size in 0%.
   - **PFVC at 25:** about half (the rule 39–80%; named 42–44%).
   - **Alveolar volume, TLC and FRC:**
     - the two-term b2 on the true size is detected in 29–87% of replicates for platelets and creatinine (FRC highest), 55–68% for compliance, 16–29% for CO2 clearance and 9–12% for OSI (OSI detects even PFVC only 62% of the time);
     - the rule supports strain in 12% or less (up to 39% when VT also follows severity);
     - the gated comparison names them in at most 7%.

   Their lambda (log PBW / size) barely varies once age is accounted for: SD 0.02–0.03 against 0.08 for PFVC. Alveolar volume and TLC are never separable from each other: the pair is below the identifiability floor in every replicate. These three sizes need pooled data. The report gives no reason to think a single site can tell them apart.
3. **A two-term b2 on one candidate does not show that the candidate is the truth.** With PFVC as the truth (figure 2), the same model run on alveolar volume reads b2 ≈ 0.4, on TLC ≈ 0.3 and on FRC ≈ −0.25. Their lambdas carry PFVC's age gradient, scaled up or reversed. Recovering b1 = 0 and b2 = 0.15 on the true size is necessary but not sufficient. Telling sizes apart is the job of the pairwise comparison.
4. **The rule is not specific to a size.** Under strain on PFVC (creatinine) it also supports PFVC at 25 (about 65%) and alveolar volume (about 57%), because their lambdas are correlated. Read alone, "the rule supports X" means "strain along a lambda correlated with X". Naming a size needs the pairwise comparison as well, as the plan's design C requires.

**Targets (plan section 4) — met and missed.**

- **Design false positives under the null: met.**
  - Pooled null rates per outcome were 2.0–3.3% against 2.5%.
  - 4 of 1,140 null cells were above the 3-Monte-Carlo-SE band of 7.2% (highest 9%), about as many as chance predicts.
  - OSI ran slightly high (3.3%) but within the band.
- **Design false positives under confounded negatives: missed, as designed.** A design that does not adjust for a confounder fails under that confounder.
  - `control_did` fails under `age_sicker` and `age_ventilation`.
  - `free_age` fails under sex and race confounding.
  - Everything except `free_height` fails under `height_ventilation`; there `adjusted` reads injury in about 85%.
  - This is why PR #52's rule triangulates.
  - The ventilator-only outcomes (OSI, CO2 clearance, compliance) have no no-support control. For them only `adjusted` holds against the demographic confounders, and nothing holds against height-driven ventilation.
- **Rule false positives at most 5%: met.** The highest rate in any negative scenario was 2% (platelets, creatinine).
- **Direct comparison, wrong size at most 5%.**
  - **Met with the rule gate**, for the outcomes that have a rule:
    - a wrong size is named in at most 0.2% of positive replicates;
    - and in at most 1.1% of negative replicates.
  - **Missed without the gate**, which is how the ventilator-only outcomes operate, since they have no rule:
    - under the null, 6–9% of pairs name a size;
    - under sex, race or severity confounding, 22–52% do with age freed, and up to 64% unadjusted.
  - For OSI, CO2 clearance and compliance, a pairwise preference is therefore not evidence of the right size unless confounding by sex, race, height and severity can be ruled out.
- **Inseparable scenarios.** A ventilation effect lined up with one candidate's lambda is read as strain by every design, and the gated comparison names a size in 38–64%. This is what "inseparable" means. Simulation cannot fix it; only a design with a different source of variation can.
- **Severity-driven VT (`vt_by_severity`)** biases b2 up by about 0.02–0.05 and b1 down. This is the expected direction for confounding by indication. It is small against beta but not zero.

**What did not work.**

- **AKI (corrected 2026-11-29).**
  - **Unadjusted design: works.** On the hazard scale it reads b2 ≈ −3.7 under strain on PFVC (SD 0.67) and detects it in 100% of replicates.
  - **Control designs: not estimable** in 86% of cells. The simulated creatinine gave about 10 KDIGO-2 events in the no-support arm in 7 days, against 84 in native synthetic CLIF.
  - **Cause: the generator, not sample size.** It matched creatinine's typical slopes but not its acute rises. Amendment 1 adds calibrated acute rises.
  - **Correction:** an earlier version compared an SD on the hazard scale (about 2.5, under the null) with the slope effect of 0.15. Those are different scales.
- **Any vasopressor was not simulated**, though plan section 4 says it would be. It is analysed at sites only, with no operating characteristics.

**Deviations from the plan.**

- The plan asked for 200 replicates per cell, "more if timing allows". The pilot put 200 at about 9 hours, so **100** were run (about 4.4 hours on 4 cores). The Monte Carlo SE at 5% is about 2.2 points.
- Any vasopressor was not simulated (above).
- The plan asked for the direct comparison gated by the rule. The simulation scored it ungated. The gated rate was computed afterwards from the replicate-level checkpoints (`injury_sim_gated.R`). Nothing was re-simulated.

**Decisions for Aartik.**

1. **Ventilator-only outcomes.** Either add a design that frees sex, race and height together and adds severity for OSI, CO2 clearance and compliance, or accept their pairwise results as hypothesis-generating. Adding it would be a new design, simulated before any site runs it.
2. **AKI.** Either lengthen the horizon or use KDIGO stage 1 in simulation to get enough events (PBWPFVC_CAUSAL_AKI_STAGE=1), or drop the AKI two-term from the primary set.
3. **Alveolar volume, TLC and FRC.** At single-site size they cannot be named. Decide whether the consortium question is "PFVC vs PBW" (answerable per site) or "which reference volume" (pooled only, and possibly not at all for alveolar volume vs TLC).
4. **Joint models.** Section 7 is a plumbing check only. All 40 two-term fits ran on synthetic CLIF (5 sizes × 4 markers × adjusted and unadjusted; creatinine with RRT as a third cause), and nothing is planted there.
   - Every b2 credible interval covers 0.
   - The split R-hat of b2 is at most 1.10 in 38 of 40 fits. The exceptions are platelets unadjusted, TLC (1.34) and FRC (1.23).
   - The hazard-link R-hat fails in 39 of 40 (about 1.1–7.3), as it did before this PR. Death and extubation hazards from these fits should not be read until longer chains pass.
   - The joint models were not simulated, so their recovery of a planted b2 is untested.
   - Decide whether to simulate them or run longer chains before any site runs them.
