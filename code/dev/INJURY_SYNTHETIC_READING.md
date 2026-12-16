> **2026-12-10: FRC dropped.** FRC is no longer a candidate in any analysis (it rises with age while functional lung volume falls; the plan's latest amendment). The FRC results below are the record of what was run and are not to be reported.

**What this is.** A simulation on synthetic CLIF (CLIF 2.1 data; no patient data), run once from a frozen worktree (commit e984542) and read after the fact. Nothing was tuned in response to it. In every world PBW is the biased surrogate. Strain was planted on each of five alternatives in turn (PFVC, PFVC at 25, alveolar volume, TLC, FRC), at beta = 0.15 per log unit of VT / true size. There are also PR #52's eight negative scenarios and five inseparable ones.

**Headline.**

1. **The two-term slope recovers the planted strain whichever size is the truth.**
   - With VT held, b2 on the true size is within about 0.01 of its own estimand (0.15) for platelets and creatinine, with b1 near 0.
   - Coverage is 89–95% in their adjusted designs.
   - **Corrected 2026-11-29.** v1 said "in every outcome". For OSI, CO2 clearance and compliance, b2 reads 10–15% low under PFVC (ratio to its own estimand 0.85–0.90, site A), and lower for some other truths (down to 0.63). Coverage under PFVC at 1× is 72% for compliance and 94–96% for OSI and CO2 clearance. The 5× run below makes this plain.
   - The unadjusted design undercovers (66–81%) because the age confounding in `+ age_everywhere` biases it.
2. **Whether the truth can be detected and named depends on the candidate, not the outcome.** At one site of about 2,300 ventilated patients:
   - **PFVC.** Detection and naming are close to certain:
     - the rule supports strain in 81–100% of replicates;
     - the rule-gated pairwise comparison names PFVC in 91–92% of the pairs that contain PFVC, and a wrong size in 0% of those pairs.
     - **Corrected 2026-11-29.** Those rates are per pair. A site compares every pair at once. Per replicate, under strain on PFVC, some other size is also named in at least one pair in 32% (platelets) and 53% (creatinine) of replicates, usually PFVC at 25 over a third size. PFVC is the only size named in 45–66% of replicates (`injury_sim_naming.R`). See amendment 1. A post-hoc "wins every pair" rule was considered and dropped (Aartik, 2026-11-30): different measures of lung volume may be relevant to different questions, so forcing a single winner is artificial, and the rule was post hoc.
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
  - **Met with the rule gate, per pair**, for the outcomes that have a rule:
    - a wrong size is named in at most 0.2% of the planted-world pairs that contain the truth;
    - and in at most 1.1% of pairs in negative scenarios.
  - **Missed per replicate (corrected 2026-11-29).** Under strain on PFVC, some wrong size is named in at least one pair in 32–53% of replicates.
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
2. **AKI.**
   - v1 options: lengthen the horizon, use KDIGO stage 1 in simulation (PBWPFVC_CAUSAL_AKI_STAGE=1), or drop the AKI two-term from the primary set.
   - **Updated after amendment 1.** With calibrated acute rises the control designs are estimable (about 2,700 events at 5×), but they detect PFVC strain in only 20–62% of replicates. Decide whether AKI stays secondary.
3. **Alveolar volume, TLC and FRC.** At single-site size they cannot be named. At 5× (amendment 1), FRC becomes nameable from platelets (named, and alone, in 69%). TLC and alveolar volume are named in 38–63% of replicates but rarely alone (10–11%), because they cannot be told apart. Decide whether the consortium question is "PFVC vs PBW" (answerable per site) or "which reference volume" (pooled only, and possibly not at all for alveolar volume vs TLC).
4. **Joint models.** Section 7 is a plumbing check only. All 40 two-term fits ran on synthetic CLIF (5 sizes × 4 markers × adjusted and unadjusted; creatinine with RRT as a third cause), and nothing is planted there.
   - Every b2 credible interval covers 0.
   - The split R-hat of b2 is at most 1.10 in 38 of 40 fits. The exceptions are platelets unadjusted, TLC (1.34) and FRC (1.23).
   - The hazard-link R-hat fails in 39 of 40 (about 1.1–7.3), as it did before this PR. Death and extubation hazards from these fits should not be read until longer chains pass.
   - Amendment 1 tested recovery on planted synthetic CLIF (below). Platelets recover their planted b2. Creatinine reads an excess on lambda in two of three planted worlds (chance not excluded).
   - Decide whether to run longer chains before any site runs them, and whether to settle creatinine's coverage with more planted realisations first.
5. **New, from amendment 1.**
   - **Naming rule. Decided 2026-11-30: dropped.** Aartik: "Different measures of lung volume may be relevant to different questions, so this rule seems both artificial and post hoc." It is not part of the analysis.
   - **Estimates of the effect's size. Decided 2026-11-30:** use a joint model that handles informative dropout for the size of the effect from OSI, CO2 clearance, compliance and creatinine. It is tested on the generator first (plan amendment 2).
   - **Creatinine joint model. Decided 2026-11-30:** more planted seeds (amendment 2 addendum: the excess does not repeat), then a single-copy planting to tell cloning from the model as the cause of its narrow intervals (running).
   - **Hazard age spline. Decided 2026-11-30:** keep the spline (PFVC is non-linear in age) and run longer chains. A 2-df spline is under Aartik's consideration and is not used without his word.
   - **AKI. Decided:** stays a secondary outcome.

**Amendment 1: the joint models on planted synthetic CLIF (2026-11-29, post hoc).**

- **What was run.**
  - Synthetic CLIF 2.1 was cloned 3× (`make_planted_clif.R`), giving about 1,500–1,650 ventilated patients per fit.
  - Platelet and creatinine courses were replaced from 12 h before intubation to 10.5 days after, using courses calibrated to native synthetic CLIF.
  - Three worlds were planted: no strain (null), strain on PFVC, and strain on alveolar volume, at beta = 0.15. PBW is never the truth.
  - Pipeline: scripts 01–03, 21 with the synthetic marker guard off, 22 (both two-term forms; creatinine with RRT as a third cause), then `injury_jm.R` and `injury_planted_jm.R`.
  - Each fit's own estimand is the same formula fitted by least squares to the planted signal at the actual draw times.
  - The hazards are native or simulated (cloned events), so only the longitudinal b2 and b1 are planted truths.
  - Each world is one realisation, so this is a recovery check, not an operating characteristic.
- **Results** (b2 in the direction of injury, 95% credible interval, own estimand):

| World | Marker | Form | b2 adjusted | b2 unadjusted | Own |
|---|---|---|---|---|---|
| null | platelets | PFVC | −0.003 (−0.034, 0.026) | −0.003 (−0.033, 0.028) | 0 |
| null | platelets | alveolar vol. | −0.010 (−0.136, 0.123) | −0.016 (−0.138, 0.114) | 0 |
| null | creatinine | PFVC | **0.054 (0.017, 0.092)** | **0.051 (0.015, 0.090)** | 0 |
| null | creatinine | alveolar vol. | 0.129 (−0.037, 0.291) | 0.129 (−0.041, 0.292) | 0 |
| PFVC | platelets | PFVC | 0.116 (0.088, 0.145) | 0.114 (0.087, 0.142) | 0.138 |
| PFVC | platelets | alveolar vol. | 0.377 (0.258, 0.497) | 0.368 (0.243, 0.499) | 0.44–0.46 |
| PFVC | creatinine | PFVC | 0.107 (0.070, 0.144) | 0.111 (0.069, 0.153) | 0.136 |
| PFVC | creatinine | alveolar vol. | 0.437 (0.283, 0.591) | 0.456 (0.283, 0.628) | 0.45–0.48 |
| alveolar vol. | platelets | PFVC | 0.023 (−0.004, 0.051) | 0.026 (−0.002, 0.053) | 0.022 |
| alveolar vol. | platelets | alveolar vol. | 0.109 (−0.013, 0.228) | 0.115 (−0.013, 0.239) | 0.11 |
| alveolar vol. | creatinine | PFVC | **0.068 (0.033, 0.103)** | **0.067 (0.029, 0.106)** | 0.02 |
| alveolar vol. | creatinine | alveolar vol. | 0.252 (0.092, 0.406) | 0.257 (0.087, 0.419) | 0.11 |

- **Platelets: recovered.**
  - All 12 intervals cover their own estimand, and the null reads 0.
  - In the PFVC world the point estimates are about 15% below their own estimand (0.115 against 0.138).
  - Under strain on alveolar volume, a single site of this size does not detect it: the interval covers 0. This matches the simulation's low power for alveolar volume.
- **Creatinine: an excess on lambda in two of three worlds; chance not excluded.**
  - **The excess.** With nothing planted, the PFVC form reads b2 ≈ 0.05, and its interval excludes 0. The alveolar-volume world shows a similar excess on the PFVC form (0.068 against 0.022). 4 of 12 creatinine intervals miss their own estimand.
  - **It is in the planted draws, before the panel.** A plain random-slope model on the raw planted draws, with the known planted signal subtracted, gives per day per SD of lambda:
    - null world: 0.0053 (t = 2.3);
    - alveolar-volume world: 0.0055 (t = 2.5);
    - PFVC world: −0.0018 (t = −0.8).
    - Every row in the window is a planted draw, and platelets show nothing.
  - **Redraw test** (`injury_planted_redraw.R`).
    - The null world's courses were redrawn 20 times with the generator's procedure, on the same patients, baselines and draw times.
    - The redraws centre at 0: mean 0.0006, SD 0.0027. Rounding creatinine to 0.01, as the plant does, changes nothing.
    - Two worlds about 2 SD high and one slightly low is unusual but not excluded by chance, and the plant code has no path from lambda to the slope.
  - **The practical reading.** Creatinine's intervals may be too narrow: 4 of 12 miss. More planted realisations, at about 1.3 hours per world, would settle whether this is a bias or chance.
  - In the PFVC world, creatinine's PFVC form reads 0.11 against 0.136: low, like platelets.
- **Convergence.**
  - The R-hat of b2 is at most 1.03 in all 24 fits.
  - b1 covers its own estimand in 22 of 24.
  - The hazard-link R-hat is not a planted quantity and is not assessed here.
- **What this changes.**
  - The platelet joint model's b2 covers its own estimand and reads 0 under the null. In the PFVC world it reads about 16% low, the same size as the attenuation in the 5× simulation below. Its hazards were never planted.
  - The creatinine joint model's intervals may be too narrow: a site could read a third of the effect under the null more often than 2.5% of the time. Read creatinine alongside platelets, and settle it with more planted realisations before relying on it alone.

**Amendment 1: the 5× simulation (2026-11-29, post hoc).**

- **What was run.**
  - `injury_sim.R` from a frozen worktree (commit 94527bf) with PBWPFVC_INJURY_SIZE=5, PBWPFVC_INJURY_ACUTE=1 and PBWPFVC_INJURY_CELLS=plain.
  - Five copies of every patient at each site, with outcomes redrawn per copy.
  - Creatinine gets calibrated acute rises. Simulated 7-day KDIGO-2 is 20.7% ventilated and 2.5% no support, against native 20.3% and 2.7%.
  - Only the null and the five plain strain cells were run, 100 replicates each: 3,000 replicates, 0 errors, about 5.7 hours.
  - The confounded negative and inseparable scenarios were **not** re-run at 5×, so their targets stand as tested at 1×.
  - A check of 20 replicates per cell, creatinine at 5× without acute rises (`_x5_plain`), separates size from acute rises.
- **Detection of b2 on the true size, 1× → 5×** (site A, grid stage, at both sizes; control_did for platelets and creatinine, free_age for the ventilator-only outcomes):

| Outcome | PFVC | PFVC at 25 | Alveolar vol. | TLC | FRC | Null |
|---|---|---|---|---|---|---|
| Platelets | 100 → 100% | 98 → 100% | 51 → 99% | 38 → 96% | 87 → 100% | 2 → 4% |
| Creatinine | 100 → 100% | 95 → 99% | 36 → 65% | 29 → 52% | 82 → 97% | 2 → 5% |
| OSI | 62 → 98% | 43 → 100% | 12 → 24% | 11 → 30% | 9 → 25% | 3 → 2% |
| CO2 clearance | 99 → 100% | 99 → 100% | 25 → 83% | 29 → 84% | 16 → 77% | 3 → 3% |
| Compliance | 100 → 100% | 100 → 100% | 68 → 100% | 68 → 100% | 55 → 100% | 2 → 3% |

- **Null rates.**
  - 1–5% at 5×, from 100 replicates per cell (Monte Carlo SE about 2 points at 5%).
  - The control designs for creatinine (5%) and platelets (4%) sit above the 2.5% target, by about 1–1.5 Monte Carlo SE.
- **The rule (rule_both) supports the truth**:
  - platelets: PFVC 100%, PFVC at 25 99%, FRC 69%, alveolar volume 63%, TLC 38%;
  - creatinine: PFVC 99%, PFVC at 25 73%, FRC 16%, alveolar volume 15%, TLC 10%;
  - under the null, 0–0.2%.
- **Naming, per replicate** (`injury_sim_naming.R`; platelets and creatinine, gated). Each cell is: the truth named in at least one pair / the truth the only size named.

| Truth | Platelets 1× | Platelets 5× | Creatinine 1× | Creatinine 5× |
|---|---|---|---|---|
| PFVC | 98% / 66% | 100% / 99% | 97% / 45% | 99% / 58% |
| PFVC at 25 | 49% / 47% | 99% / 81% | 49% / 43% | 73% / 64% |
| FRC | 5% / 5% | 69% / 69% | 8% / 8% | 16% / 16% |
| TLC | 1% / 0% | 38% / 11% | 4% / 2% | 10% / 6% |
| Alveolar volume | 5% / 4% | 63% / 10% | 2% / 2% | 14% / 9% |
| Some wrong size named in some pair (worst cell) | 32% | 61% | 53% | 41% |

  - Size makes FRC and PFVC at 25 nameable from platelets.
  - TLC and alveolar volume are named at 5× but rarely alone, because they cannot be told apart: the pair stays below the identifiability floor.
  - Naming every size that wins any pair names a wrong one often, and more often at 5× (up to 61% under alveolar-volume truth).
  - A rule naming only a size that wins every pair was considered after these results and dropped (Aartik, 2026-11-30). Different measures of lung volume may be relevant to different questions, so it is not part of the analysis.
- **Bias against each design's own estimand: size exposes it.** Ratio of mean b2 to its own estimand, truth PFVC; coverage at 5×:

| Outcome (design) | Ratio, 1× | Ratio, 5× | Coverage, 5× |
|---|---|---|---|
| Platelets (control_did) | 0.99 | 0.99 | 96% |
| Creatinine (control_did) | 0.92 | 0.78 | 18% |
| Creatinine, no acute rises (control_did; 20 reps) | — | 0.94 | 80% |
| OSI (free_age) | 0.90 | 0.80 | 76% |
| CO2 clearance (free_age) | 0.90 | 0.86 | 74% |
| Compliance (free_age) | 0.85 | 0.86 | 18% |

  - Unadjusted designs cover less: 0% for compliance, 11% for creatinine and 33% for CO2 clearance.
  - **The ratios move little with size** (OSI 0.90 → 0.80; the others within 0.04, apart from creatinine with acute rises). These are mostly fixed biases that the smaller SEs expose, not small-sample effects.
  - **The acute rises cause creatinine's extra attenuation.** Without them, creatinine at 5× reads 0.94, as at 1× (0.92). The acute rises are planted independent of strain, so they should not move b2.
  - **The mechanism is not tested.** One candidate: the realistic generator plants informative measurement and dropout. Draws come sooner, and death and extubation change, when the latent marker is worse, including its autocorrelated noise. The own estimand is fitted to the noise-free signal on the same rows, so it cannot carry that. This would explain a fixed attenuation, but it would not explain why the acute rises add to it.
  - **What it means for sites.** Detection holds. An estimate of the size of the strain effect from OSI, CO2 clearance, compliance or creatinine is biased toward zero by about 10–22% in this generator. Their intervals should not be read as covering the truth.
- **AKI (KDIGO-2 in 7 days, hazard scale).**
  - Events rose from about 60–90 per replicate to about 2,700. The control designs are now estimable in every cell.
  - Null rates 2–3%.
  - Under PFVC truth: control_did detects 62%, free_age_did 20%, unadjusted 100%. Under alveolar-volume truth: 7%, 6% and 39%.
  - The unadjusted hazard b2 fell from −3.7 at 1× to −0.8, because acute rises that are independent of strain now supply most events.
  - There is no own estimand on the hazard scale, so only detection and null rates are reported.
- **What size did not fix.**
  - TLC against alveolar volume.
  - The ventilator-only outcomes' lack of a rule.
  - The fixed attenuation above.
  - The confounded negatives were not re-tested.

**Amendment 2: why OSI, CO2 clearance, compliance and creatinine read low (2026-11-30, post hoc).**

This amendment answers Aartik's request to debug the low readings before treating these outcomes as detection only. It covers the PFVC-truth cell at 5× on site A only. Code: `PBWPFVC_SIM_BASE_OVERRIDE` and `PBWPFVC_INJURY_CELLS=pfvc` in `injury_sim.R`, and `injury_sim_decompose.R`. Nothing in the defaults changed.

- **The null holds.** In the existing 5× null cells, mean b2 is within about 0.017 of 0 for every outcome and alternative. False-positive rates are 1–7%. So the low readings shrink a real effect; they do not create one.
- **One switch at a time.** Mean b2 ÷ own estimand for the main design; 20 replicates per run (baseline: 100). The ratio's Monte Carlo SE is about 0.02–0.06.

  | Realistic base with… | Creatinine | OSI | CO2 | Compliance |
  |---|---|---|---|---|
  | nothing off (baseline) | 0.78 | 0.80 | 0.86 | 0.86 |
  | everything off | 1.00 | 1.01 | 0.95 | 1.01 |
  | informative measurement, liberation and death off | 1.04 | 0.98 | 0.99 | 1.00 |
  | informative measurement off | 0.89 | 0.92 | 0.89 | 0.94 |
  | informative liberation off | 0.89 | 0.86 | 0.96 | 0.95 |
  | informative death off | 0.78 | 0.80 | 0.88 | 0.88 |
  | curvature off | 0.81 | 0.92 | 0.93 | 0.92 |
  | AR noise off / t errors off / severity slope off / lung SD off | 0.77–0.81 | 0.75–0.86 | 0.84–0.86 | 0.84–0.86 |

- **Which part of y carries the bias.**
  - Each design is linear in y, so b2 on y is the sum of b2 on each part of y, fitted on the same rows. Ten replicates.
  - **AR noise and measurement error contribute about 0.** This rules out amendment 1's candidate, which was selection on the autocorrelated noise.
  - **The bias sits in each patient's own time course:**
    - random slope: −0.013 for compliance, +0.015 for OSI;
    - curvature: −0.007 to +0.010;
    - for creatinine, the acute rises: +0.016, which is the largest single part.
  - **Platelets net out:** curvature −0.004 against AR +0.006.
- **Mechanism.**
  - The generator's "worse than expected" includes the planted strain term. So, under PFVC truth, more-exposed patients are drawn more often and liberated later.
  - Compliance, lowest to highest PFVC tertile: 8.1 → 10.8 draws on the ventilator; liberated by day 7, 79% → 66%; deaths 7% → 14%.
  - Their windows are longer and more densely sampled. A trajectory that is not linear in time (curvature, an acute rise, a random slope correlated with staying) then gives a fitted slope that varies with exposure. That variation partly cancels the planted gradient.
  - This explains why the acute rises add to creatinine's attenuation even though they are independent of strain, and why the effect is multiplicative.
  - This is informative follow-up acting on the slope estimand: a property of the designs under this generator, not a coding error.
- **Two panel changes, tested (10 replicates; ratio against the own estimand on the same rows).**

  | Panel | Creatinine | OSI | CO2 | Compliance | Platelets |
  |---|---|---|---|---|---|
  | as analysed | 0.80 | 0.86 | 0.93 | 0.86 | 1.01 |
  | one draw per patient-day | 0.81 | 0.96 | 0.94 | 0.93 | 1.00 |
  | on-ventilator draws to day 3 | 1.06 | 1.02 | 1.05 | 1.00 | 1.07 |
  | both | 1.07 | 1.16 | 1.07 | 1.02 | 1.06 |

  - One draw per day removes part of the informative-measurement share (OSI, compliance) and leaves creatinine alone.
  - A day-3 window removes the attenuation but overshoots by about 5%, including for platelets, which were unbiased. It also discards data.
  - Neither is a clean fix. The null cell was not re-run under either.
- **Reading.**
  - Detection with these outcomes stands.
  - Their b2 is a conservative magnitude: about 15–20% low in this generator, more when acute rises are common.
  - Whether to adopt a fix (window, thinning) or to estimate the size of the effect only with the joint model, which models informative dropout directly, is Aartik's decision. The realistic base and the own estimand are unchanged.

## Amendment 2, addendum: creatinine on more planted seeds, and longer joint-model chains (2026-11-30, post hoc)

Aartik asked for more planted worlds for creatinine and longer chains for the hazard models. All runs used CLIF 2.1 synthetic data on Linux. CLIF 3.0 and Windows/macOS were reviewed, not run.

- **What was run.**
  - Two further plantings of the same 3× clone: seeds 20262129 and 20263129, sites `synthetic_clif_x3_s{2,3}_{null,pfvc,va}`. Each went through the unchanged pipeline (scripts 01–03, 21, 22).
  - The creatinine joint model was fitted in each world, both two-term forms, adjusted and unadjusted. Combined with amendment 1's seed, that gives 9 worlds × 2 forms.
  - `injury_planted_jm.R` now accepts the `_s<n>` site names.
  - Adjusted and unadjusted fits use the same data and agree to within 0.02, so the adjusted fits are shown below.
- **Creatinine b2 against its own estimand (adjusted).**

  | World | Form | Seed 1 | Seed 2 | Seed 3 | Own (seed 1–3) |
  |---|---|---|---|---|---|
  | null | PFVC | 0.054 ✗ | −0.015 | 0.003 | 0 |
  | PFVC | PFVC | 0.107 | 0.185 ✗ | 0.133 | 0.134–0.136 |
  | alveolar volume | PFVC | 0.068 ✗ | 0.038 | 0.012 | 0.016–0.022 |
  | null | alveolar volume | 0.129 | −0.161 | −0.067 | 0 |
  | PFVC | alveolar volume | 0.437 | 0.563 | 0.454 | 0.42–0.45 |
  | alveolar volume | alveolar volume | 0.252 | 0.165 | 0.047 | 0.09–0.11 |

  ✗ = the 95% interval misses the own estimand. The PFVC form's interval half-width is about 0.037; the alveolar-volume form's is about 0.165.

- **The excess on lambda does not repeat.**
  - Amendment 1 found the PFVC form reading high in the null and alveolar-volume worlds of seed 1. On seeds 2 and 3, those cells read −0.015 and 0.003 (null) and 0.038 and 0.012 (alveolar volume).
  - The three-seed means sit close to the own estimand: 0.014 against 0 (null), 0.141 against 0.136 (PFVC), 0.039 against 0.019 (alveolar volume).
  - Seed 1's excess is best read as chance, which the redraw test had already not excluded. Seed 1's null cell remains a false positive on the matched form.
- **The alveolar-volume form's null readings change sign** (+0.129, −0.161, −0.067). So there is no same-direction excess there either.
  - Each time, b1 moves the opposite way: +0.155 against −0.161 on seed 2. Across all 18 fits, b1 + b2 stays within 0.04 of its own value.
  - The two coefficients trade off along a ridge. The design pins their sum and splits it imprecisely. This is the known collinearity of log PBW and lambda, not bias.
  - An earlier working note called seed 2's −0.161 "the excess again". That was wrong: it has the opposite sign and sits on the ridge.
- **The PFVC form's intervals look too narrow.**
  - It misses its own estimand in 3 of 9 worlds (seed 1 null, seed 2 PFVC, seed 1 alveolar volume). Nominal is about 0.45 of 9.
  - Across seeds, b2 − own has an SD of about 0.035. The posterior SD is about 0.019. All seeds share one base cohort and its events, so 0.035 is a lower bound on the true spread.
  - **Cause: open.** In the plant, each clone draws its own slope and measurement error. Clones share covariates, the native baseline, draw times and the duplicated deaths, extubations and RRT. So the cloning is not an obvious source of narrow intervals, but it is not excluded.
  - The alternative is that the model is mis-specified for this outcome: the planted strain term accrues over days on the ventilator, and follow-up is informative. If so, real-data intervals would be too narrow as well.
  - A K=1 planting, or a fit that clusters by original patient, would separate the two. That is the proposed next run.
  - The alveolar-volume form covers in all 9 worlds, but its intervals are about four times wider. In the alveolar-volume world, two of three seeds include 0. Covering here is weak evidence.
- **Size.** Three seeds cannot confirm or refute amendment 2's attenuation of about 0.8. Per-seed ratios in the PFVC world are 0.79, 1.38 and 0.98.
- **Longer chains for the hazards** (creatinine, PFVC form, seed-1 PFVC world).
  - Runs: 14,000 iterations, 3,000 burn-in, thin 10, against the default.
  - Worst hazard R-hat: 1.71 → 1.27 (adjusted) and 2.05 → 1.10 (unadjusted).
  - The terms still failing are the age spline, `ns(age10, 4)`, in the death and RRT hazards. The size terms pass.
  - b2 is unchanged: 0.107 → 0.109 adjusted, 0.111 → 0.109 unadjusted, in the injury direction used above. The model's raw coefficient carries the opposite sign. R-hat of b2 ≤ 1.03.
  - Each fit takes about 45 minutes. The hazards were never planted (they are cloned native events), so these R-hats are a convergence check only.
  - The age spline is the remaining problem. Options: a simpler age term in the hazards (linear, or 2 df), or still longer chains.
- **What this changes.**
  - Creatinine's b2 is centred on its target across seeds: the bias concern from amendment 1 is not supported.
  - Its intervals from the PFVC form look about half as wide as they should be. Until the K=1 check runs, read a creatinine interval as roughly ±2× its stated half-width, and read creatinine alongside platelets.
  - AKI stays a secondary outcome, as Aartik decided.
