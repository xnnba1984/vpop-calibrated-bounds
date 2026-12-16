
# E Sensitivity analyses and additional results

## E.1 Calibration on past problems

Each of the five past problems fits the bounds to the problem's own Q2W arms, measured before the dose at week 12, and treats its Q4W outcomes as targets (Section 4.1). The bounds use the likelihood-ratio (LR) form with $z=1.96$ on the pool of 30,000 virtual patients and the grid of Section B.5. Table {{tab:E-gstar}} gives $\Gamma^*_k$ for each problem under both criteria. NIPPON is added as a sixth problem in two versions, with the background modeled without and with a statin. Its bounds were fitted to its 150 mg Q2W arm. Its two Q4W outcomes are the targets. Table {{tab:E-paths}} gives the bounds for each Q4W outcome of the five problems at four grid values.

::: {.tbl id="E-gstar" widths="1.75,1.15,1.95,0.8,0.85"}
**Table {{tab:E-gstar}}. Limits needed by the past problems of the alirocumab model.** $\Gamma^*_k$ under both criteria for the five past problems and for NIPPON as a sixth problem, with the calibrated limits.

| Problem | Q2W calibration arms | Held-out Q4W outcomes | $\Gamma^*_k$, compatible criterion | $\Gamma^*_k$, inside criterion |
|---|---|---|---|---|
| DFI11565 | 50, 100 and 150 mg Q2W | 200 and 300 mg Q4W | 1.25 | 5 |
| CL-1003 | 150 mg Q2W | 150, 200 and 300 mg Q4W | 1.5 | 2.5 |
| CHOICE I, statin stratum | 75 mg Q2W | 300 mg Q4W | 2 | 3 |
| CHOICE I, no-statin stratum | 75 mg Q2W | 300 mg Q4W | 1.25 | 1.5 |
| CHOICE II | 75 mg Q2W | 150 mg Q4W, trough and mean of weeks 9 to 12 | 1.25 | 2 |
| Calibrated limit $\hat\Gamma$, five problems | – | – | 2 | 5 |
| NIPPON, modeled without a statin | 150 mg Q2W | 150 mg Q4W, trough and mean of weeks 10 and 12 | 1.25 | 1.5 |
| NIPPON, modeled with a statin | 150 mg Q2W | 150 mg Q4W, trough and mean of weeks 10 and 12 | 1 | 1.25 |
| $\hat\Gamma$, six problems with NIPPON in either version | – | – | 2 | 5 |

Q4W outcomes are troughs at week 12 unless stated. A problem meets a criterion at a grid value only if all its outcomes do. Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

::: {.tbl id="E-paths" widths="1.55,1.35,0.9,0.9,0.9,0.9"}
**Table {{tab:E-paths}}. Bounds for the held-out Q4W outcomes of the five past problems along the grid.** Each problem fits the bounds to its own Q2W arms.

| Outcome | Observed estimate (95% CI) | $\Gamma=1.25$ | $\Gamma=2$ | $\Gamma=3$ | $\Gamma=5$ |
|---|---|---|---|---|---|
| *DFI11565* |  |  |  |  |  |
| 200 mg Q4W | −43.2 (−49.7 to −36.7) | −50.1 to −41.9 | −50.3 to −37.6 | −51.2 to −35.9 | −52.5 to −34.2 |
| 300 mg Q4W | −47.7 (−54 to −41.4) | −60.1 to −52.4 | −61.9 to −49.6 | −63.5 to −48.4 | −65.4 to −47.3 |
| *CL-1003* |  |  |  |  |  |
| 150 mg Q4W | −28.9 (−38.9 to −18.9) | −48.3 to −34.8 | −57.6 to −25.9 | −63.5 to −22 | −69.3 to −19.2 |
| 200 mg Q4W | −31.5 (−41.1 to −21.9) | −55.1 to −41.5 | −64.3 to −31.9 | −69.8 to −27.7 | −74.5 to −24.8 |
| 300 mg Q4W | −42.5 (−52.5 to −32.5) | −64 to −51.2 | −71.9 to −42.4 | −75.9 to −38.3 | −77.5 to −35.4 |
| *CHOICE I, statin stratum* |  |  |  |  |  |
| 300 mg Q4W | −58 (−60.7 to −55.3) | −55.6 to −51.2 | −56.6 to −41.8 | −58.5 to −36.2 | −60.7 to −33 |
| *CHOICE I, no-statin stratum* |  |  |  |  |  |
| 300 mg Q4W | −60 (−62.7 to −57.3) | −58.8 to −48.6 | −62.6 to −46.9 | −63.9 to −46.1 | −65.6 to −44.4 |
| *CHOICE II* |  |  |  |  |  |
| 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | −46 to −34.5 | −51.2 to −29.2 | −53.8 to −26.9 | −54.6 to −24.6 |
| 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | −54.1 to −47.1 | −55.4 to −45.7 | −56.2 to −44.9 | −57 to −44.2 |

Bounds and observed estimates are percent changes in LDL-C from baseline under the LR form. CI, confidence interval; LDL-C, low-density lipoprotein cholesterol; LR, likelihood ratio; Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

Under the inside criterion, $\Gamma^*_k$ ranged from 1.5 to 5 and $\hat\Gamma=5$, set by DFI11565. Under the compatible criterion, it ranged from 1.25 to 2 and $\hat\Gamma=2$, set by the statin stratum of CHOICE I. With NIPPON as a sixth problem, $\hat\Gamma$ stayed at 5 and 2 in both versions. For 300 mg Q4W in DFI11565, the bounds met the 95% confidence interval (CI) of the observed estimate from $\Gamma=1.25$ and contained the estimate from $\Gamma=5$.

## E.2 Leave-one-trial-out checks on the past problems

In each leave-one-trial-out step, one past problem plays the new problem. Its limit is the largest $\Gamma^*_k$ of the other four problems (Section B.5). Its bounds are fitted to its own Q2W arms. Table {{tab:E-loto}} gives the bounds at the limits from both criteria. The two CHOICE I strata are separate problems. The stratum that is not held out stays among the past problems. Each outcome supports two threshold decisions, a reduction in LDL-C of at least 40% and of at least 50% (Table {{tab:E-loto-dec}}).

::: {.tbl id="E-loto" widths="1.55,1.3,0.6,1.2,0.6,1.2"}
**Table {{tab:E-loto}}. Leave-one-trial-out bounds for the held-out Q4W outcomes of the five past problems.** Each past problem in turn plays the new problem. Its limit is the largest $\Gamma^*_k$ of the other four problems under each criterion.

| Held-out outcome | Observed estimate (95% CI) | Limit, compatible criterion | Bounds at that limit | Limit, inside criterion | Bounds at that limit |
|---|---|---|---|---|---|
| DFI11565, 200 mg Q4W | −43.2 (−49.7 to −36.7) | 2 | −50.3 to −37.6, inside | 3 | −51.2 to −35.9, inside |
| DFI11565, 300 mg Q4W | −47.7 (−54 to −41.4) | 2 | −61.9 to −49.6, compatible | 3 | −63.5 to −48.4, compatible |
| CL-1003, 150 mg Q4W | −28.9 (−38.9 to −18.9) | 2 | −57.6 to −25.9, inside | 5 | −69.3 to −19.2, inside |
| CL-1003, 200 mg Q4W | −31.5 (−41.1 to −21.9) | 2 | −64.3 to −31.9, compatible | 5 | −74.5 to −24.8, inside |
| CL-1003, 300 mg Q4W | −42.5 (−52.5 to −32.5) | 2 | −71.9 to −42.4, inside | 5 | −77.5 to −35.4, inside |
| CHOICE I, statin stratum, 300 mg Q4W | −58 (−60.7 to −55.3) | 1.5 | −55 to −47.2, incompatible | 5 | −60.7 to −33, inside |
| CHOICE I, no-statin stratum, 300 mg Q4W | −60 (−62.7 to −57.3) | 2 | −62.6 to −46.9, inside | 5 | −65.6 to −44.4, inside |
| CHOICE II, 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | 2 | −51.2 to −29.2, inside | 5 | −54.6 to −24.6, inside |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | 2 | −55.4 to −45.7, inside | 5 | −57 to −44.2, inside |

Bounds are fitted to the held-out problem's own Q2W arms. Inside, observed estimate within the bounds; compatible, observed estimate outside the bounds with its 95% CI intersecting them; incompatible, no intersection. Outcomes are troughs at week 12 unless stated. CI, confidence interval; Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

::: {.tbl id="E-loto-dec" widths="1.9,0.8,1.05,1.05,0.85,0.85"}
**Table {{tab:E-loto-dec}}. Threshold decisions for the held-out outcomes of the five past problems.** Each cell gives the decision for a reduction in LDL-C of at least 40% and of at least 50%.

| Held-out outcome | Observed estimate | Bounds, compatible-criterion limit | Bounds, inside-criterion limit | Point prediction, single calibrated population | Point prediction, published population model |
|---|---|---|---|---|---|
| DFI11565, 200 mg Q4W | R, N | U, U | U, U | R, N | R, N |
| DFI11565, 300 mg Q4W | R, N | R, U | R, U | R, R | R, R |
| CL-1003, 150 mg Q4W | N, N | U, U | U, U | R, N | R, N |
| CL-1003, 200 mg Q4W | N, N | U, U | U, U | R, N | R, N |
| CL-1003, 300 mg Q4W | R, N | R, U | U, U | R, R | R, R |
| CHOICE I, statin stratum, 300 mg Q4W | R, R | R, U | U, U | R, R | R, R |
| CHOICE I, no-statin stratum, 300 mg Q4W | R, R | R, U | R, U | R, R | R, R |
| CHOICE II, 150 mg Q4W, trough | R, N | U, U | U, U | R, N | R, N |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | R, R | R, U | R, U | R, R | R, R |

R, reduction reached (the interval or the value lies at or below the threshold); N, not reached (the interval or the value lies above it); U, undetermined (the interval contains the threshold). The observed estimate gives the decision used to judge the others. LDL-C, low-density lipoprotein cholesterol.
:::

At the compatible-criterion limit, the bounds were compatible with 8 of 9 held-out outcomes and contained 6. At the inside-criterion limit, they were compatible with 9 and contained 8. Of the 18 decisions, the bounds settled 5 at the compatible-criterion limit and 3 at the inside-criterion limit and made no wrong decision. The point predictions of the single calibrated population and of the published population model each made 4 wrong decisions.

## E.3 Held-out outcomes, error bands and decisions

Table {{tab:E-heldout}} gives the bounds for all 12 held-out Q4W outcomes beside the two error bands. The limits follow Section 4.1. DFI11565, CL-1003, CHOICE I and CHOICE II use their leave-one-trial-out limits under the inside criterion from Section E.2, which are 3 for DFI11565 and 5 for CL-1003, CHOICE I and CHOICE II. The bounds are fitted to the trial's own Q2W arms. NIPPON uses $\hat\Gamma=5$ from all five past problems, set before its Q4W results were examined, with the bounds fitted to its 150 mg Q2W arm. MSC14864 has no Q2W arm. Its bounds come from the two-level model at the pair of limits calibrated on the same five past problems, $(\hat\Gamma_0,\hat\Gamma_B)=(1.25,2)$ (Section E.6). Each error band is a point prediction plus or minus the largest absolute error of that prediction over the past problems (Table {{tab:E-heldout-point}}). Table {{tab:E-heldout-dec}} gives the threshold decisions and Table {{tab:E-heldout-sum}} the counts by group of trials.

::: {.tbl id="E-heldout" widths="1.75,1.2,0.5,1.05,1,1"}
**Table {{tab:E-heldout}}. Bounds and error bands for the 12 held-out Q4W outcomes.** Calibrated bounds at the limit for each trial are shown beside the two error bands.

| Held-out outcome | Observed estimate (95% CI) | Limit | Calibrated bounds | Band, single calibrated population | Band, published population model |
|---|---|---|---|---|---|
| *Trials never used by the original model* |  |  |  |  |  |
| CHOICE I, statin stratum, 300 mg Q4W | −58 (−60.7 to −55.3) | 5 | −60.7 to −33, inside | −69 to −35.8, inside | −73.4 to −40.2, inside |
| CHOICE I, no-statin stratum, 300 mg Q4W | −60 (−62.7 to −57.3) | 5 | −65.6 to −44.4, inside | −69.4 to −36.2, inside | −69.4 to −36.2, inside |
| CHOICE II, 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | 5 | −54.6 to −24.6, inside | −57.1 to −23.9, inside | −57.1 to −23.9, inside |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | 5 | −57 to −44.2, inside | −67.4 to −34.2, inside | −67.4 to −34.2, inside |
| NIPPON, 150 mg Q4W, trough | −43.8 (−48.1 to −39.5) | 5 | −65.3 to −27, inside | −63.6 to −30.4, inside | −57.1 to −23.9, inside |
| NIPPON, 150 mg Q4W, mean of weeks 10 and 12 | −54.2 (−57.9 to −50.5) | 5 | −67 to −44.8, inside | −72.2 to −39, inside | −65 to −31.8, inside |
| MSC14864, 300 mg Q4W | −58.6 (−64.7 to −52.5) | $\Gamma_0=1.25$, $\Gamma_B=2$ | −74.1 to −38, inside | −73.4 to −40.2, inside | −73.4 to −40.2, inside |
| *Trials used to build the original model* |  |  |  |  |  |
| DFI11565, 200 mg Q4W | −43.2 (−49.7 to −36.7) | 3 | −51.2 to −35.9, inside | −59.8 to −26.6, inside | −64.7 to −31.5, inside |
| DFI11565, 300 mg Q4W | −47.7 (−54 to −41.4) | 3 | −63.5 to −48.4, compatible | −70.8 to −37.6, inside | −73.4 to −40.2, inside |
| CL-1003, 150 mg Q4W | −28.9 (−38.9 to −18.9) | 5 | −69.3 to −19.2, inside | −48.9 to −34.5, compatible | −50.9 to −32.6, compatible |
| CL-1003, 200 mg Q4W | −31.5 (−41.1 to −21.9) | 5 | −74.5 to −24.8, inside | −55.3 to −40.9, compatible | −57.2 to −39, compatible |
| CL-1003, 300 mg Q4W | −42.5 (−52.5 to −32.5) | 5 | −77.5 to −35.4, inside | −64 to −49.6, compatible | −66 to −47.7, compatible |

Bounds and bands are percent changes in LDL-C from baseline. Inside, observed estimate within the interval; compatible, observed estimate outside it with its 95% CI intersecting it. Outcomes are troughs at week 12 unless stated. CI, confidence interval; LDL-C, low-density lipoprotein cholesterol; Q4W, every 4 weeks.
:::

::: {.tbl id="E-heldout-point" widths="1.75,0.75,0.8,1.6,1.6"}
**Table {{tab:E-heldout-point}}. Point predictions and the largest past errors behind the error bands.** The largest past error is the largest absolute error of the point prediction over the past problems, with the outcome where it occurred.

| Held-out outcome | Single calibrated population | Published population model | Largest past error, single | Largest past error, published |
|---|---|---|---|---|
| *Trials never used by the original model* |  |  |  |  |
| CHOICE I, statin stratum, 300 mg Q4W | −52.4 | −56.8 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| CHOICE I, no-statin stratum, 300 mg Q4W | −52.8 | −52.8 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| CHOICE II, 150 mg Q4W, trough | −40.5 | −40.5 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −50.8 | −50.8 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| NIPPON, 150 mg Q4W, trough | −47 | −40.5 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| NIPPON, 150 mg Q4W, mean of weeks 10 and 12 | −55.6 | −48.4 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| MSC14864, 300 mg Q4W | −56.8 | −56.8 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| *Trials used to build the original model* |  |  |  |  |
| DFI11565, 200 mg Q4W | −43.2 | −48.1 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| DFI11565, 300 mg Q4W | −54.2 | −56.8 | 16.6 (CL-1003, 200 mg Q4W) | 16.6 (CL-1003, 200 mg Q4W) |
| CL-1003, 150 mg Q4W | −41.7 | −41.7 | 7.2 (CHOICE I, no-statin stratum, 300 mg Q4W) | 9.1 (DFI11565, 300 mg Q4W) |
| CL-1003, 200 mg Q4W | −48.1 | −48.1 | 7.2 (CHOICE I, no-statin stratum, 300 mg Q4W) | 9.1 (DFI11565, 300 mg Q4W) |
| CL-1003, 300 mg Q4W | −56.8 | −56.8 | 7.2 (CHOICE I, no-statin stratum, 300 mg Q4W) | 9.1 (DFI11565, 300 mg Q4W) |

Values are percent changes in LDL-C from baseline and errors are in percentage points. For MSC14864, which has no data of its own, the single calibrated population is the reference population. LDL-C, low-density lipoprotein cholesterol.
:::

::: {.tbl id="E-heldout-dec" widths="1.75,0.65,0.7,0.7,0.7,0.95,1.05"}
**Table {{tab:E-heldout-dec}}. Threshold decisions for the 12 held-out Q4W outcomes.** Each cell gives the decision for a reduction in LDL-C of at least 40% and of at least 50%.

| Held-out outcome | Observed estimate | Calibrated bounds | Band, single | Band, published | Point prediction, single | Point prediction, published |
|---|---|---|---|---|---|---|
| *Trials never used by the original model* |  |  |  |  |  |  |
| CHOICE I, statin stratum, 300 mg Q4W | R, R | U, U | U, U | R, U | R, R | R, R |
| CHOICE I, no-statin stratum, 300 mg Q4W | R, R | R, U | U, U | U, U | R, R | R, R |
| CHOICE II, 150 mg Q4W, trough | R, N | U, U | U, U | U, U | R, N | R, N |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | R, R | R, U | U, U | U, U | R, R | R, R |
| NIPPON, 150 mg Q4W, trough | R, N | U, U | U, U | U, U | R, N | R, N |
| NIPPON, 150 mg Q4W, mean of weeks 10 and 12 | R, R | R, U | U, U | U, U | R, R | R, N |
| MSC14864, 300 mg Q4W | R, R | U, U | R, U | R, U | R, R | R, R |
| *Trials used to build the original model* |  |  |  |  |  |  |
| DFI11565, 200 mg Q4W | R, N | U, U | U, U | U, U | R, N | R, N |
| DFI11565, 300 mg Q4W | R, N | R, U | U, U | R, U | R, R | R, R |
| CL-1003, 150 mg Q4W | N, N | U, U | U, N | U, U | R, N | R, N |
| CL-1003, 200 mg Q4W | N, N | U, U | R, U | U, U | R, N | R, N |
| CL-1003, 300 mg Q4W | R, N | U, U | R, U | R, U | R, R | R, R |

R, reduction reached (the interval or the value lies at or below the threshold); N, not reached (the interval or the value lies above it); U, undetermined (the interval contains the threshold). Single, single calibrated population; published, published population model. LDL-C, low-density lipoprotein cholesterol; Q4W, every 4 weeks.
:::

::: {.tbl id="E-heldout-sum" widths="2.5,0.75,0.85,0.75,0.85,0.8"}
**Table {{tab:E-heldout-sum}}. Summary of the held-out Q4W outcomes by group of trials.** The first two groups repeat Table 3 of the main text. The last group combines them.

| Method | Outcomes inside | Outcomes compatible | Mean width | Decisions settled | Wrong decisions |
|---|---|---|---|---|---|
| *Four trials never used by the original model: 7 outcomes, 14 decisions* |  |  |  |  |  |
| Calibrated bounds | 7 | 7 | 26.9 | 3 | 0 |
| Band, single calibrated population | 7 | 7 | 33.2 | 1 | 0 |
| Band, published population model | 7 | 7 | 33.2 | 2 | 0 |
| Point prediction, single calibrated population | – | – | – | 14 | 0 |
| Point prediction, published population model | – | – | – | 14 | 1 |
| *Two trials used to build the original model: 5 outcomes, 10 decisions* |  |  |  |  |  |
| Calibrated bounds | 4 | 5 | 34.5 | 1 | 0 |
| Band, single calibrated population | 2 | 5 | 21.9 | 3 | 1 |
| Band, published population model | 2 | 5 | 24.2 | 2 | 0 |
| Point prediction, single calibrated population | – | – | – | 10 | 4 |
| Point prediction, published population model | – | – | – | 10 | 4 |
| *All six trials: 12 outcomes, 24 decisions* |  |  |  |  |  |
| Calibrated bounds | 11 | 12 | 30.1 | 4 | 0 |
| Band, single calibrated population | 9 | 12 | 28.5 | 4 | 1 |
| Band, published population model | 9 | 12 | 29.5 | 4 | 0 |
| Point prediction, single calibrated population | – | – | – | 24 | 4 |
| Point prediction, published population model | – | – | – | 24 | 5 |

Compatible counts include the outcomes inside. Widths are in percentage points. Dashes mark quantities that do not apply to point predictions.
:::

For the 7 outcomes of the four trials never used by the original model, the bounds contained all 7 with a mean width of 26.9 points. Both bands also contained all 7, with a mean width of 33.2 points. For the 5 outcomes of the two trials used to build it, the bounds contained 4. The fifth, 300 mg Q4W in DFI11565 at −47.7%, lay 0.7 points above the upper end of −48.4%. Both bands contained 2 of the 5 and none of the three CL-1003 outcomes. Over all 12 outcomes, the bounds contained 11 and were compatible with 12. They settled 4 of the 24 decisions and made no wrong decision.

## E.4 Tipping points of five conclusions

A conclusion about an untested regimen holds at a given $\Gamma$ when the relevant end of the bounds lies on the stated side of its threshold. Its tipping point $\Gamma^\dagger$ is the largest grid value up to which it holds, on the grid from 1.25 to 50 of Section B.5. The bounds use the LR form with $z=1.96$ on the pool of 30,000 virtual patients. They were fitted to the five Q2W arms of the phase 2 trials DFI11565, CL-1003 and DFI11566 and, separately, to the three Q2W arms of DFI11565. All regimens were simulated with a statin. The conclusions about 300 mg Q4W refer to week 12 and those about dosing every 8 weeks (Q8W) and every 12 weeks (Q12W) to week 24, all before the dose. Table {{tab:E-tipping}} gives the bounds at $\Gamma=2$ and 4 with the tipping points. Table {{tab:E-tipping-ends}} gives the relevant end along the grid.

::: {.tbl id="E-tipping" widths="2.2,0.65,0.95,0.95,0.55,0.6,0.6"}
**Table {{tab:E-tipping}}. Tipping points of five conclusions in the alirocumab model.** Bounds at two limits, the tipping point and its ratio to the calibrated limit under each criterion.

| Conclusion | Reference population | $\Gamma=2$ | $\Gamma=4$ | $\Gamma^\dagger$ | $\Gamma^\dagger/\hat\Gamma$, compatible | $\Gamma^\dagger/\hat\Gamma$, inside |
|---|---|---|---|---|---|---|
| *Calibrated on the five Q2W arms of DFI11565, CL-1003 and DFI11566* |  |  |  |  |  |  |
| C1. 300 mg Q4W lowers LDL-C less than 150 mg Q2W | 9.1 | 6.5 to 16.7 | 4.1 to 20.7 | $\ge50$ | $\ge25$ | $\ge10$ |
| C2. 300 mg Q4W lowers LDL-C by at least 40% | −56.8 | −61.5 to −49.4 | −64.4 to −46.9 | $\ge50$ | $\ge25$ | $\ge10$ |
| C3. 300 mg Q8W lowers LDL-C by less than 30% | −20.2 | −23.2 to −9.4 | −25.3 to −6.3 | 10 | 5 | 2 |
| C4. 600 mg Q12W lowers LDL-C by less than 30% | −12.7 | −16.7 to −3.6 | −19.7 to −1.9 | 20 | 10 | 4 |
| C5. 600 mg Q8W lowers LDL-C by less than 50% | −36.1 | −39.6 to −20.6 | −43.6 to −15.9 | 10 | 5 | 2 |
| *Calibrated on the three Q2W arms of DFI11565* |  |  |  |  |  |  |
| C1. 300 mg Q4W lowers LDL-C less than 150 mg Q2W | 9.1 | 6.8 to 16.6 | 4.8 to 20.4 | $\ge50$ | $\ge25$ | $\ge10$ |
| C2. 300 mg Q4W lowers LDL-C by at least 40% | −56.8 | −61.9 to −49.6 | −64.6 to −47.8 | $\ge50$ | $\ge25$ | $\ge10$ |
| C3. 300 mg Q8W lowers LDL-C by less than 30% | −20.2 | −22.9 to −9.4 | −24.3 to −6.5 | 10 | 5 | 2 |
| C4. 600 mg Q12W lowers LDL-C by less than 30% | −12.7 | −16.4 to −3.7 | −18.6 to −2 | 20 | 10 | 4 |
| C5. 600 mg Q8W lowers LDL-C by less than 50% | −36.1 | −39.4 to −20.7 | −42.6 to −16.5 | 10 | 5 | 2 |

C1 concerns the difference between the two regimens at week 12 in percentage points and holds while the lower end is above 0. C2 concerns week 12 and holds while the upper end is below −40%. C3 to C5 concern week 24 and hold while the lower end is above the stated reduction. All values are measured before the dose with a statin as background. A value of $\ge50$ means that the conclusion holds on the whole grid. The ratios use $\hat\Gamma=2$ (compatible criterion) and $\hat\Gamma=5$ (inside criterion). LDL-C, low-density lipoprotein cholesterol; Q2W, Q4W, Q8W and Q12W, every 2, 4, 8 and 12 weeks.
:::

::: {.tbl id="E-tipping-ends" widths="0.6,1.18,1.18,1.18,1.18,1.18"}
**Table {{tab:E-tipping-ends}}. Relevant end of the bounds for the five conclusions along the grid.** The relevant end is the lower end for C1, C3, C4 and C5 and the upper end for C2.

| $\Gamma$ | C1 | C2 | C3 | C4 | C5 |
|---|---|---|---|---|---|
| *Calibrated on the five Q2W arms of DFI11565, CL-1003 and DFI11566* |  |  |  |  |  |
| 1.25 | 7.6 | −52.8 | −22.5 | −14.9 | −38.8 |
| 1.5 | 7.4 | −51.3 | −22.6 | −15.6 | −38.5 |
| 2 | 6.5 | −49.4 | −23.2 | −16.7 | −39.6 |
| 2.5 | 5.7 | −48.5 | −23.8 | −17.6 | −40.8 |
| 3 | 5.1 | −47.8 | −24.3 | −18.3 | −41.9 |
| 4 | 4.1 | −46.9 | −25.3 | −19.7 | −43.6 |
| 5 | 3.4 | −46.2 | −26.2 | −20.8 | −45.1 |
| 6 | 2.8 | −45.7 | −27 | −21.8 | −46.3 |
| 8 | 2.1 | −44.8 | −28.4 | −23.6 | −48.2 |
| 10 | 1.6 | −44.2 | −29.6 | −25 | −49.7 |
| 15 | 0.8 | −43.1 | −32 | −27.8 | −52.5 |
| 20 | 0.5 | −42.4 | – | −29.8 | – |
| 30 | 0.1 | −41.4 | – | −32.7 | – |
| 50 | 0.004 | −40.3 | – | – | – |
| *Calibrated on the three Q2W arms of DFI11565* |  |  |  |  |  |
| 1.25 | 7.6 | −52.4 | −22.5 | −14.9 | −38.9 |
| 1.5 | 7.5 | −51.1 | −22.6 | −15.6 | −38.5 |
| 2 | 6.8 | −49.6 | −22.9 | −16.4 | −39.4 |
| 2.5 | 6.2 | −48.9 | −23.3 | −17.1 | −40.3 |
| 3 | 5.6 | −48.4 | −23.7 | −17.7 | −41.2 |
| 4 | 4.8 | −47.8 | −24.3 | −18.6 | −42.6 |
| 5 | 4.2 | −47.3 | −24.9 | −19.5 | −43.7 |
| 6 | 3.7 | −46.9 | −25.6 | −20.2 | −44.8 |
| 8 | 2.9 | −46.2 | −26.8 | −21.7 | −46.5 |
| 10 | 2.4 | −45.6 | −27.9 | −23 | −47.9 |
| 15 | 1.5 | −44.5 | −30.3 | −25.8 | −50.8 |
| 20 | 0.9 | −43.6 | – | −28 | – |
| 30 | 0.4 | −42.3 | – | −31.3 | – |
| 50 | 0.1 | −40.8 | – | – | – |

C1 to C5 are defined in Table {{tab:E-tipping}}. C1 is in percentage points and the others in percent change in LDL-C from baseline. The search stopped at the first grid value at which a conclusion no longer held. Dashes mark grid values that were not computed. LDL-C, low-density lipoprotein cholesterol.
:::

C1 and C2 held at every grid value up to 50 under both calibration sets. C3, C5 and C4 had tipping points of 10, 10 and 20, which are 2 to 4 times the inside-criterion $\hat\Gamma$ of 5. The two calibration sets gave the same tipping points.

## E.5 NIPPON with and without a statin

NIPPON enrolled patients on non-statin lipid-lowering therapy, diet alone or atorvastatin 5 mg. The main analysis modeled it without a statin. Here the analysis is repeated with a statin as background. In both versions the bounds were fitted to the 150 mg Q2W arm, measured before the dose at week 12, and evaluated for the 150 mg Q4W arm at the trough and as the mean of weeks 10 and 12. The limits are $\Gamma=2$ and 5, the calibrated limits of the five past problems under the compatible and inside criteria (Table {{tab:E-nippon}}).

::: {.tbl id="E-nippon" widths="1.45,1.2,0.65,0.65,0.95,0.95,0.65"}
**Table {{tab:E-nippon}}. NIPPON modeled with and without a statin as background therapy.** Bounds were fitted to the 150 mg Q2W arm of NIPPON at the calibrated limits of the five past problems.

| Outcome | Observed estimate (95% CI) | Published population model | Single calibrated population | Bounds, $\Gamma=2$ | Bounds, $\Gamma=5$ | $\Gamma^*$, compatible / inside |
|---|---|---|---|---|---|---|
| *Modeled without a statin (main analysis)* |  |  |  |  |  |  |
| 150 mg Q4W, trough | −43.8 (−48.1 to −39.5) | −40.5 | −47 | −55.1 to −37.8, inside | −65.3 to −27, inside | 1 / 1.25 |
| 150 mg Q4W, mean of weeks 10 and 12 | −54.2 (−57.9 to −50.5) | −48.4 | −55.6 | −59.7 to −50.2, inside | −67 to −44.8, inside | 1.25 / 1.5 |
| *Modeled with a statin* |  |  |  |  |  |  |
| 150 mg Q4W, trough | −43.8 (−48.1 to −39.5) | −41.7 | −41.7 | −57.6 to −30.5, inside | −68.8 to −24.3, inside | 1 / 1.25 |
| 150 mg Q4W, mean of weeks 10 and 12 | −54.2 (−57.9 to −50.5) | −52.5 | −52.5 | −65.1 to −46.2, inside | −71.4 to −43.2, inside | 1 / 1.25 |

Values are percent changes in LDL-C from baseline. Troughs are measured before the dose at week 12. The limit needed by each outcome is $\Gamma^*$. CI, confidence interval; LDL-C, low-density lipoprotein cholesterol; Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

At both limits and in both versions, the bounds contained the observed estimates of both outcomes. The limit $\Gamma^*$ was at most 1.5 for every outcome in either version.

## E.6 Differences between trial populations

The two-level model of Section 2.3 has a base population and one population for each trial (Section B.6). Table {{tab:E-twolevel}} fits it to the 25 Q2W outcomes of the 23 trial populations of Table {{tab:C-pops}} over a grid of 30 pairs of $\Gamma_0$ and $\Gamma_B$. Table {{tab:E-seven}} compares one shared population, separate populations for each trial and the two-level model on the seven populations of DFI11565, CL-1003, DFI11566, MONO, the two CHOICE I strata and CHOICE II. In the two-level notation, one shared population at limit $\Gamma$ has $\Gamma_0=\Gamma$ and $\Gamma_B=1$. Separate populations at limit $\Gamma$ have $\Gamma_0=1$ and $\Gamma_B=\Gamma$. Their fits use either the 9 Q2W outcomes or all 18 Q2W and Q4W outcomes of these populations. Table {{tab:E-twolevel-calib}} calibrates the pair of limits on the five past problems as in Section 2.3. Each past problem in turn is a new trial without data, with the bounds fitted to the pre-dose outcomes of the other 21 of the 22 populations without NIPPON (Section B.6). Table {{tab:E-newtrial}} treats NIPPON and MSC14864 as new trials without data. For NIPPON, the calibration data were the 32 pre-dose summaries, Q2W and Q4W, of the other 22 populations of Table {{tab:C-pops}}. For MSC14864, they were the 34 pre-dose summaries of all 23 populations, which add the 2 of NIPPON. The fit for NIPPON did not use the summary of MSC14864. Table {{tab:E-loto-new}} holds out each of the five past problems as a new trial and fits the bounds to the pre-dose outcomes of the other trials among the seven populations. Table {{tab:E-loto-sel}} repeats this check at the pair chosen by the selection rule and at the pair chosen again without the held-out trial. It also gives the bounds fitted to the other 21 of the 22 populations used for the calibration. Table {{tab:E-borrow}} repeats the check of Table {{tab:E-loto-new}} with the held-out trial's own Q2W arms added to the calibration data, with the bounds for each outcome in Table {{tab:E-borrow-one}} and Table {{tab:E-borrow-two}}. All analyses use the LR form with $z=1.96$ and the pool of 30,000 virtual patients.

::: {.tbl id="E-twolevel" widths="0.5,1.2,1.2,1.2,1.2,1.2"}
**Table {{tab:E-twolevel}}. Fit of the two-level model to the 25 Q2W outcomes of the 23 trial populations.** Each cell gives $Q_{\min}$ with its $P$ value against $\chi^2_{25}$.

| $\Gamma_0$ | $\Gamma_B=1$ | $\Gamma_B=1.25$ | $\Gamma_B=1.5$ | $\Gamma_B=2$ | $\Gamma_B=3$ |
|---|---|---|---|---|---|
| 1 | 408.9 ($4.7\times10^{-71}$) | 126.7 ($1.5\times10^{-15}$) | 58 ($2\times10^{-4}$) | 18.6 (0.82) | 5.9 ($>0.99$) |
| 1.25 | 348 ($1.3\times10^{-58}$) | 82.7 ($4.2\times10^{-8}$) | 27.6 (0.33) | 10.2 ($>0.99$) | 3.2 ($>0.99$) |
| 1.5 | 343.3 ($1.1\times10^{-57}$) | 72.2 ($1.8\times10^{-6}$) | 20.9 (0.7) | 6.3 ($>0.99$) | 2.3 ($>0.99$) |
| 2 | 338.1 ($1.3\times10^{-56}$) | 60.6 ($8.6\times10^{-5}$) | 15.2 (0.94) | 3 ($>0.99$) | 1.4 ($>0.99$) |
| 3 | 332.7 ($1.5\times10^{-55}$) | 48.8 (0.003) | 9.9 ($>0.99$) | 1.4 ($>0.99$) | 0.6 ($>0.99$) |
| 5 | 328 ($1.4\times10^{-54}$) | 38.3 (0.043) | 5.6 ($>0.99$) | 0.4 ($>0.99$) | 0.1 ($>0.99$) |

A value of $\Gamma_B=1$ means one population shared by all trials. A value of $\Gamma_0=1$ fixes the base population at the reference population, which leaves separate populations for each trial with limit $\Gamma_B$. The 95% quantile of $\chi^2_{25}$ is 37.7. Q2W, every 2 weeks.
:::

::: {.tbl id="E-seven" widths="1.6,0.6,0.75,0.6,0.75,0.55,0.75,0.9"}
**Table {{tab:E-seven}}. One shared population, separate populations and the two-level model on the seven populations of the original data set.** $Q_{\min}$ on the 9 Q2W outcomes and on all 18 outcomes, and the held-out comparison that fits the bounds to the Q2W outcomes and evaluates the 9 Q4W outcomes.

| Limits | $Q_{\min}$, 9 Q2W outcomes | $P$ | $Q_{\min}$, 18 outcomes | $P$ | Q4W outcomes inside | Q4W outcomes compatible | Median width |
|---|---|---|---|---|---|---|---|
| *One shared population ($\Gamma_B=1$)* |  |  |  |  |  |  |  |
| $\Gamma=1.5$ | 16.5 | 0.057 | 70.2 | $4.1\times10^{-8}$ | 1 | 7 | 5.8 |
| $\Gamma=2$ | 13.3 | 0.15 | 59.3 | $2.7\times10^{-6}$ | 1 | 7 | 8.2 |
| $\Gamma=3$ | 10.5 | 0.31 | 50 | $7.7\times10^{-5}$ | 3 | 9 | 10.9 |
| $\Gamma=4$ | 9.2 | 0.42 | 45.7 | $3.3\times10^{-4}$ | 4 | 9 | 12.7 |
| $\Gamma=6$ | 8.1 | 0.53 | 41.6 | 0.0013 | 5 | 9 | 15.3 |
| $\Gamma=10$ | 7.3 | 0.61 | 38.2 | 0.0036 | – | – | – |
| $\Gamma=30$ | 6.4 | 0.7 | 34 | 0.013 | – | – | – |
| *Separate populations ($\Gamma_0=1$)* |  |  |  |  |  |  |  |
| $\Gamma=1.5$ | 8.2 | 0.51 | 26.5 | 0.088 | 3 | 8 | 13.9 |
| $\Gamma=2$ | 5.8 | 0.76 | 18 | 0.46 | 6 | 9 | 15.7 |
| $\Gamma=3$ | 3.7 | 0.93 | 11.7 | 0.86 | 8 | 9 | 22.3 |
| $\Gamma=4$ | 2.5 | 0.98 | 8.8 | 0.96 | 8 | 9 | 25.6 |
| $\Gamma=6$ | 1.4 | $>0.99$ | 6 | $>0.99$ | 9 | 9 | 29.4 |
| *Two-level model* |  |  |  |  |  |  |  |
| $\Gamma_0=1.25$, $\Gamma_B=1.5$ | 6.2 | 0.72 | 21 | 0.28 | 5 | 9 | 15.3 |
| $\Gamma_0=1.5$, $\Gamma_B=1.25$ | 6.2 | 0.72 | 26.1 | 0.098 | 4 | 9 | 13.9 |
| $\Gamma_0=1.5$, $\Gamma_B=1.5$ | 5.1 | 0.82 | 18.4 | 0.43 | 7 | 9 | 17.4 |
| $\Gamma_0=1.5$, $\Gamma_B=2$ | 3.7 | 0.93 | 12.2 | 0.84 | 8 | 9 | 22.3 |
| $\Gamma_0=2$, $\Gamma_B=1.25$ | 4.5 | 0.87 | 22.4 | 0.21 | 6 | 9 | 18 |
| $\Gamma_0=2$, $\Gamma_B=1.5$ | 3.7 | 0.93 | 15.3 | 0.64 | 8 | 9 | 22.1 |
| $\Gamma_0=2$, $\Gamma_B=2$ | 2.5 | 0.98 | 9.6 | 0.94 | 8 | 9 | 25.6 |
| $\Gamma_0=2$, $\Gamma_B=3$ | 1.4 | $>0.99$ | 6 | $>0.99$ | – | – | – |
| $\Gamma_0=3$, $\Gamma_B=1.25$ | 2.8 | 0.97 | 18.7 | 0.41 | 8 | 9 | 21.9 |
| $\Gamma_0=3$, $\Gamma_B=1.5$ | 2.2 | 0.99 | 12.2 | 0.84 | 9 | 9 | 26.2 |
| $\Gamma_0=3$, $\Gamma_B=2$ | 1.4 | $>0.99$ | 7 | 0.99 | 9 | 9 | 29.4 |
| $\Gamma_0=3$, $\Gamma_B=3$ | 0.6 | $>0.99$ | 4.2 | $>0.99$ | – | – | – |

The $P$ values are against $\chi^2_9$ and $\chi^2_{18}$, whose 95% quantiles are 16.9 and 28.9. The reference population gives 30.3 and 101.9. Compatible counts include the outcomes inside. Dashes mark settings without a held-out comparison. Widths are in percentage points. Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

::: {.tbl id="E-twolevel-calib" widths="1.1,0.7,1,0.85,0.6,0.75,0.55,0.95"}
**Table {{tab:E-twolevel-calib}}. Pairs of limits needed by the five past problems in the two-level model.** Each past problem in turn is a new trial without data. Its bounds are fitted to the pre-dose outcomes of the other 21 of the 22 populations without NIPPON. The 30 pairs of the grid are scanned downward in the order of the selection rule, starting at $(5,3)$.

| Past problem | Calibration summaries | First pair with an outcome outside | Outcome outside the bounds | Observed estimate | End of the bounds | Distance (points) | $\Gamma^*_k$ |
|---|---|---|---|---|---|---|---|
| DFI11565 | 27 | $(1,1.25)$ | 300 mg Q4W | −47.7 | Upper, −51.2 | 3.5 | $(1.25,1.25)$ |
| CL-1003 | 28 | $(1,2)$ | 200 mg Q4W | −31.5 | Upper, −31.9 | 0.4 | $(1.25,2)$ |
| CHOICE I, statin stratum | 30 | $(5,1)$ | 300 mg Q4W | −58 | Lower, −56.1 | 1.9 | $(1,1.25)$ |
| CHOICE I, no-statin stratum | 30 | $(1.25,1.25)$ | 300 mg Q4W | −60 | Lower, −59 | 1 | $(1.5,1.25)$ |
| CHOICE II | 30 | $(5,1)$ | 150 mg Q4W, trough | −44.8 | Lower, −42.6 | 2.2 | $(1,1.25)$ |
| Calibrated pair $(\hat\Gamma_0,\hat\Gamma_B)$ | – | – | – | – | – | – | $(1.25,2)$ |

The pair $\Gamma^*_k$ is the one next above the first pair with an outcome outside, in the order of the selection rule, which sorts the pairs by $\Gamma_B$ and then by $\Gamma_0$. At $\Gamma^*_k$ and at every pair above it, all outcomes of the problem lie inside their bounds. The calibrated pair $(\hat\Gamma_0,\hat\Gamma_B)$ is the largest $\Gamma^*_k$ in this order. Values are percent changes in LDL-C from baseline. Outcomes are troughs at week 12. LDL-C, low-density lipoprotein cholesterol; Q4W, every 4 weeks.
:::

::: {.tbl id="E-newtrial" widths="2.15,1.45,1.45,1.45"}
**Table {{tab:E-newtrial}}. Bounds for NIPPON and MSC14864 treated as new trials without data.** The two-level model at seven pairs of limits is compared with one shared population.

|  | NIPPON, 150 mg Q4W, trough | NIPPON, 150 mg Q4W, mean of weeks 10 and 12 | MSC14864, 300 mg Q4W, trough |
|---|---|---|---|
| Observed estimate (95% CI) | −43.8 (−48.1 to −39.5) | −54.2 (−57.9 to −50.5) | −58.6 (−64.7 to −52.5) |
| Published population model | −40.5 | −48.4 | −56.8 |
| *Two-level model* |  |  |  |
| $\Gamma_0=1.25$, $\Gamma_B=2$, calibrated pair | −58.6 to −22 (36.7), inside | −61.8 to −34.5 (27.3), inside | −74.1 to −38 (36.1), inside |
| $\Gamma_0=1.25$, $\Gamma_B=1.5$, selection rule on all 23 populations | −51.8 to −26.3 (25.5), inside | −56.7 to −37.9 (18.8), inside | −67.3 to −42.9 (24.3), inside |
| $\Gamma_0=5$, $\Gamma_B=1.25$, selection rule without NIPPON | −51.9 to −25.3 (26.6), inside | −58.5 to −37 (21.5), inside | – |
| $\Gamma_0=1.5$, $\Gamma_B=1.5$ | −52.8 to −23.4 (29.4), inside | −57.7 to −35.7 (22), inside | −68 to −39.7 (28.3), inside |
| $\Gamma_0=2$, $\Gamma_B=1.5$ | −53.6 to −19.7 (33.9), inside | −58.7 to −32.8 (25.9), inside | −68.8 to −35.8 (33), inside |
| $\Gamma_0=1.5$, $\Gamma_B=2$ | −59.1 to −19.6 (39.5), inside | −62.9 to −32.6 (30.3), inside | −75 to −35.2 (39.9), inside |
| $\Gamma_0=2$, $\Gamma_B=2$ | −60.3 to −16.5 (43.8), inside | −64.5 to −29.9 (34.6), inside | −76.7 to −31.1 (45.5), inside |
| *One shared population* |  |  |  |
| $\Gamma=3$ | −43.2 to −38.2 (5), compatible | −50.1 to −46.8 (3.3), incompatible | −56.9 to −53.5 (3.4), compatible |

Values are percent changes in LDL-C from baseline, with widths in parentheses. The calibrated pair is that of Table {{tab:E-twolevel-calib}}. The selection rule takes the smallest $\Gamma_B$, then the smallest $\Gamma_0$, at which $Q_{\min}$ lies below the 95% quantile of $\chi^2$ for the Q2W outcomes of the populations used. Leaving NIPPON out of the selection applies to NIPPON only. MSC14864 has no Q2W outcome to leave out. The dash marks this cell. Troughs are measured before the dose at week 12. NIPPON is modeled without a statin and MSC14864 with a statin. CI, confidence interval; LDL-C, low-density lipoprotein cholesterol; Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

::: {.tbl id="E-loto-new" widths="1.45,1.05,0.8,0.8,0.8,0.8,0.8"}
**Table {{tab:E-loto-new}}. Leave-one-trial-out bounds with the held-out trial treated as a new trial.** Each of the five past problems in turn is a new trial without data. The bounds are fitted to the pre-dose outcomes of the other trials among the seven populations.

| Held-out outcome | Observed estimate (95% CI) | $\Gamma_0=2$, $\Gamma_B=1.25$ | $\Gamma_0=3$, $\Gamma_B=1.25$ | $\Gamma_0=2$, $\Gamma_B=1.5$ | $\Gamma_0=3$, $\Gamma_B=1.5$ | One shared population, $\Gamma=3$ |
|---|---|---|---|---|---|---|
| DFI11565, 200 mg Q4W | −43.2 (−49.7 to −36.7) | −56.2 to −31.1, inside | −56.5 to −28.8, inside | −64.9 to −25.9, inside | −66.4 to −21.6, inside | −46 to −40.4, inside |
| DFI11565, 300 mg Q4W | −47.7 (−54 to −41.4) | −67.7 to −42.9, inside | −68.9 to −41.2, inside | −74.5 to −35.3, inside | −76.4 to −31.3, inside | −58.7 to −54.6, incompatible |
| CL-1003, 150 mg Q4W | −28.9 (−38.9 to −18.9) | −52.2 to −25.1, inside | −52.6 to −22.8, inside | −59 to −20.6, inside | −59.6 to −17.5, inside | −40.1 to −32.6, compatible |
| CL-1003, 200 mg Q4W | −31.5 (−41.1 to −21.9) | −59.2 to −32, compatible | −59.5 to −30, inside | −65.5 to −26, inside | −66.1 to −23, inside | −47.2 to −41.2, incompatible |
| CL-1003, 300 mg Q4W | −42.5 (−52.5 to −32.5) | −69.4 to −43.7, compatible | −70.2 to −42.4, inside | −74.5 to −35.8, inside | −75.6 to −33.2, inside | −59 to −55, incompatible |
| CHOICE I, statin stratum, 300 mg Q4W | −58 (−60.7 to −55.3) | −66.5 to −42.2, inside | −67.2 to −40.6, inside | −74.1 to −35.2, inside | −75.5 to −31.5, inside | −57.4 to −52.3, compatible |
| CHOICE I, no-statin stratum, 300 mg Q4W | −60 (−62.7 to −57.3) | −63.8 to −40.3, inside | −65.2 to −39, inside | −67.8 to −35, inside | −69.3 to −31.9, inside | −57.8 to −49.9, compatible |
| CHOICE II, 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | −46.4 to −24.3, inside | −46.3 to −22.6, inside | −53.9 to −19.6, inside | −54.3 to −16.4, inside | −39 to −32.8, incompatible |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | −58.4 to −41.8, inside | −59.2 to −41.1, inside | −62.9 to −36.6, inside | −64 to −35, inside | −53.2 to −49.4, compatible |
| *Summary over the 9 held-out outcomes* |  |  |  |  |  |  |
| Outcomes inside | – | 7 | 9 | 9 | 9 | 1 |
| Outcomes compatible | – | 9 | 9 | 9 | 9 | 5 |
| Median width | – | 24.8 | 27.7 | 38.6 | 42.4 | 5.6 |
| Held-out trials with $Q_{\min}$ above the 95% quantile | – | 0 of 5 | 0 of 5 | 0 of 5 | 0 of 5 | 5 of 5 |

The two-level columns give $\Gamma_0$ and $\Gamma_B$. The fits use 12 to 15 calibration summaries. The quantile refers to $\chi^2$ with that many degrees of freedom. Compatible counts include the outcomes inside. Outcomes are troughs at week 12 unless stated. CI, confidence interval.
:::

::: {.tbl id="E-loto-sel" widths="1.45,1.05,1,1,1,1"}
**Table {{tab:E-loto-sel}}. Leave-one-trial-out bounds at the pair chosen by the selection rule and at the calibrated pair.** Each of the five past problems in turn is a new trial without data. In the first two columns of bounds, the calibration data are the pre-dose outcomes of the other trials among the seven populations, as in Table {{tab:E-loto-new}}. In the last two, they are the pre-dose outcomes of the other 21 of the 22 populations without NIPPON, as in Table {{tab:E-twolevel-calib}}.

| Held-out outcome | Observed estimate (95% CI) | Seven populations, $\Gamma_0=1.25$, $\Gamma_B=1.5$ | Seven populations, pair chosen again | 22 populations, $\Gamma_0=1.25$, $\Gamma_B=1.5$ | 22 populations, $\Gamma_0=1.25$, $\Gamma_B=2$ |
|---|---|---|---|---|---|
| DFI11565, 200 mg Q4W | −43.2 (−49.7 to −36.7) | −62.5 to −33, inside | −57.1 to −26.4, inside | −60.2 to −33, inside | −67.5 to −28.4, inside |
| DFI11565, 300 mg Q4W | −47.7 (−54 to −41.4) | −71 to −42.9, inside | −70.2 to −39.5, inside | −68.1 to −42.9, inside | −74.3 to −38, inside |
| CL-1003, 150 mg Q4W | −28.9 (−38.9 to −18.9) | −56.5 to −26.9, inside | −56.5 to −26.9, inside | −53.4 to −26.9, inside | −61.1 to −22.8, inside |
| CL-1003, 200 mg Q4W | −31.5 (−41.1 to −21.9) | −63.3 to −33, compatible | −63.3 to −33, compatible | −59.9 to −33, compatible | −67.5 to −28.4, inside |
| CL-1003, 300 mg Q4W | −42.5 (−52.5 to −32.5) | −71 to −42.9, compatible | −71 to −42.9, compatible | −68 to −42.9, compatible | −74.3 to −38, inside |
| CHOICE I, statin stratum, 300 mg Q4W | −58 (−60.7 to −55.3) | −71 to −42.9, inside | −71 to −42.9, inside | −67.3 to −42.9, inside | −74.3 to −38, inside |
| CHOICE I, no-statin stratum, 300 mg Q4W | −60 (−62.7 to −57.3) | −64.3 to −41.6, inside | −64.3 to −41.6, inside | −62.9 to −41.6, inside | −66.9 to −37.4, inside |
| CHOICE II, 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | −53.4 to −26.3, inside | −53.4 to −26.3, inside | −51.7 to −26.3, inside | −58.6 to −22, inside |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | −60.7 to −41, inside | −60.7 to −41, inside | −58.8 to −41, inside | −63.3 to −37.9, inside |
| *Summary over the 9 held-out outcomes* |  |  |  |  |  |
| Outcomes inside | – | 7 | 7 | 7 | 9 |
| Outcomes compatible | – | 9 | 9 | 9 | 9 |
| Median width | – | 28.1 | 28.1 | 25.1 | 36.3 |
| Held-out trials with $Q_{\min}$ above the 95% quantile | – | 0 of 5 | 0 of 5 | 0 of 5 | 0 of 5 |

Choosing the pair again applies the selection rule to the Q2W outcomes of the other 22 of the 23 populations. It gave $(5,1.25)$ when DFI11565 was held out and $(1.25,1.5)$ in the other four checks. Compatible counts include the outcomes inside. Widths are in percentage points. Outcomes are troughs at week 12 unless stated. CI, confidence interval; Q2W, every 2 weeks.
:::

::: {.tbl id="E-borrow" widths="2.9,0.8,0.9,0.8,1.1"}
**Table {{tab:E-borrow}}. Leave-one-trial-out bounds when the held-out trial's own Q2W arms are used.** Each past problem in turn is held out. The bounds are fitted to its own Q2W arms and to the pre-dose outcomes of the other trials among the seven populations.

| Setting | Outcomes inside | Outcomes compatible | Median width | Held-out trials with $Q_{\min}$ above the 95% quantile |
|---|---|---|---|---|
| Separate populations, $\Gamma=2$ | 6 | 9 | 15.7 | 0 of 5 |
| Separate populations, $\Gamma=3$ | 8 | 9 | 22.3 | 0 of 5 |
| One shared population, $\Gamma=3$ | 1 | 5 | 5.2 | 5 of 5 |
| One shared population, $\Gamma=5$ | 1 | 6 | 6.2 | 5 of 5 |
| Two-level model, $\Gamma_0=2$, $\Gamma_B=1.25$ | 3 | 9 | 14.4 | 0 of 5 |
| Two-level model, $\Gamma_0=3$, $\Gamma_B=1.25$ | 3 | 9 | 15.5 | 0 of 5 |
| Two-level model, $\Gamma_0=2$, $\Gamma_B=1.5$ | 6 | 9 | 19.5 | 0 of 5 |
| Two-level model, $\Gamma_0=3$, $\Gamma_B=1.5$ | 8 | 9 | 20.8 | 0 of 5 |

Counts are out of the 9 held-out Q4W outcomes. Compatible counts include the outcomes inside. The fits use 14 to 16 calibration summaries. Widths are in percentage points. Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

::: {.tbl id="E-borrow-one" widths="1.6,1.1,0.95,0.95,0.95,0.95"}
**Table {{tab:E-borrow-one}}. Leave-one-trial-out bounds with the trial's own Q2W arms, one-level settings.** Bounds for each held-out outcome under the four one-level settings of Table {{tab:E-borrow}}.

| Held-out outcome | Observed estimate (95% CI) | Separate, $\Gamma=2$ | Separate, $\Gamma=3$ | Shared, $\Gamma=3$ | Shared, $\Gamma=5$ |
|---|---|---|---|---|---|
| DFI11565, 200 mg Q4W | −43.2 (−49.7 to −36.7) | −50.3 to −37.6, inside | −51.2 to −35.9, inside | −45.6 to −40.4, inside | −45.2 to −39, inside |
| DFI11565, 300 mg Q4W | −47.7 (−54 to −41.4) | −61.9 to −49.6, compatible | −63.5 to −48.4, compatible | −58.9 to −54.9, incompatible | −59.2 to −55, incompatible |
| CL-1003, 150 mg Q4W | −28.9 (−38.9 to −18.9) | −57.6 to −25.9, inside | −63.5 to −22, inside | −40.1 to −32.6, compatible | −39.9 to −30.9, compatible |
| CL-1003, 200 mg Q4W | −31.5 (−41.1 to −21.9) | −64.3 to −31.9, compatible | −69.8 to −27.7, inside | −47.2 to −41.2, incompatible | −47.1 to −40.3, compatible |
| CL-1003, 300 mg Q4W | −42.5 (−52.5 to −32.5) | −71.9 to −42.3, inside | −76 to −38.3, inside | −59 to −55, incompatible | −59.2 to −55, incompatible |
| CHOICE I, statin stratum, 300 mg Q4W | −58 (−60.7 to −55.3) | −56.6 to −41.8, compatible | −58.5 to −36.2, inside | −57.1 to −52.2, compatible | −57.1 to −51.3, compatible |
| CHOICE I, no-statin stratum, 300 mg Q4W | −60 (−62.7 to −57.3) | −62.6 to −46.9, inside | −63.9 to −46.1, inside | −57.9 to −50.3, compatible | −59.2 to −49.5, compatible |
| CHOICE II, 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | −51.2 to −29.2, inside | −53.8 to −26.8, inside | −38.7 to −32.7, incompatible | −38.6 to −31.1, incompatible |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | −55.4 to −45.7, inside | −56.2 to −44.9, inside | −52.8 to −49.3, compatible | −53.6 to −49.1, compatible |

Separate, separate populations for each trial; shared, one population shared by all trials. The bounds for separate populations come from the solver of the two-level model (Section B.6). They differ from those of Table {{tab:E-paths}} at the same limit by at most 0.11 points. Outcomes are troughs at week 12 unless stated. CI, confidence interval; Q2W, every 2 weeks.
:::

::: {.tbl id="E-borrow-two" widths="1.6,1.1,0.95,0.95,0.95,0.95"}
**Table {{tab:E-borrow-two}}. Leave-one-trial-out bounds with the trial's own Q2W arms, two-level model.** Bounds for each held-out outcome under the four pairs of limits of Table {{tab:E-borrow}}.

| Held-out outcome | Observed estimate (95% CI) | $\Gamma_0=2$, $\Gamma_B=1.25$ | $\Gamma_0=3$, $\Gamma_B=1.25$ | $\Gamma_0=2$, $\Gamma_B=1.5$ | $\Gamma_0=3$, $\Gamma_B=1.5$ |
|---|---|---|---|---|---|
| DFI11565, 200 mg Q4W | −43.2 (−49.7 to −36.7) | −50.8 to −38.4, inside | −51.5 to −38, inside | −51.2 to −36.5, inside | −52.2 to −35.6, inside |
| DFI11565, 300 mg Q4W | −47.7 (−54 to −41.4) | −62.9 to −51.8, compatible | −64.3 to −52.5, compatible | −63.5 to −50, compatible | −65 to −50.1, compatible |
| CL-1003, 150 mg Q4W | −28.9 (−38.9 to −18.9) | −51.3 to −26.6, inside | −51.2 to −24.7, inside | −56.9 to −23.6, inside | −56.8 to −21.8, inside |
| CL-1003, 200 mg Q4W | −31.5 (−41.1 to −21.9) | −57.9 to −33.7, compatible | −57.7 to −32.2, compatible | −62.4 to −30, inside | −62.2 to −28.5, inside |
| CL-1003, 300 mg Q4W | −42.5 (−52.5 to −32.5) | −67.9 to −45.9, compatible | −68.1 to −45.2, compatible | −71 to −41.8, inside | −71.1 to −40.8, inside |
| CHOICE I, statin stratum, 300 mg Q4W | −58 (−60.7 to −55.3) | −55.6 to −42.4, compatible | −56.6 to −41.2, compatible | −57.1 to −37.5, compatible | −58.2 to −36.4, inside |
| CHOICE I, no-statin stratum, 300 mg Q4W | −60 (−62.7 to −57.3) | −61.9 to −47.5, inside | −62.8 to −47, inside | −63.1 to −46.5, inside | −63.8 to −45.9, inside |
| CHOICE II, 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | −43 to −28.6, compatible | −42.7 to −27.2, compatible | −46.7 to −27.1, inside | −46.4 to −25.6, inside |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | −54.2 to −46.1, compatible | −54.6 to −46.1, compatible | −54.9 to −45.4, compatible | −55.3 to −45.3, inside |

Outcomes are troughs at week 12 unless stated. CI, confidence interval; Q2W, every 2 weeks.
:::

One shared population could not fit the 18 outcomes of the seven populations even at $\Gamma=30$ ($Q_{\min}=34$, $P=0.013$). On the 25 Q2W outcomes, the two-level model was rejected at every $\Gamma_0$ up to 5 when $\Gamma_B=1$ ($P<10^{-53}$) or $\Gamma_B=1.25$ ($P\le0.043$). The selection rule of Section B.6 gives $(\Gamma_0,\Gamma_B)=(1.25,1.5)$ ($Q_{\min}=27.6$, $P=0.33$). Separate populations, with $\Gamma_0=1$, fit from $\Gamma_B=2$ ($Q_{\min}=18.6$, $P=0.82$). The data used to select the pair included the Q2W arm of NIPPON. Without NIPPON, the rule chose $(5,1.25)$. The calibrated pair is $(\hat\Gamma_0,\hat\Gamma_B)=(1.25,2)$ (Table {{tab:E-twolevel-calib}}). It rests on one problem. At $(1,2)$, the pair below it in the order of the selection rule, the 200 mg Q4W outcome of CL-1003 lay 0.4 points above the upper end of its bounds. The other four problems needed pairs no larger than $(1.5,1.25)$. At the calibrated pair, the new-trial bounds were 27.3 to 36.7 points wide and contained all three observed estimates. Each end lay within 0.2 points of the bounds for a population with limit $\Gamma_0\Gamma_B=2.5$ and no calibration data, the outer bounds given by Proposition 4(b). At the pair chosen by the selection rule, the bounds were 18.8 to 25.5 points wide and also contained all three estimates. At $(5,1.25)$, the bounds for NIPPON contained both of its estimates. One shared population at $\Gamma=3$ gave bounds 3.3 to 5 points wide that contained none of them. With the held-out trial treated as a new trial, the two-level model contained 7 of the 9 outcomes at $(\Gamma_0,\Gamma_B)=(2,1.25)$ and 7 at the selected pair $(1.25,1.5)$, with median widths of 24.8 and 28.1 points. It contained all 9 at $(3,1.25)$, $(2,1.5)$ and $(3,1.5)$, with median widths of 27.7, 38.6 and 42.4 points. Choosing the pair again without the held-out trial gave $(5,1.25)$ when DFI11565 was held out and $(1.25,1.5)$ otherwise. The bounds then contained 7 of 9 with a median width of 28.1 points. One shared population at $\Gamma=3$ contained 1 of 9. With the other 21 of the 22 populations as calibration data, the bounds contained 7 of 9 at $(1.25,1.5)$ with a median width of 25.1 points. They contained all 9 at the calibrated pair, as the calibration requires, with a median width of 36.3 points. With the trial's own Q2W arms, the two-level model at $(3,1.5)$ contained 8 of 9 with a median width of 20.8 points, against 22.3 points for separate populations at $\Gamma=3$, which also contained 8 of 9.

The guarantee of Proposition 3 for the calibrated pair assumes that the five past problems and the new trial are exchangeable. Here this holds only approximately. The two CHOICE I strata come from one trial. Each past problem was calibrated on 21 populations. NIPPON used 22 and MSC14864 used 23. With $K=5$, the guarantee is $5/6$. The calibrated pair rests on the 0.4-point miss of one CL-1003 outcome at $(1,2)$. It also depends on the grid and on the order of the selection rule, along which the bounds are not nested (Section B.6).

## E.7 Design rule

The design rule of Section 2.4 ranks candidate studies by the worst-case width of the bounds for a target over three worlds, the single calibrated population and the two extreme populations (Section B.7). Table {{tab:E-replay}} replays it on arms that were run. In CL-1003, the Q4W arms were added one at a time to the 150 mg Q2W arm, first 150 mg and then 200 mg, and also with the 200 mg arm first. In DFI11565, the 200 mg Q4W arm was added to the three Q2W arms. The target is the 300 mg Q4W arm of the same trial at $\Gamma=3$ and 5. Table {{tab:E-design}} looks forward from the 150 mg Q2W arm and from the three Q2W arms of DFI11565 at $\Gamma=5$. The targets are T1, 300 mg Q4W at week 12, and T2, 600 mg Q12W at week 24, both before the dose with a statin. The candidate studies are a 200 mg or a 150 mg Q4W arm measured before the dose at week 12, a 300 mg Q8W arm measured before the dose at week 24 and a single dose of 150 mg with LDL-C measured at weeks 4, 6 and 8, each with 30, 100 or 300 patients. The three measurements of the single-dose study enter as correlated summaries (Section B.7).

::: {.tbl id="E-replay" widths="2.35,1.3,0.75,1.35,0.75"}
**Table {{tab:E-replay}}. Replay of the design rule on arms that were run in CL-1003 and DFI11565.** Q4W arms are added to the calibration data one at a time. The target is the 300 mg Q4W arm of the same trial.

| Calibration arms | Bounds, $\Gamma=3$ | Width, $\Gamma=3$ | Bounds, $\Gamma=5$ | Width, $\Gamma=5$ |
|---|---|---|---|---|
| *CL-1003, target 300 mg Q4W, observed estimate −42.5 (−52.5 to −32.5)* |  |  |  |  |
| 150 mg Q2W | −75.9 to −38.3, inside | 37.6 | −77.5 to −35.4, inside | 42.1 |
| 150 mg Q2W and 150 mg Q4W | −63.4 to −39, inside | 24.4 | −66 to −36.9, inside | 29.2 |
| 150 mg Q2W, 150 mg Q4W and 200 mg Q4W | −56.8 to −38.7, inside | 18.1 | −58.8 to −37, inside | 21.9 |
| 150 mg Q2W and 200 mg Q4W, with the 200 mg arm added first | −57.3 to −38.1, inside | 19.2 | −58.9 to −36.3, inside | 22.6 |
| *DFI11565, target 300 mg Q4W, observed estimate −47.7 (−54 to −41.4)* |  |  |  |  |
| 50, 100 and 150 mg Q2W | −63.5 to −48.4, compatible | 15.1 | −65.4 to −47.3, inside | 18.1 |
| 50, 100 and 150 mg Q2W and 200 mg Q4W | −62 to −50.3, compatible | 11.7 | −63.9 to −49.9, compatible | 14 |

Bounds are percent changes in LDL-C from baseline at week 12 and widths are in percentage points. Inside, observed estimate within the bounds; compatible, observed estimate outside them with its 95% CI intersecting them. CI, confidence interval; LDL-C, low-density lipoprotein cholesterol; Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

::: {.tbl id="E-design" widths="2.3,0.45,0.95,0.85,0.95,1"}
**Table {{tab:E-design}}. Forward ranking of candidate studies by the design rule from DFI11565.** Worst-case width over the three worlds and its narrowing from the current width, for each candidate study and number of patients.

| Candidate study | $n$ | T1, worst-case width | T1, narrowing (%) | T2, worst-case width | T2, narrowing (%) |
|---|---|---|---|---|---|
| *Start from one Q2W arm (150 mg) of DFI11565, current widths 34.6 for T1 and 36.6 for T2* |  |  |  |  |  |
| 200 mg Q4W arm, trough at week 12 | 30 | 20.7 | 40.2 | 28.7 | 21.7 |
|  | 100 | 17.5 | 49.6 | 26.2 | 28.5 |
|  | 300 | 15.7 | 54.5 | 25 | 31.6 |
| 150 mg Q4W arm, trough at week 12 | 30 | 24.5 | 29.3 | 26.4 | 27.8 |
|  | 100 | 22.2 | 35.9 | 23.7 | 35.3 |
|  | 300 | 21 | 39.4 | 22.4 | 38.8 |
| Single dose of 150 mg, weeks 4, 6 and 8 | 30 | 23.6 | 31.9 | 20.6 | 43.6 |
|  | 100 | 21 | 39.5 | 16.9 | 53.7 |
|  | 300 | 19.5 | 43.6 | 15 | 58.9 |
| 300 mg Q8W arm, trough at week 24 | 30 | 29.2 | 15.6 | 17.4 | 52.5 |
|  | 100 | 28.3 | 18.2 | 13.5 | 63.2 |
|  | 300 | 27.9 | 19.5 | 11.4 | 68.8 |
| *Start from three Q2W arms (50, 100 and 150 mg) of DFI11565, current widths 18.1 for T1 and 17.8 for T2* |  |  |  |  |  |
| 200 mg Q4W arm, trough at week 12 | 30 | 13.9 | 23.3 | 18 | −1.4 |
|  | 100 | 12 | 33.8 | 17.7 | 0.5 |
|  | 300 | 10.9 | 39.7 | 17.5 | 1.7 |
| 150 mg Q4W arm, trough at week 12 | 30 | 15.9 | 12 | 18.4 | −3.7 |
|  | 100 | 15 | 17.5 | 17.7 | 0.3 |
|  | 300 | 14.4 | 20.3 | 17.2 | 3.1 |
| Single dose of 150 mg, weeks 4, 6 and 8 | 30 | 15.7 | 13.5 | 15.9 | 10.5 |
|  | 100 | 14.3 | 21 | 13.1 | 26.2 |
|  | 300 | 13.5 | 25.3 | 11.5 | 35.3 |
| 300 mg Q8W arm, trough at week 24 | 30 | 17.1 | 5.7 | 15.6 | 12.2 |
|  | 100 | 16.9 | 6.7 | 11.3 | 36.2 |
|  | 300 | 16.9 | 7 | 8.8 | 50.3 |

T1, 300 mg Q4W at week 12; T2, 600 mg Q12W at week 24, both before the dose with a statin, at $\Gamma=5$. Narrowing is the reduction of the worst-case width as a percentage of the current width. Negative values mean wider bounds. Widths are in percentage points. $n$, number of patients in the candidate study; Q2W, Q4W, Q8W and Q12W, every 2, 4, 8 and 12 weeks.
:::

In CL-1003 at $\Gamma=5$, the width fell from 42.1 to 29.2 and then 21.9 points. Every set of bounds contained the observed −42.5%. With the 200 mg arm added first, the width fell to 22.6 points in one step. In DFI11565 at $\Gamma=5$, the 200 mg Q4W arm narrowed the bounds from 18.1 to 14 points. From the 150 mg Q2W arm, the 200 mg Q4W arm ranked first for T1 and would narrow the current width of 34.6 points by 40.2%, 49.6% and 54.5% with 30, 100 and 300 patients. For T2, with a current width of 36.6 points, the 300 mg Q8W arm would narrow it by 52.5% to 68.8%, the single dose by 43.6% to 58.9% and the Q4W arms by at most 38.8%. From the three Q2W arms, the Q4W arms would change the T2 width by −3.1% to +3.7%. A 30-patient Q4W arm would widen it by 1.4% to 3.7%.

## E.8 Alternative reference models

Section C.2 describes two quantities read from the LDL-C panel of Figure 4 of the original publication. Three alternative reference models replace pharmacodynamic parameters of the published parameter table with values derived from these quantities. Alternative 1 changes three parameters. It sets the turnover rate of LDL-C, kout, to 0.215 per day, the rate fitted to the figure, against the published 0.26. It sets the Hill coefficient $\gamma_{\mathrm{H}}$ to 5.38, the value in the structural model of supplementary Table S1 of the original publication, against the published 11.6. It multiplies the typical IC50 by 0.892. At a baseline PCSK9 of 5 nM, this gives 3.94 nM, the IC50 that Section C.2 pairs with $\gamma_{\mathrm{H}}=5.38$, against the published 4.42 nM. The maximal inhibition Imax keeps its published value. Alternative 2 changes only kout and Alternative 3 only $\gamma_{\mathrm{H}}$ and IC50. All other parameters, the between-patient variability, the covariate effects, the data, the five past problems, the criteria, the grid and the LR form are unchanged. The published table and each alternative were simulated on separate pools of 30,000 virtual patients drawn with seed 1. These pools share the random effects of the pool used in the main analysis and have their own draws of baseline PCSK9. The row for the published table on the regenerated pool therefore differs from the main analysis only in these draws. Table {{tab:E-alt}} gives the fit and the calibrated limits, Table {{tab:E-alt-gstar}} the limit needed by each problem and Table {{tab:E-alt-loto}} the leave-one-trial-out checks.

::: {.tbl id="E-alt" widths="1.95,0.6,0.6,0.65,0.6,0.6,0.75,0.75"}
**Table {{tab:E-alt}}. Alternative reference models for the alirocumab application.** Fit of the reference population to the calibration outcomes, its errors for the held-out outcomes, the calibrated limits and the wrong decisions of the point predictions under each model.

| Reference model | $Q$, 9 Q2W outcomes | RMSE, 9 Q4W outcomes | Mean error, 9 Q4W outcomes | $\hat\Gamma$, compatible | $\hat\Gamma$, inside | Wrong decisions, single | Wrong decisions, published |
|---|---|---|---|---|---|---|---|
| Published table, main pool | 30.3 | 9.7 | −4.5 | 2 | 5 | 4 | 4 |
| Published table, regenerated pool | 30.3 | 9.7 | −4.5 | 2 | 4 | 4 | 4 |
| Alternative 1 ($\gamma_{\mathrm{H}}$, kout and IC50) | 41 | 7.9 | 0.7 | 1.5 | $>20$ | 5 | 6 |
| Alternative 2 (kout) | 35.6 | 10.7 | −5.9 | 2 | 7 | 5 | 6 |
| Alternative 3 ($\gamma_{\mathrm{H}}$ and IC50) | 50.7 | 7.9 | 2.4 | 1.5 | 20 | 4 | 5 |

The statistic $Q$ is the fit of the reference population to the nine Q2W outcomes of the seven populations of Section E.6. The nine Q4W outcomes are those of the five past problems. Errors are the reference-population prediction minus the observed estimate, in percentage points. Wrong decisions are counted over the 18 threshold decisions of the leave-one-trial-out checks for the point predictions of the single calibrated population and of the published population model. A limit of $>20$ means that a problem met the criterion at no grid value. Q2W, every 2 weeks; Q4W, every 4 weeks; RMSE, root mean square error.
:::

::: {.tbl id="E-alt-gstar" widths="1.9,0.92,0.92,0.92,0.92,0.92"}
**Table {{tab:E-alt-gstar}}. Limits needed by the five past problems under each reference model.** Each cell gives $\Gamma^*_k$ under the compatible and the inside criterion.

| Problem | Published table, main pool | Published table, regenerated pool | Alternative 1 | Alternative 2 | Alternative 3 |
|---|---|---|---|---|---|
| DFI11565 | 1.25 / 5 | 1.25 / 4 | 1 / $>20$ | 1.25 / 7 | 1 / 20 |
| CL-1003 | 1.5 / 2.5 | 1.5 / 2.5 | 1.25 / 2 | 1.5 / 3 | 1 / 1.5 |
| CHOICE I, statin stratum | 2 / 3 | 2 / 3 | 1.25 / 2 | 2 / 3 | 1.25 / 2 |
| CHOICE I, no-statin stratum | 1.25 / 1.5 | 1.25 / 1.5 | 1.5 / 2 | 1.25 / 1.5 | 1.5 / 2 |
| CHOICE II | 1.25 / 2 | 1.25 / 2 | 1.5 / 2.5 | 1.25 / 2 | 1.5 / 2.5 |

A value of $>20$ means that the problem met the criterion at no grid value.
:::

::: {.tbl id="E-alt-loto" widths="2.5,1,1,1,1"}
**Table {{tab:E-alt-loto}}. Leave-one-trial-out checks under each reference model.** Held-out outcomes compatible with and inside the bounds, and the threshold decisions of the bounds, at the limits from both criteria.

| Reference model | Outcomes compatible | Outcomes inside | Decisions settled | Wrong decisions |
|---|---|---|---|---|
| *Leave-one-trial-out at the compatible-criterion limit* |  |  |  |  |
| Published table, main pool | 8 | 6 | 5 | 0 |
| Published table, regenerated pool | 8 | 6 | 5 | 0 |
| Alternative 1 ($\gamma_{\mathrm{H}}$, kout and IC50) | 9 | 3 | 9 | 1 |
| Alternative 2 (kout) | 8 | 5 | 6 | 1 |
| Alternative 3 ($\gamma_{\mathrm{H}}$ and IC50) | 9 | 4 | 9 | 1 |
| *Leave-one-trial-out at the inside-criterion limit* |  |  |  |  |
| Published table, main pool | 9 | 8 | 3 | 0 |
| Published table, regenerated pool | 9 | 8 | 3 | 0 |
| Alternative 1 ($\gamma_{\mathrm{H}}$, kout and IC50) | 9 | 8 | 4 | 1 |
| Alternative 2 (kout) | 9 | 8 | 3 | 0 |
| Alternative 3 ($\gamma_{\mathrm{H}}$ and IC50) | 9 | 8 | 4 | 1 |

Counts are out of 9 held-out outcomes and 18 decisions. Compatible counts include the outcomes inside. When a limit exceeds the grid maximum, the bounds are computed at $\Gamma=20$. The point predictions do not depend on the limit and are counted in Table {{tab:E-alt}}.
:::

The alternatives fit the nine Q2W outcomes of the seven populations with $Q$ of 35.6 to 50.7, against 30.3 for the published table. On the regenerated pool, the published table gave an inside-criterion $\hat\Gamma$ of 4 against 5 in the main analysis. The difference comes from 300 mg Q4W in DFI11565. At $\Gamma=4$, the upper end of its bounds was −47.78% in the main pool and −47.67% on the regenerated pool. The observed −47.7% lies between them, outside the bounds in the main pool and inside on the regenerated pool, within 0.1 points of either end. On all 100,000 patients of the main pool, the upper end at $\Gamma=4$ was −47.8%, 0.1 points below the observed estimate. Under both criteria, the limits needed by the five problems were the same as on its first 30,000 patients, with $\hat\Gamma$ of 5 and 2. The 12 held-out outcomes of Section E.3 were again 11 inside the bounds and 1 compatible with them. Each end of their bounds moved by at most 0.26 points. Their mean width was 29.5 points against 29.4. Under the alternatives, the compatible criterion gave $\hat\Gamma$ of 1.5 or 2 and the inside criterion 7, 20 or a value above the grid maximum. At the inside-criterion limit, the leave-one-trial-out bounds were compatible with 9 of 9 held-out outcomes and contained 8 under every model. Under Alternatives 1, 2 and 3, the bounds made 1, 0 and 1 wrong decisions at that limit and 1 each at the compatible-criterion limit. The point predictions made 4 to 6 wrong decisions.

## E.9 Structural parameter changes

Each of 16 structural parameters of the published table was changed in turn by a factor of 0.8 or 1.2. Bioavailability F and maximal inhibition Imax were changed by 0.3 in either direction on the logit scale. For each change, the same pool of 20,000 virtual patients was simulated again. The three alternative reference models of Section E.8 were simulated on the same pool. The bounds were fitted to the five Q2W arms of the phase 2 trials at the calibrated limit $\hat\Gamma=5$ and at $\Gamma=3$ under the LR form with $z=1.96$. The targets are 300 mg Q4W at week 12 and 600 mg Q12W at week 24, both before the dose with a statin. Table {{tab:E-struct}} gives $Q$ of the reference population and $Q_{\min}$ at $\hat\Gamma=5$ over the five arms, with the predictions and bounds for 300 mg Q4W. Table {{tab:E-struct-600}} gives the same predictions and bounds for 600 mg Q12W. The 95% quantile of $\chi^2_5$ is 11.1.

::: {.tbl id="E-struct" widths="1.55,1,0.75,0.7,0.75,0.75,1"}
**Table {{tab:E-struct}}. Changes in structural parameters and the bounds for 300 mg Q4W.** For each change and each alternative reference model, the fit of the reference population, $Q_{\min}$ at $\hat\Gamma=5$, and the predictions and bounds for 300 mg Q4W at week 12.

| Parameter | Change | $Q$, reference population | $Q_{\min}$, $\hat\Gamma=5$ | Reference population | Single calibrated population | Bounds, $\hat\Gamma=5$ |
|---|---|---|---|---|---|---|
| Published table | None | 16.1 | 3.2 | −56.9 | −54.2 | −65.2 to −46.2 |
| CL | ×0.8 | 16.3 | 3.1 | −57.8 | −55 | −66 to −47 |
| CL | ×1.2 | 16 | 3.2 | −55.9 | −53.4 | −64.4 to −45.3 |
| kclear | ×0.8 | 16 | 3.1 | −57.1 | −54.3 | −65.2 to −46.1 |
| kclear | ×1.2 | 16.2 | 3.2 | −56.6 | −54.1 | −65.2 to −46.1 |
| kdeg | ×0.8 | 23.9 | 3.5 | −61.1 | −54.8 | −65.1 to −47.1 |
| kdeg | ×1.2 | 16.8 | 3 | −52.9 | −53.7 | −65 to −45.7 |
| Intercompartmental clearance | ×0.8 | 16.1 | 3.2 | −57.1 | −54.7 | −65.7 to −46.8 |
| Intercompartmental clearance | ×1.2 | 16.2 | 3.2 | −56.6 | −53.7 | −64.7 to −45.5 |
| Vc | ×0.8 | 22.2 | 3.3 | −60.7 | −54.9 | −65 to −47.2 |
| Vc | ×1.2 | 16.5 | 3.1 | −53.3 | −53.7 | −65.1 to −45.5 |
| ka | ×0.8 | 18.2 | 3.3 | −57.9 | −53.5 | −64.1 to −45.3 |
| ka | ×1.2 | 15.2 | 2.9 | −56.2 | −54.8 | −65.9 to −47.1 |
| F | Logit −0.3 (0.613) | 16 | 3.1 | −54.5 | −53.8 | −64.9 to −45.8 |
| F | Logit +0.3 (0.742) | 17.9 | 3.2 | −58.7 | −54.6 | −65.4 to −46.6 |
| kD | ×0.8 | 15.9 | 3.1 | −56.3 | −54.1 | −65.4 to −46.1 |
| kD | ×1.2 | 16.3 | 3.2 | −57.3 | −54.3 | −65 to −46.2 |
| kon | ×0.8 | 16.1 | 3.2 | −56.9 | −54.2 | −65.2 to −46.2 |
| kon | ×1.2 | 16.1 | 3.2 | −56.9 | −54.2 | −65.2 to −46.2 |
| Vp | ×0.8 | 16.1 | 3.2 | −55.8 | −53 | −64.3 to −44.6 |
| Vp | ×1.2 | 16.1 | 3.1 | −57.7 | −55.2 | −66 to −47.4 |
| kout | ×0.8 | 18.2 | 3.9 | −58.4 | −54.5 | −64.6 to −47.5 |
| kout | ×1.2 | 14.8 | 2.6 | −55.5 | −54.1 | −65.9 to −45.2 |
| Imax | Logit −0.3 (0.679) | 29.8 | 2.9 | −50.8 | −55.5 | −65.6 to −47.5 |
| Imax | Logit +0.3 (0.794) | 31.2 | 3.9 | −62.8 | −53.4 | −64.3 to −46.2 |
| IC50 | ×0.8 | 60.4 | 1.6 | −69.3 | −59.9 | −67.4 to −46.1 |
| IC50 | ×1.2 | 429.2 | 41.7 | −27.6 | −56 | −52.2 to −47.9 |
| $\gamma_{\mathrm{H}}$ | ×0.8 | 23.1 | 3.1 | −52.3 | −55.4 | −65.8 to −47.6 |
| $\gamma_{\mathrm{H}}$ | ×1.2 | 22.4 | 3.3 | −60.4 | −53.5 | −64.6 to −45.5 |
| Statin factor on Vc | ×0.8 | 22.2 | 3.3 | −60.7 | −54.9 | −65 to −47.2 |
| Statin factor on Vc | ×1.2 | 16.5 | 3.1 | −53.3 | −53.7 | −65.1 to −45.5 |
| Statin increment of Imax | ×0.8 | 18.7 | 3 | −54 | −54.7 | −65.5 to −46.6 |
| Statin increment of Imax | ×1.2 | 20.4 | 3.5 | −59.9 | −53.7 | −64.7 to −46 |
| *Alternative reference models of Section E.8* |  |  |  |  |  |  |
| Alternative 1 | $\gamma_{\mathrm{H}}$, kout and IC50 | 24.8 | 2.5 | −51.6 | −57.9 | −67.5 to −50.8 |
| Alternative 2 | kout | 17.9 | 3.8 | −58.2 | −54.5 | −64.7 to −47.3 |
| Alternative 3 | $\gamma_{\mathrm{H}}$ and IC50 | 29.3 | 2.2 | −50 | −57.2 | −68 to −50.3 |

The statistic $Q$ is summed over the five Q2W calibration arms. Predictions and bounds are percent changes in LDL-C from baseline before the dose with a statin. CL, linear clearance; kclear, elimination rate of the drug–PCSK9 complex; kdeg, degradation rate of PCSK9; Vc and Vp, central and peripheral volumes; ka, absorption rate; F, bioavailability; kD, dissociation constant; kon, association rate constant; kout, turnover rate of LDL-C; Imax, maximal inhibition; IC50, free PCSK9 concentration of half-maximal inhibition; $\gamma_{\mathrm{H}}$, Hill coefficient. Logit changes give the new value in parentheses. LDL-C, low-density lipoprotein cholesterol; PCSK9, proprotein convertase subtilisin/kexin type 9; Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

::: {.tbl id="E-struct-600" widths="2,1.2,1,1,1.3"}
**Table {{tab:E-struct-600}}. Changes in structural parameters and the bounds for 600 mg Q12W.** Predictions and bounds for 600 mg Q12W at week 24 under the same changes and alternative reference models.

| Parameter | Change | Reference population | Single calibrated population | Bounds, $\hat\Gamma=5$ |
|---|---|---|---|---|
| Published table | None | −12.8 | −8.8 | −20.9 to −1.6 |
| CL | ×0.8 | −14.8 | −9.7 | −22.2 to −1.9 |
| CL | ×1.2 | −11.3 | −8.1 | −19.6 to −1.4 |
| kclear | ×0.8 | −13.4 | −9.2 | −21.3 to −1.9 |
| kclear | ×1.2 | −12.4 | −8.5 | −20.6 to −1.4 |
| kdeg | ×0.8 | −16.6 | −8.2 | −20.5 to −1.6 |
| kdeg | ×1.2 | −10.4 | −9.2 | −20.6 to −1.7 |
| Intercompartmental clearance | ×0.8 | −13.4 | −9.3 | −21.4 to −1.9 |
| Intercompartmental clearance | ×1.2 | −12.4 | −8.5 | −20.6 to −1.4 |
| Vc | ×0.8 | −15.2 | −8.1 | −20.3 to −1.6 |
| Vc | ×1.2 | −11 | −9.3 | −21.1 to −1.7 |
| ka | ×0.8 | −13.3 | −8.2 | −20.8 to −1.5 |
| ka | ×1.2 | −12.5 | −9.4 | −21.1 to −1.7 |
| F | Logit −0.3 (0.613) | −11.5 | −9 | −20.9 to −1.6 |
| F | Logit +0.3 (0.742) | −14 | −8.6 | −20.8 to −1.6 |
| kD | ×0.8 | −12.3 | −8.7 | −20.8 to −1.5 |
| kD | ×1.2 | −13.3 | −8.9 | −21 to −1.7 |
| kon | ×0.8 | −12.8 | −8.8 | −20.9 to −1.6 |
| kon | ×1.2 | −12.8 | −8.8 | −20.9 to −1.6 |
| Vp | ×0.8 | −11.5 | −8 | −19.9 to −1.3 |
| Vp | ×1.2 | −14.3 | −9.7 | −21.9 to −2 |
| kout | ×0.8 | −15.8 | −10.3 | −22.9 to −2.6 |
| kout | ×1.2 | −10.8 | −8.1 | −20.1 to −1.1 |
| Imax | Logit −0.3 (0.679) | −9.5 | −8.8 | −19.5 to −1.5 |
| Imax | Logit +0.3 (0.794) | −17.5 | −8.9 | −21.6 to −2 |
| IC50 | ×0.8 | −23.5 | −16 | −36.7 to −2.9 |
| IC50 | ×1.2 | −3.6 | −7 | −9.6 to −4.9 |
| $\gamma_{\mathrm{H}}$ | ×0.8 | −10.2 | −9.1 | −19.9 to −1.7 |
| $\gamma_{\mathrm{H}}$ | ×1.2 | −15.3 | −8.7 | −21.4 to −1.7 |
| Statin factor on Vc | ×0.8 | −15.2 | −8.1 | −20.3 to −1.6 |
| Statin factor on Vc | ×1.2 | −11 | −9.3 | −21.1 to −1.7 |
| Statin increment of Imax | ×0.8 | −11.1 | −8.8 | −20.3 to −1.5 |
| Statin increment of Imax | ×1.2 | −15 | −8.7 | −21.3 to −1.8 |
| *Alternative reference models of Section E.8* |  |  |  |  |
| Alternative 1 | $\gamma_{\mathrm{H}}$, kout and IC50 | −10.7 | −12.9 | −23.9 to −2.4 |
| Alternative 2 | kout | −15.3 | −10 | −22.5 to −2.4 |
| Alternative 3 | $\gamma_{\mathrm{H}}$ and IC50 | −8.7 | −10.9 | −21.7 to −1.7 |

Values are percent changes in LDL-C from baseline before the dose with a statin. Parameters are defined in Table {{tab:E-struct}}. LDL-C, low-density lipoprotein cholesterol; Q12W, every 12 weeks.
:::

At $\hat\Gamma=5$, one change, a 20% increase in IC50, gave $Q_{\min}=41.7$. Every other change gave at most 4. Without that change, the ends of the bounds for 300 mg Q4W moved by at most 2.2 points from those under the published table. The prediction of the reference population moved by as much as 12.5 points and that of the single calibrated population by as much as 5.7 points. Including that change, the three values are 13, 29.2 and 5.7 points. Under every change and every alternative model, the upper end for 300 mg Q4W was −44.6% or lower. For 600 mg Q12W without the incompatible change, the ends moved by as much as 15.8 points and the two predictions by as much as 10.7 and 7.2 points. The largest move came from a 20% decrease in IC50. It lowered the lower end from −20.9% to −36.7%, with $Q_{\min}=1.6$ against 3.2 under the published table. Every other change moved the ends for 600 mg Q12W by at most 2 points. The three alternative reference models gave $Q_{\min}$ of 2.2 to 3.8. They moved the ends of the bounds by at most 4.7 points for 300 mg Q4W and 3 points for 600 mg Q12W, against as much as 6.8 and 4.1 points for the prediction of the reference population. At $\Gamma=3$, the incompatible change gave $Q_{\min}=89.9$. The other changes moved the ends by at most 1.6 points for 300 mg Q4W and 11.2 points for 600 mg Q12W. Changes in kon left every value unchanged to the precision shown. Because every arm and target has a statin, changing the statin factor on Vc gave the same values as changing Vc.

## E.10 Placebo correction and dispersion of LDL-C change

The reference model describes the effect of the drug and contains no placebo response. The placebo arms of DFI11565 and CL-1003 changed LDL-C by −5.1% and −10.7% at week 12. In the first analysis, every arm of the five past problems was replaced by its difference from the placebo arm of the same trial, or of the same stratum in CHOICE I, with SE equal to the square root of the sum of the two squared SEs. Arms that share a placebo arm have correlated differences with covariance equal to the squared SE of the placebo arm. The fit constraint uses this covariance. The calibration within each problem, the LR form, the pool and the grid are those of Section E.1 (Table {{tab:E-placebo}} and Table {{tab:E-placebo-gstar}}). The second analysis adds the dispersion of each arm (Table {{tab:E-dispersion-arms}}). For an arm with mean $m$, SE $s_e$, SD $s$ and $n$ patients, the weighted second moment of the virtual population must lie between $m^2+s^2-\sigma_{\max}^2-1.96\,\mathrm{SE}_2$ and $m^2+s^2+1.96\,\mathrm{SE}_2$, where $\mathrm{SE}_2=\{(s^2\sqrt{2/(n-1)})^2+(2|m|s_e)^2\}^{1/2}$ and $\sigma_{\max}$ bounds the SD of measurement and within-patient variability. We used $\sigma_{\max}=0$ and $\sigma_{\max}=10$ percentage points. The value 10 is of the order of the residual error model of the original publication. The value 0 attributes all observed dispersion to differences between patients. These constraints are linear in the weights. The bounds use the box form on the five Q2W arms of the phase 2 trials at $\Gamma=2$ and 3 with the pool of 30,000 virtual patients (Table {{tab:E-dispersion}}).

::: {.tbl id="E-placebo" widths="1.65,1.25,1.2,1.2,1.2"}
**Table {{tab:E-placebo}}. Held-out Q4W outcomes of the five past problems with and without placebo correction.** Bounds calibrated within each problem at three limits.

| Held-out outcome | Observed estimate (95% CI) | Bounds, $\Gamma=2$ | Bounds, $\Gamma=3$ | Bounds, $\Gamma=5$ |
|---|---|---|---|---|
| *Uncorrected* |  |  |  |  |
| DFI11565, 200 mg Q4W | −43.2 (−49.7 to −36.7) | −50.3 to −37.6, inside | −51.2 to −35.9, inside | −52.5 to −34.2, inside |
| DFI11565, 300 mg Q4W | −47.7 (−54 to −41.4) | −61.9 to −49.6, compatible | −63.5 to −48.4, compatible | −65.4 to −47.3, inside |
| CL-1003, 150 mg Q4W | −28.9 (−38.9 to −18.9) | −57.6 to −25.9, inside | −63.5 to −22, inside | −69.3 to −19.2, inside |
| CL-1003, 200 mg Q4W | −31.5 (−41.1 to −21.9) | −64.3 to −31.9, compatible | −69.8 to −27.7, inside | −74.5 to −24.8, inside |
| CL-1003, 300 mg Q4W | −42.5 (−52.5 to −32.5) | −71.9 to −42.4, inside | −75.9 to −38.3, inside | −77.5 to −35.4, inside |
| CHOICE I, statin stratum, 300 mg Q4W | −58 (−60.7 to −55.3) | −56.6 to −41.8, compatible | −58.5 to −36.2, inside | −60.7 to −33, inside |
| CHOICE I, no-statin stratum, 300 mg Q4W | −60 (−62.7 to −57.3) | −62.6 to −46.9, inside | −63.9 to −46.1, inside | −65.6 to −44.4, inside |
| CHOICE II, 150 mg Q4W, trough | −44.8 (−49.3 to −40.3) | −51.2 to −29.2, inside | −53.8 to −26.9, inside | −54.6 to −24.6, inside |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −55 (−58.7 to −51.3) | −55.4 to −45.7, inside | −56.2 to −44.9, inside | −57 to −44.2, inside |
| *Corrected for placebo* |  |  |  |  |
| DFI11565, 200 mg Q4W | −38.1 (−47 to −29.2) | −47.5 to −32.1, inside | −48.3 to −29.2, inside | −49.4 to −27.7, inside |
| DFI11565, 300 mg Q4W | −42.6 (−51.3 to −33.9) | −59.6 to −43.1, compatible | −61.2 to −40.8, inside | −63.1 to −39.6, inside |
| CL-1003, 150 mg Q4W | −18.2 (−32.2 to −4.2) | −56.7 to −25.9, compatible | −61.9 to −20.6, compatible | −66.8 to −15.6, inside |
| CL-1003, 200 mg Q4W | −20.8 (−34.5 to −7.1) | −63.3 to −31.9, compatible | −67.6 to −25.9, compatible | −70.4 to −20.1, inside |
| CL-1003, 300 mg Q4W | −31.8 (−45.8 to −17.8) | −69.6 to −41.8, compatible | −70.9 to −35.2, compatible | −70.9 to −28.3, inside |
| CHOICE I, statin stratum, 300 mg Q4W | −59.4 (−64 to −54.8) | −59.4 to −41.8, inside | −61.2 to −36.3, inside | −63.4 to −33.2, inside |
| CHOICE I, no-statin stratum, 300 mg Q4W | −59.5 (−64.3 to −54.7) | −63.3 to −45.2, inside | −64.6 to −44.3, inside | −66.3 to −42.6, inside |
| CHOICE II, 150 mg Q4W, trough | −48.4 (−54.8 to −42) | −55.6 to −30.4, inside | −59.1 to −28, inside | −60.5 to −25.7, inside |
| CHOICE II, 150 mg Q4W, mean of weeks 9 to 12 | −58.6 (−63.9 to −53.3) | −60 to −46.8, inside | −61.1 to −46, inside | −62 to −45.3, inside |

Corrected values are differences from the placebo arm of the same trial or stratum, in percentage points. Inside, observed estimate within the bounds; compatible, observed estimate outside them with its 95% CI intersecting them; incompatible, no intersection. CI, confidence interval; Q4W, every 4 weeks.
:::

::: {.tbl id="E-placebo-gstar" widths="2.5,1,1,1,1"}
**Table {{tab:E-placebo-gstar}}. Limits needed by the five past problems with and without placebo correction.** $\Gamma^*_k$ under both criteria.

| Problem | Uncorrected, compatible | Uncorrected, inside | Corrected, compatible | Corrected, inside |
|---|---|---|---|---|
| DFI11565 | 1.25 | 5 | 1.25 | 2.5 |
| CL-1003 | 1.5 | 2.5 | 2 | 5 |
| CHOICE I, statin stratum | 2 | 3 | 1 | 2 |
| CHOICE I, no-statin stratum | 1.25 | 1.5 | 1.25 | 1.5 |
| CHOICE II | 1.25 | 2 | 1.25 | 2 |
| Calibrated limit $\hat\Gamma$ | 2 | 5 | 2 | 5 |

A problem meets a criterion at a grid value only if all its outcomes do.
:::

::: {.tbl id="E-dispersion-arms" widths="2.4,0.6,1.1,1.2,1.2"}
**Table {{tab:E-dispersion-arms}}. Dispersion of the five Q2W calibration arms.** Observed standard deviation of the percent change in LDL-C against that of the reference population.

| Arm | $n$ | Observed mean | Observed SD | Reference-population SD |
|---|---|---|---|---|
| DFI11565, 50 mg Q2W | 30 | −39.6 | 17.5 | 16.4 |
| DFI11565, 100 mg Q2W | 31 | −64.2 | 17.3 | 15.2 |
| DFI11565, 150 mg Q2W | 29 | −72.4 | 17.2 | 14 |
| CL-1003, 150 mg Q2W | 16 | −67.9 | 19.6 | 14 |
| DFI11566, 150 mg Q2W, week 8 | 29 | −66.2 | 18.8 | 14 |

The observed SD is the SE times the square root of $n$. The SD of the reference population excludes measurement and within-patient variability. Values are at week 12 unless stated. LDL-C, low-density lipoprotein cholesterol; $n$, number of patients; Q2W, every 2 weeks; SD, standard deviation; SE, standard error.
:::

::: {.tbl id="E-dispersion" widths="2.6,1,1.45,1.45"}
**Table {{tab:E-dispersion}}. Bounds with and without a constraint on the dispersion of LDL-C change.** Box-form bounds fitted to the five Q2W arms of the phase 2 trials, with widths in parentheses.

| Target | Published population model | Bounds, $\Gamma=2$ | Bounds, $\Gamma=3$ |
|---|---|---|---|
| *Means only* |  |  |  |
| Mean change, 300 mg Q4W (%) | −56.8 | −58.2 to −49.5 (8.7) | −61.1 to −47 (14.1) |
| Patients with a reduction of at least 50%, 300 mg Q4W (%) | 66.8 | 42.2 to 81.3 (39.1) | 29.8 to 92.5 (62.7) |
| Mean change, 600 mg Q12W (%) | −12.7 | −15.2 to −3.8 (11.4) | −18.9 to −2.4 (16.5) |
| *Means and dispersion, $\sigma_{\max}=10$* |  |  |  |
| Mean change, 300 mg Q4W (%) | −56.8 | −58.2 to −49.5 (8.7) | −61.1 to −47 (14.1) |
| Patients with a reduction of at least 50%, 300 mg Q4W (%) | 66.8 | 42.2 to 81.3 (39.1) | 29.8 to 92.5 (62.7) |
| Mean change, 600 mg Q12W (%) | −12.7 | −15.2 to −3.9 (11.3) | −18.6 to −2.5 (16.1) |
| *Means and dispersion, $\sigma_{\max}=0$* |  |  |  |
| Mean change, 300 mg Q4W (%) | −56.8 | −58.2 to −50 (8.2) | −61.1 to −47.5 (13.6) |
| Patients with a reduction of at least 50%, 300 mg Q4W (%) | 66.8 | 42.8 to 80.7 (37.9) | 31.2 to 92.1 (60.9) |
| Mean change, 600 mg Q12W (%) | −12.7 | −14.8 to −4.2 (10.7) | −18.1 to −2.7 (15.5) |

The parameter $\sigma_{\max}$ is the assumed upper limit of the SD of measurement and within-patient variability, in percentage points. Targets are at week 12 for 300 mg Q4W and week 24 for 600 mg Q12W, before the dose with a statin. LDL-C, low-density lipoprotein cholesterol; Q2W, Q4W and Q12W, every 2, 4 and 12 weeks; SD, standard deviation.
:::

After the correction, $\hat\Gamma$ was 2 under the compatible criterion and 5 under the inside criterion, the same as without it. At $\Gamma=3$, the bounds contained 6 of 9 corrected outcomes and 8 of 9 uncorrected outcomes. All were compatible in both versions. With $\sigma_{\max}=10$, the dispersion constraint left the bounds for 300 mg Q4W unchanged to the precision shown and moved the ends for 600 mg Q12W by at most 0.3 points. With $\sigma_{\max}=0$, it moved the ends by at most 0.8 points for the two mean changes and 1.5 points for the share of patients with a reduction of at least 50%.

## E.11 Alternative sets of past problems

The limits of the held-out outcomes in Section E.3 depend on which past problems enter the calibration. Table {{tab:E-problemsets}} repeats that comparison with five other sets of past problems, all under the inside criterion. The first merges the two CHOICE I strata into one problem, whose $\Gamma^*_k$ is the larger of the two. The second removes DFI11565 and CL-1003, the two trials used to build the original model, from the past problems. The third makes both changes. The fourth uses only the past problems with the same number of Q2W calibration arms as the held-out problem. Because DFI11565 is the only problem with three arms, its limit still uses all other problems. The fifth adds NIPPON as a sixth problem, modeled without a statin, with $\Gamma^*_k=1.5$ from its two outcomes. In each set, the pair for MSC14864 under the two-level model is calibrated on the same past problems by the rule of Section E.6. The merged CHOICE I problem takes the larger of the pairs of its two strata in the order of that rule. In the two-level calibration, each past problem enters without calibration arms of its own, as MSC14864 does. The fourth set therefore keeps all five past problems for MSC14864. Under the two-level model, NIPPON as a sixth problem has the pair $(1.5,1.25)$, with its bounds fitted as for Table {{tab:E-newtrial}}. Its mean of weeks 10 and 12 lay 0.9 points below the lower end at $(1.25,1.25)$, the next pair down. The pair $(1.5,1.25)$ comes before $(1.25,2)$ in the order of the rule. The fifth set therefore keeps $(1.25,2)$.

::: {.tbl id="E-problemsets" widths="1.45,0.45,0.85,0.55,0.65,0.6,0.6,1.35"}
**Table {{tab:E-problemsets}}. Held-out Q4W outcomes under alternative sets of past problems.** Each row changes the set of past problems from which the limits of the held-out outcomes are calibrated.

| Set of past problems | $K$ | Limits used | Never used: inside | Never used: compatible | Never used: mean width | All 12: inside and compatible | Outcomes outside the bounds (limit, status) |
|---|---|---|---|---|---|---|---|
| Prespecified: five past problems, CHOICE I strata separate | 4 to 5 | 3 to 5 and $(1.25,2)$ | 7 | 7 | 26.9 | 11 and 12 | DFI11565, 300 mg Q4W (3, compatible) |
| CHOICE I strata merged into one problem | 3 to 4 | 3 to 5 and $(1.25,2)$ | 7 | 7 | 26.9 | 11 and 12 | DFI11565, 300 mg Q4W (3, compatible) |
| DFI11565 and CL-1003 removed | 2 to 3 | 2 to 3 and $(1.5,1.25)$ | 6 | 7 | 19 | 10 and 12 | DFI11565, 300 mg Q4W (3, compatible); CHOICE I, statin stratum, 300 mg Q4W (2, compatible) |
| Both changes | 1 to 2 | 2 to 3 and $(1.5,1.25)$ | 6 | 7 | 18.7 | 10 and 12 | DFI11565, 300 mg Q4W (3, compatible); CHOICE I, statin stratum, 300 mg Q4W (2, compatible) |
| Problems with the same number of Q2W arms | 3 to 5 | 2.5 to 3 and $(1.25,2)$ | 6 | 7 | 22.2 | 10 and 12 | DFI11565, 300 mg Q4W (3, compatible); CHOICE I, statin stratum, 300 mg Q4W (2.5, compatible) |
| NIPPON added as a sixth problem | 5 to 6 | 3 to 5 and $(1.25,2)$ | 7 | 7 | 26.9 | 11 and 12 | DFI11565, 300 mg Q4W (3, compatible) |

The column $K$ gives the number of past problems behind a limit. The limits used are the values of $\hat\Gamma$ for the single population, followed by the calibrated pair $(\hat\Gamma_0,\hat\Gamma_B)$ of the two-level model for MSC14864. Each set calibrates this pair on its own past problems by the rule of Section E.6. Never used refers to the 7 outcomes of the four trials never used by the original model. Compatible counts include the outcomes inside. Widths are in percentage points. Q2W, every 2 weeks; Q4W, every 4 weeks.
:::

Under the prespecified set and the two sets that merge the CHOICE I strata or add NIPPON, the bounds contained 7 of 7 never-used outcomes with a mean width of 26.9 points. Without DFI11565 and CL-1003 among the past problems, with both changes and with problems matched by the number of arms, they contained 6 of 7 with mean widths of 18.7 to 22.2 points. The never-used outcome outside the bounds was the statin stratum of CHOICE I, which was compatible. In the two sets without DFI11565 and CL-1003, the calibrated pair for MSC14864 was $(1.5,1.25)$. In the other four, it was $(1.25,2)$. At $(1.5,1.25)$, the bounds for MSC14864 ran from −63.7% to −45.1%, against −74.1% to −38% at $(1.25,2)$. Both contained its observed value of −58.6%. At $(1.5,1.25)$, the two-level model was incompatible with the 34 pre-dose summaries used for MSC14864 ($Q_{\min}=90.8$ against 48.6, the 95% quantile of $\chi^2_{34}$). At $(1.25,2)$, $Q_{\min}$ was 19.5. Under every set, 300 mg Q4W in DFI11565 lay outside its bounds and was compatible. The bounds were compatible with all 12 outcomes.
