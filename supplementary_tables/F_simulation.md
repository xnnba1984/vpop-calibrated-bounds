# F Additional simulation results

## F.1 Calibration study

Section 3 describes the calibration study in the alirocumab model, in which each new problem asks whether 300 mg every 4 weeks (Q4W) lowers mean low-density lipoprotein cholesterol (LDL-C) by at least 50%. The reference population was the first 20,000 virtual patients of the pool. Each trial had three arms of 50, 100 and 150 mg every 2 weeks (Q2W) with a statin, measured before the dose at week 12, and one arm of 300 mg Q4W measured in the same way. Each arm drew 30 patients with replacement from the true population of the trial. Its observed estimate was the sample mean, with the standard error from the sample standard deviation. The true mean of the target is its mean under the true population of the trial.

In settings S1 and S2, the true population reweighted the reference population through a score $s_i$ of each virtual patient. The 30% of patients with the highest scores had density ratio $\Gamma_t$ and the others $(1-0.3\Gamma_t)/0.7$, with $\log\Gamma_t$ uniform on $[0,\log 3]$. Let $x_i$ hold the nine random effects and the logarithm of baseline PCSK9 of patient $i$, each standardized to mean 0 and standard deviation 1. In S1, $s_i=u^{\top}x_i$ with $u$ uniform on the unit sphere. In S2, $s_i=\pm(d_i+0.3e_i)$ with a random sign. Here $d_i$ is the sum of the standardized drug clearance, PCSK9 degradation rate and logarithm of baseline PCSK9, scaled to standard deviation 1. The perturbation is $e_i=v^{\top}x_i/\sqrt{10}$, with $v$ drawn from the standard normal distribution for each trial. In S3, the true population was $(1-a_t)$ times the reference population plus $a_t$ times a fixed population, with $a_t$ uniform on $[0,1]$. Among populations within a one-sided limit of 4 whose three Q2W arm means lie within 0.01 standard errors of their reference values, the fixed population has the largest mean of the target, which is the smallest mean reduction in LDL-C. Its true limit is $\Gamma_t=1+3a_t$.

Table {{tab:F-calib}} gives the full results for each setting and method, over 1,200 new problems per setting for the criteria, the error band, the fixed limits and the oracle and over 200 new problems per setting for rules B and C, which were evaluated on the first trial of each replicate. The error band is the point prediction of the single calibrated population (Supporting Information B.4) plus or minus its largest absolute error over the five past problems. The observed estimate is inside when it lies between the bounds. The bounds are compatible with it when they meet its 95% CI. A decision is settled when both ends lie on the same side of −50%, wrong when it is settled on the side opposite to the true mean and undetermined otherwise. The oracle used the true $\Gamma_t$ of the new problem's population, rounded up to the grid 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 7, 10 and 20. When a criterion or rule reached no grid value, the bounds at $\Gamma=20$ were used. This happened in S1 to S3 for the inside criterion in 31, 40 and 75 new problems, rule B in 5, 8 and 7 and rule C in 2, 2 and 4. Table {{tab:F-mcse}} gives the Monte Carlo standard errors. Table {{tab:F-first}} compares rules B and C with the inside criterion and the error band on the same new problems. Table {{tab:F-single}} gives the point predictions of the single calibrated population.

::: {.tbl id="F-calib" widths="1.25,0.7,0.75,0.6,1.05,0.6,0.75,0.8"}
**Table {{tab:F-calib}}. Calibration study, full results.** LR form, one-sided limit, alirocumab model.

| Method | Observed estimate inside (%) | Compatible with the 95% CI (%) | True mean inside (%) | Width, median (IQR) | Wrong decisions (%) | Undetermined decisions (%) | Limit, median (IQR) |
|---|---|---|---|---|---|---|---|
| *S1, random direction* | | | | | | | |
| Inside criterion | 88.7 | 99.7 | 98.2 | 13.1 (10.4 to 16.2) | 0.5 | 45.2 | 1.5 (1.5 to 2.5) |
| Compatible criterion | 40.5 | 92.5 | 50.7 | 5.9 (0 to 9.4) | 2.6 | 1.9 | 1.25 (1 to 1.25) |
| Error band | 83.3 | 99.6 | 96.4 | 11.7 (9.2 to 14.8) | 0.5 | 34.6 | – |
| Fixed $\Gamma=2$ | 93.5 | 99.9 | 99.8 | 15 (14.2 to 15.6) | 0 | 59.4 | 2 |
| Fixed $\Gamma=3$ | 97.7 | 99.9 | 99.8 | 18.2 (17 to 19.1) | 0 | 80.1 | 3 |
| Oracle | 90.2 | 99.9 | 99.6 | 14.7 (11.4 to 16.6) | 0 | 46.5 | 2 (1.5 to 2.5) |
| Rule B | 86 | 100 | 100 | 10.4 (9.5 to 13) | 0 | 27.5 | 1.25 (1.25 to 2) |
| Rule C | 80 | 99.5 | 97.5 | 9.6 (8.7 to 10.5) | 1.5 | 12 | 1.25 (1.25 to 1.25) |
| *S2, common direction* | | | | | | | |
| Inside criterion | 88.7 | 99.7 | 96.7 | 14.2 (11.7 to 16.8) | 1 | 50.7 | 2 (1.5 to 2.5) |
| Compatible criterion | 52.4 | 92.7 | 65.7 | 8.6 (5.3 to 9.8) | 8.1 | 4.5 | 1.25 (1.25 to 1.25) |
| Error band | 83.3 | 99.7 | 92.3 | 14.8 (11.9 to 18.4) | 1.8 | 56.2 | – |
| Fixed $\Gamma=2$ | 91.7 | 100 | 99.8 | 14.9 (14 to 15.6) | 0 | 56.3 | 2 |
| Fixed $\Gamma=3$ | 96.5 | 100 | 100 | 18.1 (16.8 to 19) | 0 | 73.6 | 3 |
| Oracle | 89.8 | 99.8 | 99.8 | 14.6 (11.7 to 16.3) | 0 | 42.3 | 2 (1.5 to 2.5) |
| Rule B | 81.5 | 100 | 94.5 | 10.8 (9.7 to 13) | 1.5 | 30 | 1.5 (1.25 to 2) |
| Rule C | 71 | 99.5 | 88.5 | 9.7 (8.6 to 10.4) | 5.5 | 12 | 1.25 (1.25 to 1.5) |
| *S3, invisible direction* | | | | | | | |
| Inside criterion | 87.6 | 99.5 | 94.6 | 16.8 (14 to 21) | 0 | 67.9 | 2.5 (2 to 5) |
| Compatible criterion | 32.2 | 92.8 | 39.8 | 7.3 (0 to 10.1) | 0 | 5.9 | 1.25 (1 to 1.25) |
| Error band | 83.3 | 99.4 | 94.8 | 16 (12.1 to 20) | 0 | 62.3 | – |
| Fixed $\Gamma=2$ | 84.6 | 99.5 | 96.2 | 15.6 (14.8 to 16.2) | 0 | 63.6 | 2 |
| Fixed $\Gamma=3$ | 91.6 | 99.9 | 99 | 18.8 (17.7 to 19.6) | 0 | 87.3 | 3 |
| Oracle | 89.5 | 99.8 | 99.5 | 17.7 (15.1 to 20.1) | 0 | 71.2 | 3 (2 to 4) |
| Rule B | 71.5 | 100 | 83 | 10.5 (9.8 to 13.2) | 0 | 19 | 1.25 (1.25 to 1.5) |
| Rule C | 62 | 99.5 | 77 | 10.1 (9.4 to 10.7) | 0 | 6.5 | 1.25 (1.25 to 1.25) |

Percentages of new problems. Widths in percentage points of LDL-C change. IQR, interquartile range. The last column gives $\hat\Gamma$ for the two criteria, the fixed limit, the true $\Gamma_t$ rounded up to the grid for the oracle and the chosen limit for rules B and C. A criterion or rule that reached no grid value counts as 20. The error band has no limit.
:::

::: {.tbl id="F-mcse" widths="1.25,0.85,0.85,0.85,0.8,0.85,0.85"}
**Table {{tab:F-mcse}}. Monte Carlo standard errors in the calibration study.** Standard errors of the entries of Table {{tab:F-calib}}.

| Method | Observed estimate inside | Compatible with the 95% CI | True mean inside | Median width | Wrong decisions | Undetermined decisions |
|---|---|---|---|---|---|---|
| *S1, random direction* | | | | | | |
| Inside criterion | 0.56 | 0.17 | 0.36 | 0.36 | 0.2 | 2.31 |
| Compatible criterion | 2.47 | 0.59 | 2.95 | 2.32 | 0.43 | 0.76 |
| Error band | 0 | 0.18 | 0.51 | 0.31 | 0.2 | 2.73 |
| Fixed $\Gamma=2$ | 0.71 | 0.08 | 0.12 | 0.04 | 0 | 1.47 |
| Fixed $\Gamma=3$ | 0.46 | 0.08 | 0.12 | 0.06 | 0 | 1.17 |
| Oracle | 0.85 | 0.08 | 0.18 | 0.15 | 0 | 1.47 |
| Rule B | 2.45 | 0 | 0 | 0.18 | 0 | 3.16 |
| Rule C | 2.83 | 0.5 | 1.1 | 0.09 | 0.86 | 2.3 |
| *S2, common direction* | | | | | | |
| Inside criterion | 0.55 | 0.17 | 0.5 | 0.39 | 0.28 | 2.03 |
| Compatible criterion | 1.87 | 0.59 | 2.14 | 0.12 | 0.77 | 0.96 |
| Error band | 0 | 0.17 | 0.71 | 0.45 | 0.36 | 2.69 |
| Fixed $\Gamma=2$ | 0.88 | 0 | 0.12 | 0.05 | 0 | 1.4 |
| Fixed $\Gamma=3$ | 0.55 | 0 | 0 | 0.06 | 0 | 1.24 |
| Oracle | 0.89 | 0.14 | 0.12 | 0.14 | 0 | 1.37 |
| Rule B | 2.75 | 0 | 1.61 | 0.3 | 0.86 | 3.24 |
| Rule C | 3.21 | 0.5 | 2.26 | 0.06 | 1.61 | 2.3 |
| *S3, invisible direction* | | | | | | |
| Inside criterion | 0.51 | 0.2 | 0.64 | 0.35 | 0 | 2.03 |
| Compatible criterion | 2.21 | 0.58 | 2.56 | 3.14 | 0 | 1.27 |
| Error band | 0 | 0.22 | 0.74 | 0.44 | 0 | 2.87 |
| Fixed $\Gamma=2$ | 1.17 | 0.2 | 0.56 | 0.03 | 0 | 1.32 |
| Fixed $\Gamma=3$ | 0.81 | 0.08 | 0.28 | 0.04 | 0 | 0.86 |
| Oracle | 0.91 | 0.12 | 0.2 | 0.14 | 0 | 1.32 |
| Rule B | 3.19 | 0 | 2.66 | 0.11 | 0 | 2.77 |
| Rule C | 3.43 | 0.5 | 2.98 | 0.07 | 0 | 1.74 |

All standard errors are in percentage points. For the 1,200 new problems per setting, the standard errors of percentages treat the 200 replicates as clusters. Rules B and C have one new problem per replicate and binomial standard errors. Standard errors of median widths come from 2,000 bootstrap resamples of replicates. The error band contains the observed estimate in exactly five of the six new problems of each replicate, which gives a standard error of 0.
:::

::: {.tbl id="F-first" widths="2,1.1,1.1,1.1,1.2"}
**Table {{tab:F-first}}. Rules B and C against the inside criterion and the error band.** First trial of each replicate, 200 new problems per setting.

| Method | True mean inside (%) | Median width | Wrong decisions (%) | Undetermined decisions (%) |
|---|---|---|---|---|
| *S1, random direction* | | | | |
| Inside criterion | 98 | 13 | 0.5 | 48.5 |
| Error band | 96.5 | 11.7 | 0.5 | 35.5 |
| Rule B | 100 | 10.4 | 0 | 27.5 |
| Rule C | 97.5 | 9.6 | 1.5 | 12 |
| *S2, common direction* | | | | |
| Inside criterion | 97.5 | 14.2 | 1 | 51.5 |
| Error band | 93.5 | 15 | 2 | 57.5 |
| Rule B | 94.5 | 10.8 | 1.5 | 30 |
| Rule C | 88.5 | 9.7 | 5.5 | 12 |
| *S3, invisible direction* | | | | |
| Inside criterion | 95.5 | 17.1 | 0 | 66.5 |
| Error band | 92 | 16.2 | 0 | 63 |
| Rule B | 83 | 10.5 | 0 | 19 |
| Rule C | 77 | 10.1 | 0 | 6.5 |

Widths in percentage points of LDL-C change.
:::

::: {.tbl id="F-single" widths="2,1.1,1,1.1,1.3"}
**Table {{tab:F-single}}. Point predictions of the single calibrated population.** Calibration study, 1,200 new problems per setting.

| Setting | Within the 95% CI (%) | Wrong decisions (%) | Mean error (points) | Root mean squared error (points) |
|---|---|---|---|---|
| S1, random direction | 89.2 | 2.4 | −0.3 | 2.1 |
| S2, common direction | 79.2 | 8.7 | −0.5 | 3.6 |
| S3, invisible direction | 84.7 | 0 | −3 | 3.5 |

Errors are the point prediction minus the true mean, in percentage points of LDL-C change. The point prediction is within the 95% CI when it lies within 1.96 standard errors of the observed estimate. The single calibrated population existed in every new problem.
:::

The inside criterion contained the true mean in 98.2%, 96.7% and 94.6% of new problems in S1 to S3, with median $\hat\Gamma$ of 1.5, 2 and 2.5. The median true $\Gamma_t$ was 1.72, 1.75 and 2.52. The error band contained the true mean in 96.4%, 92.3% and 94.8% of new problems, with median widths of 11.7, 14.8 and 16 points. The compatible criterion chose a median $\hat\Gamma$ of 1.25 in every setting. Its bounds met the 95% CI of the observed estimate in 92.5% to 92.8% of new problems and contained the true mean in 50.7%, 65.7% and 39.8%. On the first trial of each replicate, the inside criterion contained the true mean in 98%, 97.5% and 95.5% of new problems, the error band in 96.5%, 93.5% and 92%, rule B in 100%, 94.5% and 83% and rule C in 97.5%, 88.5% and 77%. The point prediction of the single calibrated population had a mean error of −0.3, −0.5 and −3 points.

## F.2 Sampling-error study

Section 3 describes the sampling-error study. Each cell of Tables {{tab:F-inference}} and {{tab:F-inference-width}} has 500 replicates at $\Gamma=2$ on the first 20,000 patients of the alirocumab pool. The calibration data were the means of the three arms of one trial that received 50, 100 and 150 mg every 2 weeks (Q2W) with a statin, measured before the dose at week 12. The least favorable truths LF+ and LF− keep the three Q2W arm means at their reference values and attain the upper or lower bound for the target at $\Gamma=2$. For them, coverage means that the upper end (LF+) or the lower end (LF−) lies on the correct side of the true value. The reference population serves as a third truth, for which coverage means that the bounds contain the true value. Besides the box form with 1.96 standard errors per arm, the LR form with $z=1.96$ and the projection with the 95% quantile of $\chi^2_3$, the tables include the LR form with $z=1.645$, whose nominal level is 95% per end. A replicate with an empty fit region counts as not covered.

::: {.tbl id="F-inference" widths="1.45,0.7,0.75,0.9,0.9,0.9,0.9"}
**Table {{tab:F-inference}}. Coverage in the sampling-error study.** Percentage of 500 replicates in which the relevant end covered the true value, alirocumab model, $\Gamma=2$.

| True population | Patients per arm | True value | Box form | LR form, $z=1.96$ | LR form, $z=1.645$ | Projection |
|---|---|---|---|---|---|---|
| *300 mg Q4W at week 12* | | | | | | |
| LF+ | 30 | −53.4 | 94.4 | 95.8 | 92.6 | 96.8 |
| LF+ | 100 | −53.4 | 98.4 | 97.2 | 93.2 | 99.2 |
| LF− | 30 | −60.4 | 98.2 | 97.8 | 95.6 | 99.4 |
| LF− | 100 | −60.4 | 98.8 | 98.2 | 95.6 | 99.4 |
| Reference population | 30 | −56.9 | 99 | 99.8 | 99.4 | 99.4 |
| Reference population | 100 | −56.9 | 100 | 100 | 99.8 | 100 |
| *600 mg every 12 weeks (Q12W) at week 24* | | | | | | |
| LF+ | 30 | −5.5 | 97.2 | 94.6 | 89.8 | 98.2 |
| LF+ | 100 | −5.5 | 99.4 | 96.8 | 92.2 | 99.6 |
| LF− | 30 | −19.8 | 98.2 | 97.6 | 93 | 98.4 |
| LF− | 100 | −19.8 | 98.4 | 94.4 | 89.4 | 99 |
| Reference population | 30 | −12.7 | 99.6 | 100 | 100 | 99.6 |
| Reference population | 100 | −12.7 | 100 | 100 | 100 | 100 |

True values in percent change in LDL-C. The relevant end is the upper end for LF+, the lower end for LF− and both ends for the reference population. The fit region was empty in at most 2 replicates per cell for the box form and at most 4 for the projection, and never for the LR form.
:::

::: {.tbl id="F-inference-width" widths="1.45,0.65,0.6,0.7,0.7,0.75,0.8,0.85"}
**Table {{tab:F-inference-width}}. Median widths in the sampling-error study.** Median width of the bounds over 500 replicates, alirocumab model, $\Gamma=2$.

| True population | Patients per arm | Box form | LR form, $z=1.96$ | LR form, $z=1.645$ | Projection | LR form narrower than box form (%) | Projection wider than LR form (%) |
|---|---|---|---|---|---|---|---|
| *300 mg Q4W at week 12* | | | | | | | |
| LF+ | 30 | 17.8 | 15.4 | 14.1 | 18.5 | 13.2 | 19.6 |
| LF+ | 100 | 14.4 | 12.7 | 11.9 | 14.6 | 11.7 | 15 |
| LF− | 30 | 16.9 | 14.7 | 13.5 | 17.5 | 13.2 | 18.6 |
| LF− | 100 | 13.7 | 12.2 | 11.6 | 13.9 | 10.8 | 13.8 |
| Reference population | 30 | 17.9 | 15.2 | 14 | 18.2 | 14.8 | 19.1 |
| Reference population | 100 | 14.1 | 12.4 | 11.7 | 14.2 | 11.7 | 14.8 |
| *600 mg every 12 weeks (Q12W) at week 24* | | | | | | | |
| LF+ | 30 | 17.7 | 17.3 | 16.8 | 18.1 | 2.6 | 5.1 |
| LF+ | 100 | 16.8 | 16.5 | 16.1 | 17.2 | 1.9 | 4.3 |
| LF− | 30 | 18.5 | 18.1 | 17.6 | 19 | 2.1 | 4.9 |
| LF− | 100 | 17.5 | 17.1 | 16.6 | 17.9 | 2.6 | 4.8 |
| Reference population | 30 | 18.2 | 17.8 | 17.3 | 18.7 | 2.5 | 5 |
| Reference population | 100 | 17.2 | 16.8 | 16.4 | 17.6 | 2.3 | 4.6 |

Widths in percentage points of LDL-C change. The last two columns give the percent difference in median width between the LR form with $z=1.96$ and the box form and between the projection and the LR form with $z=1.96$.
:::

Across the eight cells with a least favorable truth, the relevant end covered the true value in 94.4% to 98.2% of replicates with the LR form at $z=1.96$, 89.4% to 95.6% at $z=1.645$, 96.8% to 99.6% with the projection and 94.4% to 99.4% with the box form. In the same cells, the median width of the LR bounds for the 300 mg Q4W target was 10.8% to 13.2% smaller than that of the box form. The median width of the projection was 13.8% to 19.6% larger than that of the LR bounds. For the 600 mg Q12W target, the two differences were 1.9% to 2.6% and 4.3% to 5.1%.

## F.3 Further settings of the calibration study

We repeated setting S1 of the calibration study with one change at a time. In the first change, each new problem asked about 600 mg every 12 weeks (Q12W) at week 24, a farther extrapolation than the past problems, which kept 300 mg Q4W at week 12. Each trial drew one more arm of 30 patients for this target. The limit $\hat\Gamma$ and the half-width of the error band still came from the 300 mg Q4W outcomes of the other five trials. In the second change, the true outcomes of all arms came from the alirocumab model with its Hill coefficient of inhibition lowered by 20%, from 11.6 to 9.28. For the reference population, this made the mean reduction in LDL-C smaller by 4.1 to 5.2 points across the four arms. The bounds and the single calibrated population still used the reference model. In the third change, each replicate generated 22 trials, which were split into 7 groups of 3, 3 groups of 6, 2 groups of 11 and 1 group of 21 trials. Each trial of a group in turn served as the new problem, with $K=2$, 5, 10 or 20 past problems. In the fourth change, each arm had 100 patients. The first, second and fourth changes used the 200 replicates of S1 with the same random seeds. The third used 100 replicates.

::: {.tbl id="F-settings" widths="1.6,0.6,0.75,0.75,0.6,0.75,0.75,0.6"}
**Table {{tab:F-settings}}. Calibration study under further settings.** Setting S1 with one change at a time, inside criterion, LR form, alirocumab model.

| Setting | $K$ (guarantee, %) | Bounds: true mean inside (%) | Bounds: observed estimate inside (%) | Bounds: median width | Error band: true mean inside (%) | Error band: observed estimate inside (%) | Error band: median width |
|---|---|---|---|---|---|---|---|
| S1 (Section F.1) | 5 (83.3) | 98.2 | 88.7 | 13.1 | 96.4 | 83.3 | 11.7 |
| New problem 600 mg Q12W at week 24 | 5 (83.3) | 98.2 | 93.7 | 13.5 | 98.5 | 89.4 | 11.7 |
| Hill coefficient 20% lower in the true outcomes | 5 (83.3) | 97.7 | 89.1 | 14.6 | 93.2 | 83.3 | 13.7 |
| 22 trials per replicate, $K=2$ | 2 (66.7) | 96.5 | 80.7 | 10.3 | 87.5 | 66.7 | 8.2 |
| 22 trials per replicate, $K=5$ | 5 (83.3) | 98.4 | 88.6 | 13.9 | 96.7 | 83.3 | 11.9 |
| 22 trials per replicate, $K=10$ | 10 (90.9) | 99.5 | 93.1 | 16.1 | 98.9 | 90.9 | 14.5 |
| 22 trials per replicate, $K=20$ | 20 (95.2) | 99.9 | 96.2 | 18.7 | 99.8 | 95.2 | 17.4 |
| 100 patients per arm | 5 (83.3) | 97.6 | 92.8 | 7.9 | 92.7 | 83.3 | 6.9 |

Percentages of new problems. Widths in percentage points of LDL-C change. The guarantee $K/(K+1)$ for the observed estimate assumes that the new problem and the past problems are exchangeable, which does not hold for the farther new problem. The settings with $K=2$ to 20 have 2,100, 1,800, 2,200 and 2,100 new problems and the others 1,200. Monte Carlo standard errors, which treat replicates as clusters, were at most 1.1 points for the percentages. For the median widths, from 2,000 bootstrap resamples of replicates, they were at most 0.6 points, except 1.4 for the bounds of the farther new problem, whose widths cluster by the grid value of the limit.
:::

With the farther new problem, the limits were those of S1. The bounds contained the true mean in 98.2% of new problems, as in S1. They contained the observed estimate in 93.7%. The error band contained the true mean in 98.5%, with a median width of 11.7 points against 13.5 for the bounds. With the lower Hill coefficient in the true outcomes, the median $\hat\Gamma$ rose from 1.5 to 2. The bounds contained the true mean in 97.7% of new problems and the error band in 93.2%, with median widths of 14.6 and 13.7 points. With 100 patients per arm, the bounds contained the true mean in 97.6% of new problems and the error band in 92.7%, with median widths of 7.9 and 6.9 points. With $K=2$, 5, 10 and 20, the bounds contained the observed estimate in 80.7%, 88.6%, 93.1% and 96.2% of new problems, above the guarantee in each case. They contained the true mean in 96.5%, 98.4%, 99.5% and 99.9%, with median widths of 10.3, 13.9, 16.1 and 18.7 points and median $\hat\Gamma$ of 1.25, 2, 2.5 and 4. The error band contained the true mean in 87.5%, 96.7%, 98.9% and 99.8%. When a single past problem reaches no grid value, the new problem falls back to the bounds at $\Gamma=20$. The number of new problems with this fallback therefore grew with $K$, from 28 of 2,100 with $K=2$ to 261 of 2,100 with $K=20$. With 100 patients per arm, no new problem needed it.
