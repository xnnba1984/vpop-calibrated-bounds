# D Numerical checks

This section checks the solvers against general-purpose methods, measures the Monte Carlo error that comes from representing the reference population by a finite pool and reports a re-solution of AD problems with HiGHS.[[huangfu2018]]

## D.1 Solvers

The box-form bounds of the AD application were computed with the interior-point method of Supporting Information B.2. The bounds under the likelihood-ratio (LR) form in the alirocumab application and the simulation study were computed with the dual method of Supporting Information B.3. We checked the interior-point method against HiGHS on random problems and on AD problems. We checked the dual method in the alirocumab model. With one calibration arm, the LR and box forms coincide. There we compared the dual method with the interior-point method. With several arms, we fixed the residuals at the values that the dual solution implies and solved the remaining linear program with HiGHS, which gives an inner value. We also compared the outer value of the dual method with the inner value of the population recovered from it. For the two-level model, we compared the dual method with HiGHS in the same way, with a cutting-plane method and, in its two limiting cases, with one-level calibration. Last, we compared the smallest limit at which the LR fit constraint has a solution under the dual method and under HiGHS. Table {{tab:D-solvers}} lists the checks with the largest absolute difference and, where the logs record it, the time per bound.

::: {.tbl id="D-solvers" widths="1.85,2.35,1.3,1"}
**Table {{tab:D-solvers}}. Checks of the solvers.** Each row compares a solver with an independent computation of the same bounds.

| Check | Problems | Largest absolute difference | Time per bound (s) |
|---|---|---|---|
| Interior point against HiGHS, random problems, box form | 12 problems with 2,000 or 4,000 weights and 20 or 60 constraints, one-sided limits 1.3, 3, 20 and none, two-sided limits 1.5 and 4 | $8\times10^{-9}$ | – |
| Interior point against HiGHS, AD model, box form | 11 bounds on 30,000 patients at $\Gamma=1.25$, 1.5 and 2 (Table {{tab:D-highs}}) | $1.6\times10^{-5}$ points | – |
| Run time of the interior-point method, AD model, box form | 252 linear and 98 ratio bounds on 100,000 patients (Table {{tab:E-ad-headline}}) | – | Linear 3.6 (2.6 to 33.4), ratio 10.2 (7.3 to 128.2) |
| LR dual against interior point, one calibration arm | 18 bounds on 100,000 patients, one-sided and two-sided limits | $1.2\times10^{-5}$ points | 0 to 0.4 |
| LR dual against the inner value from HiGHS with the residuals fixed, three arms | 36 bounds on 3,000 patients | 0.022 points, with the inner value inside the dual bounds every time | – |
| Outer value of the LR dual against the inner value of the population recovered from it | 3 targets at $\Gamma=1.5$, 2, 3 and 5, both ends, 100,000 patients, 5 calibration arms | $6.2\times10^{-4}$ points | 0.35 to 0.65 for both ends |
| Two-level LR dual against the inner value from HiGHS with the residuals fixed | 24 bounds on 1,500 patients, 3 trials | 0.022 points, with the inner value inside the dual bounds every time, no HiGHS solution for 10 bounds | 0.03 to 0.05 |
| Two-level LR dual against a cutting-plane method | 32 bounds on 600 patients, 3 trials | $1.1\times10^{-3}$ points between the dual value and the inner value of the cutting plane, with the inner value inside the dual bounds every time, largest cutting-plane outer minus inner value $8.8\times10^{-4}$ | 0.02 to 0.07 (dual), 0.6 to 2.4 (cutting plane) |
| Two-level LR dual in its two limiting cases | $\Gamma_B$ near 1 against one-level calibration on the pooled trials at $\Gamma=\Gamma_0$, and $\Gamma_0=1$ against one-level calibration on one trial at $\Gamma=\Gamma_B$, 20,000 patients | $1.6\times10^{-5}$ and $1.5\times10^{-7}$ points | – |
| Smallest limit at which the LR fit constraint has a solution, dual method against HiGHS | 2 fit radii, 3,000 patients, 3 arms, HiGHS feasibility 2% above the limit and the dual lower bound on the fit 2% below it | No disagreement | – |

Differences are in percentage points of EASI-75 in the AD model and of LDL-C change in the alirocumab model. The random problems have no units. An inner value is the prediction of a population that meets the fit constraint. For an upper end, an inner value is at most the exact bound and the outer value of the dual method is at least the exact bound. The reverse holds for a lower end. In the row on run time, times are medians with the range in parentheses. Other times are ranges over the bounds.
:::

On 30,000 AD patients, the HiGHS log shows 17 to 2,899 s per bound. These times include the interior-point re-solution where one was run. On 100,000 patients, the interior-point method took a median of 3.6 s for a linear bound and 10.2 s for a ratio bound. In the runs on 100,000 patients behind Tables {{tab:D-mc}}, {{tab:E-ad-headline}}, {{tab:E-ad-twosided}}, {{tab:E-ad-onesided}} and {{tab:E-ad-s8}}, 687 of the 1,218 bounds with a value stopped at the floor of numerical precision and were accepted under the rule of Supporting Information B.2. In the comparison with HiGHS of Supporting Information D.3, 6 of the 11 interior-point values had this status.

## D.2 Monte Carlo error

The pool is a random sample from the published distribution. Bounds computed on it therefore carry Monte Carlo error. For a linear target under the box form, Proposition 2(c) gives the standard error of a bound as the standard deviation over the pool of $\Gamma(h_i-g_i^{\top}\lambda^*-\eta^*)_+$ divided by $\sqrt N$, which the dual solution provides. Table {{tab:D-mc}} summarizes these standard errors for the 18 whole-population EASI-75 targets that were bounded together with the headline quantity on 100,000 patients (Table {{tab:E-ad-headline}}). It also compares the bounds of that run on all 25 targets with those of the same run on the first 30,000 patients. That 30,000-patient run computed the standard errors and tolerances on its own patients. Its differences therefore include the change in tolerances. Every other analysis used the tolerances computed on the 100,000 patients. Table {{tab:D-mc30}} compares the bounds at $\Gamma=2$ on 100,000 patients with 30,000-patient bounds under these fixed tolerances. Bounds on rates among dupilumab nonresponders are ratios and have no dual standard error.

::: {.tbl id="D-mc" widths="0.5,1.5,1.5,1.5,1.5"}
**Table {{tab:D-mc}}. Monte Carlo error of the bounds in the AD model.** Dual standard errors on 100,000 patients and differences between bounds on 30,000 and 100,000 patients, one-sided limit, tolerance set E.

| $\Gamma$ | Standard error, lower end | Standard error, upper end | Difference, whole-population targets | Difference, nonresponder targets |
|---|---|---|---|---|
| 1.1 | 0.05 (0.16) | 0.06 (0.12) | 0.14 (0.35) | 0.36 (0.66) |
| 1.25 | 0.02 (0.17) | 0.06 (0.13) | 0.14 (0.37) | 0.37 (0.76) |
| 1.5 | 0.01 (0.13) | 0.06 (0.16) | 0.14 (0.43) | 0.09 (0.92) |
| 2 | 0.01 (0.03) | 0.08 (0.2) | 0.14 (0.55) | 0.04 (1.26) |
| 3 | 0.01 (0.04) | 0.11 (0.24) | 0.14 (0.78) | 0.08 (1.76) |
| 5 | 0.01 (0.07) | 0.12 (0.34) | 0.13 (1.12) | 0 (2.47) |
| 10 | 0.01 (0.07) | 0.14 (0.47) | 0.12 (1.74) | 0 (4) |

Median (largest) in percentage points of EASI-75, over 18 whole-population targets for the standard errors and over both ends of 18 whole-population and 7 nonresponder targets for the absolute differences. The 30,000-patient run computed its tolerances on its own patients. It returned no value for two lower ends at $\Gamma=1.5$, which are left out.
:::

::: {.tbl id="D-mc30" widths="2.6,1.3,1.3,1.3"}
**Table {{tab:D-mc30}}. Bounds on 100,000 and 30,000 patients at $\Gamma=2$.** One-sided limit, tolerance set E, week-24 EASI-75 rates.

| Target | 100,000 patients | 30,000 patients, fixed tolerances | 30,000 patients, own tolerances |
|---|---|---|---|
| IL-13 and IL-22 blockade, nonresponders | 0 to 43.8 | 0 to 45 | 0 to 45.1 |
| Dupilumab and IL-22 blockade, nonresponders | 0 to 46.8 | 0 to 47.8 | 0 to 47.9 |
| IL-13 and IL-22 blockade, whole population | 64.2 to 80.1 | 64.3 to 80.6 | 64.4 to 80.7 |
| IL-13 and TSLP blockade, whole population | 64.1 to 67.1 | 64.1 to 67.2 | 64.2 to 67.3 |
| IL-13 and OX40L blockade, whole population | 64.2 to 70.4 | 64.3 to 70.9 | 64.4 to 71 |

Percent. Fixed tolerances are those computed on the 100,000 patients. Own tolerances were computed on the 30,000 patients themselves.
:::

At $\Gamma=2$, the dual standard errors of the whole-population bounds had medians of 0.01 and 0.08 points at the lower and upper ends and a maximum of 0.2 points. With fixed tolerances, the upper end of the headline quantity at $\Gamma=2$ was 45% on 30,000 patients and 43.8% on 100,000 patients.

## D.3 Re-solution with HiGHS

We re-solved AD problems on the first 30,000 patients under tolerance set E with HiGHS, called through the linear-programming interface of SciPy, for three targets at $\Gamma=1.25$, 1.5 and 2. The targets are the whole-population week-24 EASI-75 rate under dupilumab and OX40L blockade, the same rate among dupilumab nonresponders and the headline quantity. The two ratio targets used Dinkelbach's method with HiGHS for each linear program. The interior-point method re-solved the same problems for the ratio targets at every limit and for the whole-population target at $\Gamma=1.5$. Table {{tab:D-highs}} also lists the values of the 30,000-patient run of Supporting Information D.2, which computed the standard errors and tolerances on its own patients. For the headline quantity at $\Gamma=2$, HiGHS had not returned a value after more than 30 hours. Table {{tab:D-highs}} therefore omits this limit for the headline quantity.

::: {.tbl id="D-highs" widths="0.45,0.55,1.25,0.95,1.05,1,1.25"}
**Table {{tab:D-highs}}. Re-solution of AD bounds with HiGHS.** Bounds on 30,000 patients under tolerance set E and the one-sided limit, from HiGHS and from the interior-point method.

| $\Gamma$ | End | HiGHS | Interior point, re-solved | Re-solved minus HiGHS | Run of Section D.2 | Run of Section D.2 minus HiGHS |
|---|---|---|---|---|---|---|
| *Dupilumab and OX40L blockade, whole population* | | | | | | |
| 1.25 | Lower | 64.4487 | – | – | 64.5924 | 0.14 |
| 1.25 | Upper | 68.8332 | – | – | 68.9058 | 0.07 |
| 1.5 | Lower | 64.3755 | 64.3755 | $1.7\times10^{-6}$ | no value | – |
| 1.5 | Upper | 69.779 | 69.779 | $-7.2\times10^{-9}$ | 69.8517 | 0.07 |
| 2 | Lower | 64.3717 | – | – | 64.4867 | 0.12 |
| 2 | Upper | 71.6707 | – | – | 71.7433 | 0.07 |
| *Dupilumab and OX40L blockade, dupilumab nonresponders* | | | | | | |
| 1.25 | Lower | 0.2014 | 0.2014 | $3.7\times10^{-6}$ | 0.2832 | 0.08 |
| 1.25 | Upper | 12.1859 | 12.1859 | $-2.1\times10^{-9}$ | 12.2109 | 0.03 |
| 1.5 | Lower | 0.001 | 0.001 | $1.6\times10^{-5}$ | no value | – |
| 1.5 | Upper | 14.6565 | 14.6565 | $-8.9\times10^{-8}$ | 14.6866 | 0.03 |
| 2 | Lower | 0 | 0 | $1.4\times10^{-7}$ | 0 | $3\times10^{-14}$ |
| 2 | Upper | 19.6316 | 19.6316 | $-1.2\times10^{-7}$ | 19.6721 | 0.04 |
| *Headline quantity: IL-13 and IL-22 blockade, dupilumab nonresponders* | | | | | | |
| 1.25 | Lower | numerical difficulties (status 4) | 2.9684 | – | 3.0511 | – |
| 1.25 | Upper | 27.929 | 27.929 | $-7.8\times10^{-9}$ | 27.9863 | 0.06 |
| 1.5 | Lower | 0.1008 | 0.1008 | $4.6\times10^{-7}$ | 0.1664 | 0.07 |
| 1.5 | Upper | 33.5913 | 33.5913 | $-1.1\times10^{-7}$ | 33.6603 | 0.07 |

Bounds are in percent and differences in percentage points. A dash in the interior-point column marks a problem that the interior-point method did not re-solve. A dash in a difference column marks a difference that could not be computed. The entry "no value" marks a problem for which the run of Section D.2 returned no solution. Status 4 of the SciPy interface reports numerical difficulties.
:::

Where both solvers returned a value, in 11 cells, the largest difference between them was $1.6\times10^{-5}$ points. At the lower end of the headline quantity at $\Gamma=1.25$, HiGHS stopped with numerical difficulties and the interior-point method gave 2.9684%. The largest difference between the run of Section D.2 and HiGHS was 0.14 points. It returned no value for two lower ends at $\Gamma=1.5$, where HiGHS gave 64.3755% and 0.001%.
