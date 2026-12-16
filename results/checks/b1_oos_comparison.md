# B1 fair out-of-sample comparison

Script: `code/checks/b1_oos_comparison.py` (reads existing results only; no solver is rerun).
Comparator: point prediction ± the largest absolute error over earlier problems (split conformal interval); like the bounds it is calibrated on other trials, gives the same K/(K+1) guarantee, and may leave a decision open.
Γ̂ for the bounds follows the main rule (point estimate inside). Threshold calls: a call is settled only when the whole interval is past the threshold; the actual outcome is judged by the observed point estimate, so items near the threshold are unstable.

## 1. Findings (4 trials not used by the original model, 7 Q4W outcomes)

- Coverage: bounds 7/7; single population ± largest past error 7/7; parameter-table prediction ± largest past error 7/7.
- Width: the comparator interval is 33.2 percentage points for all 7 items (largest past error 16.6, from CL-1003 200mg_Q4W_statin). Bound widths 27.8, 21.2, 30.0, 12.8, 38.3, 22.2, 28.3, mean 25.8; 6 of 7 are narrower than the comparator (only the NIPPON trough is wider).
- 14 threshold calls (whether a 40% or 50% reduction is reached): bounds settle 3, wrong 0; single population ± error settles 1, wrong 0; parameter table ± error settles 2, wrong 0. Point predictions without error: single population wrong 0, parameter table wrong 1 (NIPPON mean of weeks 10 and 12, 50%).

## 2. All 12 outcomes (6 trials, each calibrated on the other trials)

- Coverage: bounds 11/12 point estimate inside, 12/12 compatible; single population ± error 9/12 inside, 12/12 compatible; parameter table ± error 9/12 inside, 12/12 compatible.
- Mean width: bounds 29.4; single population ± error 28.5; parameter table ± error 29.5.
- 24 threshold calls: bounds settle 4, wrong 0; single population ± error settles 4, wrong 1; parameter table ± error settles 4, wrong 0. Point predictions without error: single population wrong 4, parameter table wrong 5.
- The difference is concentrated in CL-1003: when it is held out, the largest error on the other trials is only 7.2 (single population) or 9.1 (parameter table) percentage points, and the comparator intervals miss all 3 items; the bounds have only one calibration arm, are 42 to 50 percentage points wide, and contain all 3. The one item the bounds miss is DFI11565 300 mg (observed −47.7, upper end −48.4, within sampling error).

## 3. Results by item

| Trial | Outcome | Observed (SE) | Γ̂ rule | Bounds | Single population ± error | Parameter table ± error | Bound width / comparator width |
|---|---|---|---|---|---|---|---|
| DFI11565 (used by the original model) | 200mg_Q4W_statin trough | -43.2 (3.3) | leave-one-trial-out Γ̂ = 3 | -51.2 to -35.9, inside | -59.8 to -26.6, inside | -64.7 to -31.5, inside | 15.2 / 33.2 |
| DFI11565 (used by the original model) | 300mg_Q4W_statin trough | -47.7 (3.2) | leave-one-trial-out Γ̂ = 3 | -63.5 to -48.4, compatible | -70.8 to -37.6, inside | -73.4 to -40.2, inside | 15.1 / 33.2 |
| CL-1003 (used by the original model) | 150mg_Q4W_statin trough | -28.9 (5.1) | leave-one-trial-out Γ̂ = 5 | -69.3 to -19.2, inside | -48.9 to -34.5, compatible | -50.9 to -32.6, compatible | 50.2 / 14.4 |
| CL-1003 (used by the original model) | 200mg_Q4W_statin trough | -31.5 (4.9) | leave-one-trial-out Γ̂ = 5 | -74.5 to -24.8, inside | -55.3 to -40.9, compatible | -57.2 to -39.0, compatible | 49.7 / 14.4 |
| CL-1003 (used by the original model) | 300mg_Q4W_statin trough | -42.5 (5.1) | leave-one-trial-out Γ̂ = 5 | -77.5 to -35.4, inside | -64.0 to -49.6, compatible | -66.0 to -47.7, compatible | 42.1 / 14.4 |
| CHOICE I | 300mg_Q4W_statin trough | -58.0 (1.4) | leave-one-trial-out Γ̂ = 5 | -60.7 to -33.0, inside | -69.0 to -35.8, inside | -73.4 to -40.2, inside | 27.8 / 33.2 |
| CHOICE I | 300mg_Q4W_nostatin trough | -60.0 (1.4) | leave-one-trial-out Γ̂ = 5 | -65.6 to -44.4, inside | -69.4 to -36.2, inside | -69.4 to -36.2, inside | 21.2 / 33.2 |
| CHOICE II | 150mg_Q4W_nostatin trough | -44.8 (2.3) | leave-one-trial-out Γ̂ = 5 | -54.6 to -24.6, inside | -57.1 to -23.9, inside | -57.1 to -23.9, inside | 30.0 / 33.2 |
| CHOICE II | 150mg_Q4W_nostatin avg9to12 | -55.0 (1.9) | leave-one-trial-out Γ̂ = 5 | -57.0 to -44.2, inside | -67.4 to -34.2, inside | -67.4 to -34.2, inside | 12.8 / 33.2 |
| NIPPON | 150mg_Q4W_nostatin trough | -43.8 (2.2) | Γ̂ = 5 set from 5 problems (set before seeing the results) | -65.3 to -27.0, inside | -63.6 to -30.4, inside | -57.1 to -23.9, inside | 38.3 / 33.2 |
| NIPPON | 150mg_Q4W_nostatin avg10_12 | -54.2 (1.9) | Γ̂ = 5 set from 5 problems (set before seeing the results) | -67.0 to -44.8, inside | -72.2 to -39.0, inside | -65.0 to -31.8, inside | 22.2 / 33.2 |
| MSC14864 | 300mg_Q4W_statin trough | -58.6 (3.11) | two-level model Γ0 = ΓB = 1.5 | -68.0 to -39.7, inside | -73.4 to -40.2, inside; no data from this trial; single population = reference population | -73.4 to -40.2, inside | 28.3 / 33.2 |

## 4. Threshold calls by item

| Trial | Outcome | Threshold | Actual | Bounds | Single population ± error | Parameter table ± error | Single-population point | Parameter-table point |
|---|---|---|---|---|---|---|---|---|
| DFI11565 | 200mg_Q4W_statin trough | 40% | reached | undetermined | undetermined | undetermined | reached | reached |
| DFI11565 | 200mg_Q4W_statin trough | 50% | not reached | undetermined | undetermined | undetermined | not reached | not reached |
| DFI11565 | 300mg_Q4W_statin trough | 40% | reached | reached | undetermined | reached | reached | reached |
| DFI11565 | 300mg_Q4W_statin trough | 50% | not reached | undetermined | undetermined | undetermined | reached ✗ | reached ✗ |
| CL-1003 | 150mg_Q4W_statin trough | 40% | not reached | undetermined | undetermined | undetermined | reached ✗ | reached ✗ |
| CL-1003 | 150mg_Q4W_statin trough | 50% | not reached | undetermined | not reached | undetermined | not reached | not reached |
| CL-1003 | 200mg_Q4W_statin trough | 40% | not reached | undetermined | reached ✗ | undetermined | reached ✗ | reached ✗ |
| CL-1003 | 200mg_Q4W_statin trough | 50% | not reached | undetermined | undetermined | undetermined | not reached | not reached |
| CL-1003 | 300mg_Q4W_statin trough | 40% | reached | undetermined | reached | reached | reached | reached |
| CL-1003 | 300mg_Q4W_statin trough | 50% | not reached | undetermined | undetermined | undetermined | reached ✗ | reached ✗ |
| CHOICE I | 300mg_Q4W_statin trough | 40% | reached | undetermined | undetermined | reached | reached | reached |
| CHOICE I | 300mg_Q4W_statin trough | 50% | reached | undetermined | undetermined | undetermined | reached | reached |
| CHOICE I | 300mg_Q4W_nostatin trough | 40% | reached | reached | undetermined | undetermined | reached | reached |
| CHOICE I | 300mg_Q4W_nostatin trough | 50% | reached | undetermined | undetermined | undetermined | reached | reached |
| CHOICE II | 150mg_Q4W_nostatin trough | 40% | reached | undetermined | undetermined | undetermined | reached | reached |
| CHOICE II | 150mg_Q4W_nostatin trough | 50% | not reached | undetermined | undetermined | undetermined | not reached | not reached |
| CHOICE II | 150mg_Q4W_nostatin avg9to12 | 40% | reached | reached | undetermined | undetermined | reached | reached |
| CHOICE II | 150mg_Q4W_nostatin avg9to12 | 50% | reached | undetermined | undetermined | undetermined | reached | reached |
| NIPPON | 150mg_Q4W_nostatin trough | 40% | reached | undetermined | undetermined | undetermined | reached | reached |
| NIPPON | 150mg_Q4W_nostatin trough | 50% | not reached | undetermined | undetermined | undetermined | not reached | not reached |
| NIPPON | 150mg_Q4W_nostatin avg10_12 | 40% | reached | reached | undetermined | undetermined | reached | reached |
| NIPPON | 150mg_Q4W_nostatin avg10_12 | 50% | reached | undetermined | undetermined | undetermined | reached | not reached ✗ |
| MSC14864 | 300mg_Q4W_statin trough | 40% | reached | undetermined | reached | reached | reached | reached |
| MSC14864 | 300mg_Q4W_statin trough | 50% | reached | undetermined | undetermined | undetermined | reached | reached |

## 5. Interpretation

- In the fair comparison, with error bands set from other trials by the same method, the single calibrated population also covers 7/7, but 6 of the 7 bands are wider than the bounds; of the 14 threshold calls the bounds settle 3 and the single population with an error band settles 1, with no errors. Under the same guarantee, the bounds are narrower.
- Over all 12 items (including the two trials used by the original model), the fixed-width error band misses all 3 CL-1003 items while the bounds cover them, because the width of the bounds adapts to how strongly the data constrain the prediction. This comparison does not depend on the published parameter table.
- Limitation: on the 7 out-of-sample items, the single-population point prediction without error makes no wrong call; the advantage of the bounds is a guaranteed and narrower interval, not that point predictions err.
