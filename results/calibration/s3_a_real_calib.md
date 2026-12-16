# A Real data: Γ calibrated from the extrapolation experience of other trials (alirocumab, N = 30000, likelihood ratio z = 1.96)

## 1. Γ* needed by each extrapolation problem

| Problem | Calibration arms | Q4W results | Γ* (compatible) | Γ* (point value inside bound) |
|---|---|---|---|---|
| DFI11565 | 3 | 2 | 1.25 | 5 |
| CL-1003 | 1 | 3 | 1.5 | 2.5 |
| CHOICE I statin stratum | 1 | 1 | 2 | 3 |
| CHOICE I no-statin stratum | 1 | 1 | 1.25 | 1.5 |
| CHOICE II | 1 | 2 | 1.25 | 2 |

## 2. Leave-one-trial-out conformal calibration

| Predicted problem | Γ̂ from the other problems (compatible version) | Target | Observed (95% interval) | Bound at Γ̂ | Verdict | Γ̂ (inside version) | Bound at that Γ̂ | Verdict |
|---|---|---|---|---|---|---|---|---|
| DFI11565 | 2 | 200mg_Q4W_statin trough | -43.2 (-49.7 to -36.7) | -50.3 to -37.6 | inside | 3 | -51.2 to -35.9 | inside |
| DFI11565 | 2 | 300mg_Q4W_statin trough | -47.7 (-54.0 to -41.4) | -61.9 to -49.6 | compatible | 3 | -63.5 to -48.4 | compatible |
| CL-1003 | 2 | 150mg_Q4W_statin trough | -28.9 (-38.9 to -18.9) | -57.6 to -25.9 | inside | 5 | -69.3 to -19.2 | inside |
| CL-1003 | 2 | 200mg_Q4W_statin trough | -31.5 (-41.1 to -21.9) | -64.3 to -31.9 | compatible | 5 | -74.5 to -24.8 | inside |
| CL-1003 | 2 | 300mg_Q4W_statin trough | -42.5 (-52.5 to -32.5) | -71.9 to -42.4 | inside | 5 | -77.5 to -35.4 | inside |
| CHOICE I statin stratum | 1.5 | 300mg_Q4W_statin trough | -58.0 (-60.7 to -55.3) | -55.0 to -47.2 | incompatible | 5 | -60.7 to -33.0 | inside |
| CHOICE I no-statin stratum | 2 | 300mg_Q4W_nostatin trough | -60.0 (-62.7 to -57.3) | -62.6 to -46.9 | inside | 5 | -65.6 to -44.4 | inside |
| CHOICE II | 2 | 150mg_Q4W_nostatin trough | -44.8 (-49.3 to -40.3) | -51.2 to -29.2 | inside | 5 | -54.6 to -24.6 | inside |
| CHOICE II | 2 | 150mg_Q4W_nostatin avg9to12 | -55.0 (-58.7 to -51.3) | -55.4 to -45.7 | inside | 5 | -57.0 to -44.2 | inside |

Subtotal: compatible version: of 9 results, compatible 8, inside 6; inside version: of 9 results, compatible 9, inside 8.

Γ̂ from all 5 problems (for the next new problem): compatible version 2, inside version 5. Theoretical guarantee under exchangeability: 5/6 ≈ 83%.

## 3. Decision comparison (observed point value taken as whether the threshold was actually reached)

| Problem | Target | Threshold | Observed | Actually reached? | Published population model | Single population | Bound at Γ̂ | Bound decision |
|---|---|---|---|---|---|---|---|---|
| DFI11565 | 200mg_Q4W_statin trough | 40% | -43.2 | reached | -48.1, reached | -43.2, reached | -50.3 to -37.6 | undetermined |
| DFI11565 | 200mg_Q4W_statin trough | 50% | -43.2 | not reached | -48.1, not reached | -43.2, not reached | -50.3 to -37.6 | undetermined |
| DFI11565 | 300mg_Q4W_statin trough | 40% | -47.7 | reached | -56.8, reached | -54.2, reached | -61.9 to -49.6 | reached |
| DFI11565 | 300mg_Q4W_statin trough | 50% | -47.7 | not reached | -56.8, reached ✗ | -54.2, reached ✗ | -61.9 to -49.6 | undetermined |
| CL-1003 | 150mg_Q4W_statin trough | 40% | -28.9 | not reached | -41.7, reached ✗ | -41.7, reached ✗ | -57.6 to -25.9 | undetermined |
| CL-1003 | 150mg_Q4W_statin trough | 50% | -28.9 | not reached | -41.7, not reached | -41.7, not reached | -57.6 to -25.9 | undetermined |
| CL-1003 | 200mg_Q4W_statin trough | 40% | -31.5 | not reached | -48.1, reached ✗ | -48.1, reached ✗ | -64.3 to -31.9 | undetermined |
| CL-1003 | 200mg_Q4W_statin trough | 50% | -31.5 | not reached | -48.1, not reached | -48.1, not reached | -64.3 to -31.9 | undetermined |
| CL-1003 | 300mg_Q4W_statin trough | 40% | -42.5 | reached | -56.8, reached | -56.8, reached | -71.9 to -42.4 | reached |
| CL-1003 | 300mg_Q4W_statin trough | 50% | -42.5 | not reached | -56.8, reached ✗ | -56.8, reached ✗ | -71.9 to -42.4 | undetermined |
| CHOICE I statin stratum | 300mg_Q4W_statin trough | 40% | -58.0 | reached | -56.8, reached | -52.4, reached | -55.0 to -47.2 | reached |
| CHOICE I statin stratum | 300mg_Q4W_statin trough | 50% | -58.0 | reached | -56.8, reached | -52.4, reached | -55.0 to -47.2 | undetermined |
| CHOICE I no-statin stratum | 300mg_Q4W_nostatin trough | 40% | -60.0 | reached | -52.8, reached | -52.8, reached | -62.6 to -46.9 | reached |
| CHOICE I no-statin stratum | 300mg_Q4W_nostatin trough | 50% | -60.0 | reached | -52.8, reached | -52.8, reached | -62.6 to -46.9 | undetermined |
| CHOICE II | 150mg_Q4W_nostatin trough | 40% | -44.8 | reached | -40.5, reached | -40.5, reached | -51.2 to -29.2 | undetermined |
| CHOICE II | 150mg_Q4W_nostatin trough | 50% | -44.8 | not reached | -40.5, not reached | -40.5, not reached | -51.2 to -29.2 | undetermined |
| CHOICE II | 150mg_Q4W_nostatin avg9to12 | 40% | -55.0 | reached | -50.8, reached | -50.8, reached | -55.4 to -45.7 | reached |
| CHOICE II | 150mg_Q4W_nostatin avg9to12 | 50% | -55.0 | reached | -50.8, reached | -50.8, reached | -55.4 to -45.7 | undetermined |

Subtotal (18 decisions): published population model wrong 4; single population wrong 4; bounds wrong 0, undetermined 13.
Note: 'actually reached' is judged from the observed point value, which has sampling error (SE 1.4 to 5.1 percentage points); results close to the threshold are judged unreliably.

Run time 9 s.
