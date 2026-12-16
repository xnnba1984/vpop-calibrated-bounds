# C Two-level model: population differences between trials (N = 30000, z = 1.96)

## 1. Fit: minimum attainable residual sum of squares (standardized units)

Chi-square 95% quantile for the 9 calibration results (Q2W) 16.9; for all 18 results 28.9. Reference population itself (unweighted): calibration 30.3, all 101.9.

| Setting | Calibration results | p value | All results | p value |
|---|---|---|---|---|
| pooled Γ=1.5 | 16.51 | 0.057 | 70.23 | 4.1e-08 |
| pooled Γ=2 | 13.26 | 0.151 | 59.29 | 2.7e-06 |
| pooled Γ=3 | 10.46 | 0.314 | 49.96 | 7.7e-05 |
| pooled Γ=4 | 9.19 | 0.420 | 45.66 | 0.00033 |
| pooled Γ=6 | 8.07 | 0.528 | 41.57 | 0.0013 |
| separate Γ=1.5 | 8.20 | 0.514 | 26.54 | 0.088 |
| separate Γ=2 | 5.82 | 0.758 | 17.98 | 0.46 |
| separate Γ=3 | 3.67 | 0.932 | 11.67 | 0.86 |
| separate Γ=4 | 2.55 | 0.980 | 8.82 | 0.96 |
| separate Γ=6 | 1.37 | 0.998 | 6.02 | 1 |
| two-level Γ0=1.5, ΓB=1.25 | 6.24 | 0.716 | 26.06 | 0.098 |
| two-level Γ0=1.5, ΓB=1.5 | 5.11 | 0.824 | 18.43 | 0.43 |
| two-level Γ0=1.5, ΓB=2 | 3.67 | 0.932 | 12.21 | 0.84 |
| two-level Γ0=2, ΓB=1.25 | 4.54 | 0.872 | 22.40 | 0.21 |
| two-level Γ0=2, ΓB=1.5 | 3.67 | 0.932 | 15.33 | 0.64 |
| two-level Γ0=2, ΓB=2 | 2.55 | 0.980 | 9.64 | 0.94 |
| two-level Γ0=3, ΓB=1.25 | 2.78 | 0.973 | 18.74 | 0.41 |
| two-level Γ0=3, ΓB=1.5 | 2.16 | 0.989 | 12.18 | 0.84 |
| two-level Γ0=3, ΓB=2 | 1.37 | 0.998 | 7.05 | 0.99 |
| pooled Γ=10 | 7.27 | 0.609 | 38.23 | 0.0036 |
| pooled Γ=30 | 6.39 | 0.700 | 34.01 | 0.013 |
| two-level Γ0=2, ΓB=3 | 1.37 | 0.998 | 6.02 | 1 |
| two-level Γ0=3, ΓB=3 | 0.59 | 1.000 | 4.21 | 1 |

## 2. Held-out check (calibration on the 9 Q2W results, likelihood-ratio form z = 1.96)

| Setting | Inside | Inside or compatible | Median bound width |
|---|---|---|---|
| pooled Γ=1.5 | 1/9 | 7/9 | 5.8 |
| pooled Γ=2 | 1/9 | 7/9 | 8.2 |
| pooled Γ=3 | 3/9 | 9/9 | 10.9 |
| pooled Γ=4 | 4/9 | 9/9 | 12.7 |
| pooled Γ=6 | 5/9 | 9/9 | 15.3 |
| separate Γ=1.5 | 3/9 | 8/9 | 13.9 |
| separate Γ=2 | 6/9 | 9/9 | 15.7 |
| separate Γ=3 | 8/9 | 9/9 | 22.3 |
| separate Γ=4 | 8/9 | 9/9 | 25.6 |
| separate Γ=6 | 9/9 | 9/9 | 29.4 |
| two-level Γ0=1.5, ΓB=1.25 | 4/9 | 9/9 | 13.9 |
| two-level Γ0=1.5, ΓB=1.5 | 7/9 | 9/9 | 17.4 |
| two-level Γ0=1.5, ΓB=2 | 8/9 | 9/9 | 22.3 |
| two-level Γ0=2, ΓB=1.25 | 6/9 | 9/9 | 18.0 |
| two-level Γ0=2, ΓB=1.5 | 8/9 | 9/9 | 22.1 |
| two-level Γ0=2, ΓB=2 | 8/9 | 9/9 | 25.6 |
| two-level Γ0=3, ΓB=1.25 | 8/9 | 9/9 | 21.9 |
| two-level Γ0=3, ΓB=1.5 | 9/9 | 9/9 | 26.2 |
| two-level Γ0=3, ΓB=2 | 9/9 | 9/9 | 29.4 |

Per-result details (bound, verdict):

| Held-out result | Observed (95% interval) | pooled Γ=3 | separate Γ=3 | two-level Γ0=2, ΓB=1.5 | two-level Γ0=3, ΓB=1.5 |
|---|---|---|---|---|---|
| DFI11565 200mg_Q4W_statin trough | -43.2 (-49.7 to -36.7) | -46.5 to -35.3, inside | -51.2 to -35.9, inside | -51.2 to -35.9, inside | -52.2 to -34.6, inside |
| DFI11565 300mg_Q4W_statin trough | -47.7 (-54.0 to -41.4) | -59.1 to -48.2, compatible | -63.5 to -48.4, compatible | -63.5 to -48.4, compatible | -65.0 to -47.5, inside |
| CL-1003 150mg_Q4W_statin trough | -28.9 (-38.9 to -18.9) | -38.6 to -28.1, inside | -63.5 to -22.0, inside | -60.5 to -22.0, inside | -62.1 to -19.7, inside |
| CL-1003 200mg_Q4W_statin trough | -31.5 (-41.1 to -21.9) | -46.5 to -35.3, compatible | -69.8 to -27.7, inside | -66.4 to -27.7, inside | -67.5 to -25.4, inside |
| CL-1003 300mg_Q4W_statin trough | -42.5 (-52.5 to -32.5) | -59.1 to -48.2, compatible | -76.0 to -38.3, inside | -73.6 to -38.3, inside | -74.7 to -36.2, inside |
| CHOICE I 300mg_Q4W_nostatin trough | -60.0 (-62.7 to -57.3) | -57.9 to -48.4, compatible | -63.9 to -46.1, inside | -63.9 to -46.1, inside | -65.2 to -44.9, inside |
| CHOICE I 300mg_Q4W_statin trough | -58.0 (-60.7 to -55.3) | -59.1 to -48.2, inside | -58.5 to -36.2, inside | -58.5 to -36.4, inside | -60.3 to -34.1, inside |
| CHOICE II 150mg_Q4W_nostatin trough | -44.8 (-49.3 to -40.3) | -40.5 to -28.2, compatible | -53.8 to -26.8, inside | -51.5 to -26.8, inside | -52.2 to -25.0, inside |
| CHOICE II 150mg_Q4W_nostatin avg9to12 | -55.0 (-58.7 to -51.3) | -52.6 to -46.8, compatible | -56.2 to -44.9, inside | -55.9 to -45.0, inside | -56.5 to -44.4, inside |

## 3. Leave one trial out (new_trial): the whole trial treated as a new trial without any data: its Q4W results predicted from all data (Q2W and Q4W) of the other trials

| Predicted trial | Target | Observed (95% interval) | two-level Γ0=2, ΓB=1.25 | two-level Γ0=3, ΓB=1.25 | two-level Γ0=2, ΓB=1.5 | two-level Γ0=3, ΓB=1.5 | pooled Γ=3 |
|---|---|---|---|---|---|---|---|
| DFI11565 | 200mg_Q4W_statin trough | -43.2 (-49.7 to -36.7) | -56.2 to -31.1, inside | -56.5 to -28.8, inside | -64.9 to -25.9, inside | -66.4 to -21.6, inside | -46.0 to -40.4, inside |
| DFI11565 | 300mg_Q4W_statin trough | -47.7 (-54.0 to -41.4) | -67.7 to -42.9, inside | -68.9 to -41.2, inside | -74.5 to -35.3, inside | -76.4 to -31.3, inside | -58.7 to -54.6, incompatible |
| CL-1003 | 150mg_Q4W_statin trough | -28.9 (-38.9 to -18.9) | -52.2 to -25.1, inside | -52.6 to -22.8, inside | -59.0 to -20.6, inside | -59.6 to -17.5, inside | -40.1 to -32.6, compatible |
| CL-1003 | 200mg_Q4W_statin trough | -31.5 (-41.1 to -21.9) | -59.2 to -32.0, compatible | -59.5 to -30.0, inside | -65.5 to -26.0, inside | -66.1 to -23.0, inside | -47.2 to -41.2, incompatible |
| CL-1003 | 300mg_Q4W_statin trough | -42.5 (-52.5 to -32.5) | -69.4 to -43.7, compatible | -70.2 to -42.4, inside | -74.5 to -35.8, inside | -75.6 to -33.2, inside | -59.0 to -55.0, incompatible |
| CHOICE I statin stratum | 300mg_Q4W_statin trough | -58.0 (-60.7 to -55.3) | -66.5 to -42.2, inside | -67.2 to -40.6, inside | -74.1 to -35.2, inside | -75.5 to -31.5, inside | -57.4 to -52.3, compatible |
| CHOICE I no-statin stratum | 300mg_Q4W_nostatin trough | -60.0 (-62.7 to -57.3) | -63.8 to -40.3, inside | -65.2 to -39.0, inside | -67.8 to -35.0, inside | -69.3 to -31.9, inside | -57.8 to -49.9, compatible |
| CHOICE II | 150mg_Q4W_nostatin trough | -44.8 (-49.3 to -40.3) | -46.4 to -24.3, inside | -46.3 to -22.6, inside | -53.9 to -19.6, inside | -54.3 to -16.4, inside | -39.0 to -32.8, incompatible |
| CHOICE II | 150mg_Q4W_nostatin avg9to12 | -55.0 (-58.7 to -51.3) | -58.4 to -41.8, inside | -59.2 to -41.1, inside | -62.9 to -36.6, inside | -64.0 to -35.0, inside | -53.2 to -49.4, compatible |

Subtotal:

| Setting | Inside | Inside or compatible | Median bound width |
|---|---|---|---|
| two-level Γ0=2, ΓB=1.25 | 7/9 | 9/9 | 24.8 |
| two-level Γ0=3, ΓB=1.25 | 9/9 | 9/9 | 27.7 |
| two-level Γ0=2, ΓB=1.5 | 9/9 | 9/9 | 38.6 |
| two-level Γ0=3, ΓB=1.5 | 9/9 | 9/9 | 42.4 |
| pooled Γ=3 | 1/9 | 5/9 | 5.6 |

Minimum residual sum of squares in each run (number of calibration results; each setting):
- DFI11565 (12 results, chi-square 95% quantile 21.0): two-level Γ0=2, ΓB=1.25 9.6; two-level Γ0=3, ΓB=1.25 7.2; two-level Γ0=2, ΓB=1.5 5.3; two-level Γ0=3, ΓB=1.5 3.5; pooled Γ=3 32.3
- CL-1003 (13 results, chi-square 95% quantile 22.4): two-level Γ0=2, ΓB=1.25 17.0; two-level Γ0=3, ΓB=1.25 14.3; two-level Γ0=2, ΓB=1.5 11.9; two-level Γ0=3, ΓB=1.5 9.3; pooled Γ=3 33.3
- CHOICE I statin stratum (15 results, chi-square 95% quantile 25.0): two-level Γ0=2, ΓB=1.25 14.9; two-level Γ0=3, ΓB=1.25 12.8; two-level Γ0=2, ΓB=1.5 9.5; two-level Γ0=3, ΓB=1.5 7.6; pooled Γ=3 40.8
- CHOICE I no-statin stratum (15 results, chi-square 95% quantile 25.0): two-level Γ0=2, ΓB=1.25 20.0; two-level Γ0=3, ΓB=1.25 17.0; two-level Γ0=2, ΓB=1.5 13.3; two-level Γ0=3, ΓB=1.5 10.5; pooled Γ=3 41.4
- CHOICE II (15 results, chi-square 95% quantile 25.0): two-level Γ0=2, ΓB=1.25 16.8; two-level Γ0=3, ΓB=1.25 13.0; two-level Γ0=2, ΓB=1.5 12.2; two-level Γ0=3, ΓB=1.5 9.0; pooled Γ=3 36.3

## 4. Leave one trial out (borrow): only the Q4W results of the predicted trial removed: its Q4W results predicted from its own Q2W data plus all data of the other trials

| Predicted trial | Target | Observed (95% interval) | separate Γ=2 | separate Γ=3 | pooled Γ=3 | pooled Γ=5 | two-level Γ0=2, ΓB=1.25 | two-level Γ0=3, ΓB=1.25 | two-level Γ0=2, ΓB=1.5 | two-level Γ0=3, ΓB=1.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| DFI11565 | 200mg_Q4W_statin trough | -43.2 (-49.7 to -36.7) | -50.3 to -37.6, inside | -51.2 to -35.9, inside | -45.6 to -40.4, inside | -45.2 to -39.0, inside | -50.8 to -38.4, inside | -51.5 to -38.0, inside | -51.2 to -36.5, inside | -52.2 to -35.6, inside |
| DFI11565 | 300mg_Q4W_statin trough | -47.7 (-54.0 to -41.4) | -61.9 to -49.6, compatible | -63.5 to -48.4, compatible | -58.9 to -54.9, incompatible | -59.2 to -55.0, incompatible | -62.9 to -51.8, compatible | -64.3 to -52.5, compatible | -63.5 to -50.0, compatible | -65.0 to -50.1, compatible |
| CL-1003 | 150mg_Q4W_statin trough | -28.9 (-38.9 to -18.9) | -57.6 to -25.9, inside | -63.5 to -22.0, inside | -40.1 to -32.6, compatible | -39.9 to -30.9, compatible | -51.3 to -26.6, inside | -51.2 to -24.7, inside | -56.9 to -23.6, inside | -56.8 to -21.8, inside |
| CL-1003 | 200mg_Q4W_statin trough | -31.5 (-41.1 to -21.9) | -64.3 to -31.9, compatible | -69.8 to -27.7, inside | -47.2 to -41.2, incompatible | -47.1 to -40.3, compatible | -57.9 to -33.7, compatible | -57.7 to -32.2, compatible | -62.4 to -30.0, inside | -62.2 to -28.5, inside |
| CL-1003 | 300mg_Q4W_statin trough | -42.5 (-52.5 to -32.5) | -71.9 to -42.3, inside | -76.0 to -38.3, inside | -59.0 to -55.0, incompatible | -59.2 to -55.0, incompatible | -67.9 to -45.9, compatible | -68.1 to -45.2, compatible | -71.0 to -41.8, inside | -71.1 to -40.8, inside |
| CHOICE I statin stratum | 300mg_Q4W_statin trough | -58.0 (-60.7 to -55.3) | -56.6 to -41.8, compatible | -58.5 to -36.2, inside | -57.1 to -52.2, compatible | -57.1 to -51.3, compatible | -55.6 to -42.4, compatible | -56.6 to -41.2, compatible | -57.1 to -37.5, compatible | -58.2 to -36.4, inside |
| CHOICE I no-statin stratum | 300mg_Q4W_nostatin trough | -60.0 (-62.7 to -57.3) | -62.6 to -46.9, inside | -63.9 to -46.1, inside | -57.9 to -50.3, compatible | -59.2 to -49.5, compatible | -61.9 to -47.5, inside | -62.8 to -47.0, inside | -63.1 to -46.5, inside | -63.8 to -45.9, inside |
| CHOICE II | 150mg_Q4W_nostatin trough | -44.8 (-49.3 to -40.3) | -51.2 to -29.2, inside | -53.8 to -26.8, inside | -38.7 to -32.7, incompatible | -38.6 to -31.1, incompatible | -43.0 to -28.6, compatible | -42.7 to -27.2, compatible | -46.7 to -27.1, inside | -46.4 to -25.6, inside |
| CHOICE II | 150mg_Q4W_nostatin avg9to12 | -55.0 (-58.7 to -51.3) | -55.4 to -45.7, inside | -56.2 to -44.9, inside | -52.8 to -49.3, compatible | -53.6 to -49.1, compatible | -54.2 to -46.1, compatible | -54.6 to -46.1, compatible | -54.9 to -45.4, compatible | -55.3 to -45.3, inside |

Subtotal:

| Setting | Inside | Inside or compatible | Median bound width |
|---|---|---|---|
| separate Γ=2 | 6/9 | 9/9 | 15.7 |
| separate Γ=3 | 8/9 | 9/9 | 22.3 |
| pooled Γ=3 | 1/9 | 5/9 | 5.2 |
| pooled Γ=5 | 1/9 | 6/9 | 6.2 |
| two-level Γ0=2, ΓB=1.25 | 3/9 | 9/9 | 14.4 |
| two-level Γ0=3, ΓB=1.25 | 3/9 | 9/9 | 15.5 |
| two-level Γ0=2, ΓB=1.5 | 6/9 | 9/9 | 19.5 |
| two-level Γ0=3, ΓB=1.5 | 8/9 | 9/9 | 20.8 |

Minimum residual sum of squares in each run (number of calibration results; each setting):
- DFI11565 (15 results, chi-square 95% quantile 25.0): separate Γ=2 13.2; separate Γ=3 7.3; pooled Γ=3 40.1; pooled Γ=5 33.7; two-level Γ0=2, ΓB=1.25 15.4; two-level Γ0=3, ΓB=1.25 11.3; two-level Γ0=2, ΓB=1.5 9.3; two-level Γ0=3, ΓB=1.5 6.2
- CL-1003 (14 results, chi-square 95% quantile 23.7): separate Γ=2 15.1; separate Γ=3 10.4; pooled Γ=3 33.3; pooled Γ=5 28.2; two-level Γ0=2, ΓB=1.25 17.0; two-level Γ0=3, ΓB=1.25 14.3; two-level Γ0=2, ΓB=1.5 11.9; two-level Γ0=3, ΓB=1.5 9.3
- CHOICE I statin stratum (16 results, chi-square 95% quantile 26.3): separate Γ=2 12.1; separate Γ=3 8.5; pooled Γ=3 44.5; pooled Γ=5 38.3; two-level Γ0=2, ΓB=1.25 15.0; two-level Γ0=3, ΓB=1.25 12.8; two-level Γ0=2, ΓB=1.5 9.5; two-level Γ0=3, ΓB=1.5 7.6
- CHOICE I no-statin stratum (16 results, chi-square 95% quantile 26.3): separate Γ=2 16.3; separate Γ=3 11.1; pooled Γ=3 41.9; pooled Γ=5 38.5; two-level Γ0=2, ΓB=1.25 20.0; two-level Γ0=3, ΓB=1.25 17.0; two-level Γ0=2, ΓB=1.5 13.3; two-level Γ0=3, ΓB=1.5 10.5
- CHOICE II (16 results, chi-square 95% quantile 26.3): separate Γ=2 17.0; separate Γ=3 11.2; pooled Γ=3 36.8; pooled Γ=5 30.9; two-level Γ0=2, ΓB=1.25 16.8; two-level Γ0=3, ΓB=1.25 13.0; two-level Γ0=2, ΓB=1.5 12.2; two-level Γ0=3, ΓB=1.5 9.0

Run time 1289 s.
