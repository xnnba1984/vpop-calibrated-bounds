# Simulation study: error-band comparator and Monte Carlo standard errors (from stored per-problem results; model not rerun)

Source: results/calibration/s3_a_partial.jsonl

Monte Carlo SEs of proportions are clustered by replicate (200 replicates, 6 rotating new problems each); rules B and C have one new problem per replicate and use binomial SEs. SEs of median widths are from a bootstrap over replicates (2000 draws).


## S1 random direction

Info: {"truth_go_share": 97.41666666666666, "ghat_compatible_inf": 0, "ghat_inside_inf": 31, "band_undefined": 0, "n_new": 1200, "matches_original_summary": true, "n_checks": 40}

| Method | n | Observed estimate inside % (SE) | Compatible % (SE) | Truth inside % (SE) | Median width (SE) | Wrong decision % (SE) | Undetermined % (SE) |
|---|---|---|---|---|---|---|---|
| conformal Γ̂ (inside version) | 1200 | 88.7 (0.56) | 99.7 (0.17) | 98.2 (0.36) | 13.07 (0.36) | 0.5 (0.20) | 45.2 (2.31) |
| conformal Γ̂ (compatible version) | 1200 | 40.5 (2.47) | 92.5 (0.59) | 50.7 (2.95) | 5.95 (2.32) | 2.6 (0.43) | 1.9 (0.76) |
| fixed Γ=2 | 1200 | 93.5 (0.71) | 99.9 (0.08) | 99.8 (0.12) | 15.01 (0.04) | 0.0 (0.00) | 59.4 (1.47) |
| fixed Γ=3 | 1200 | 97.7 (0.46) | 99.9 (0.08) | 99.8 (0.12) | 18.17 (0.06) | 0.0 (0.00) | 80.1 (1.17) |
| oracle: true Γ_t | 1200 | 90.2 (0.85) | 99.9 (0.08) | 99.6 (0.18) | 14.69 (0.15) | 0.0 (0.00) | 46.5 (1.47) |
| error band (single population) | 1200 | 83.3 (0.00) | 99.6 (0.18) | 96.4 (0.51) | 11.75 (0.31) | 0.5 (0.20) | 34.6 (2.73) |
| rule B (earlier stage) | 200 | 86.0 (2.45) | 100.0 (0.00) | 100.0 (0.00) | 10.37 (0.18) | 0.0 (0.00) | 27.5 (3.16) |
| rule C (earlier stage) | 200 | 80.0 (2.83) | 99.5 (0.50) | 97.5 (1.10) | 9.61 (0.09) | 1.5 (0.86) | 12.0 (2.30) |

## S2 common direction

Info: {"truth_go_share": 91.16666666666666, "ghat_compatible_inf": 0, "ghat_inside_inf": 40, "band_undefined": 0, "n_new": 1200, "matches_original_summary": true, "n_checks": 40}

| Method | n | Observed estimate inside % (SE) | Compatible % (SE) | Truth inside % (SE) | Median width (SE) | Wrong decision % (SE) | Undetermined % (SE) |
|---|---|---|---|---|---|---|---|
| conformal Γ̂ (inside version) | 1200 | 88.7 (0.55) | 99.7 (0.17) | 96.7 (0.50) | 14.25 (0.39) | 1.0 (0.28) | 50.7 (2.03) |
| conformal Γ̂ (compatible version) | 1200 | 52.4 (1.87) | 92.7 (0.59) | 65.7 (2.14) | 8.61 (0.12) | 8.1 (0.77) | 4.5 (0.96) |
| fixed Γ=2 | 1200 | 91.7 (0.88) | 100.0 (0.00) | 99.8 (0.12) | 14.93 (0.05) | 0.0 (0.00) | 56.3 (1.40) |
| fixed Γ=3 | 1200 | 96.5 (0.55) | 100.0 (0.00) | 100.0 (0.00) | 18.12 (0.06) | 0.0 (0.00) | 73.6 (1.24) |
| oracle: true Γ_t | 1200 | 89.8 (0.89) | 99.8 (0.14) | 99.8 (0.12) | 14.55 (0.14) | 0.0 (0.00) | 42.3 (1.37) |
| error band (single population) | 1200 | 83.3 (0.00) | 99.7 (0.17) | 92.3 (0.71) | 14.83 (0.45) | 1.8 (0.36) | 56.2 (2.69) |
| rule B (earlier stage) | 200 | 81.5 (2.75) | 100.0 (0.00) | 94.5 (1.61) | 10.82 (0.30) | 1.5 (0.86) | 30.0 (3.24) |
| rule C (earlier stage) | 200 | 71.0 (3.21) | 99.5 (0.50) | 88.5 (2.26) | 9.69 (0.06) | 5.5 (1.61) | 12.0 (2.30) |

## S3 common unseen direction

Info: {"truth_go_share": 100.0, "ghat_compatible_inf": 0, "ghat_inside_inf": 75, "band_undefined": 0, "n_new": 1200, "matches_original_summary": true, "n_checks": 40}

| Method | n | Observed estimate inside % (SE) | Compatible % (SE) | Truth inside % (SE) | Median width (SE) | Wrong decision % (SE) | Undetermined % (SE) |
|---|---|---|---|---|---|---|---|
| conformal Γ̂ (inside version) | 1200 | 87.6 (0.51) | 99.5 (0.20) | 94.6 (0.64) | 16.79 (0.35) | 0.0 (0.00) | 67.9 (2.03) |
| conformal Γ̂ (compatible version) | 1200 | 32.2 (2.21) | 92.8 (0.58) | 39.8 (2.56) | 7.35 (3.14) | 0.0 (0.00) | 5.9 (1.27) |
| fixed Γ=2 | 1200 | 84.6 (1.17) | 99.5 (0.20) | 96.2 (0.56) | 15.59 (0.03) | 0.0 (0.00) | 63.6 (1.32) |
| fixed Γ=3 | 1200 | 91.6 (0.81) | 99.9 (0.08) | 99.0 (0.28) | 18.78 (0.04) | 0.0 (0.00) | 87.3 (0.86) |
| oracle: true Γ_t | 1200 | 89.5 (0.91) | 99.8 (0.12) | 99.5 (0.20) | 17.74 (0.14) | 0.0 (0.00) | 71.2 (1.32) |
| error band (single population) | 1200 | 83.3 (0.00) | 99.4 (0.22) | 94.8 (0.74) | 15.96 (0.44) | 0.0 (0.00) | 62.3 (2.87) |
| rule B (earlier stage) | 200 | 71.5 (3.19) | 100.0 (0.00) | 83.0 (2.66) | 10.48 (0.11) | 0.0 (0.00) | 19.0 (2.77) |
| rule C (earlier stage) | 200 | 62.0 (3.43) | 99.5 (0.50) | 77.0 (2.98) | 10.07 (0.07) | 0.0 (0.00) | 6.5 (1.74) |
