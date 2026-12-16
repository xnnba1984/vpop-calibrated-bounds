# A Simulation of conformal calibration of Γ (6 trials per replicate, each held out in turn; 200 replicates per scenario, 1200 new problems in total)

Bounds: likelihood-ratio form, z = 1.96. Decision threshold: mean reduction with 300 mg Q4W reaches 50%. Theoretical guarantee (probability of compatibility with the long-interval result under exchangeability) ≥ 5/6 = 83.3%.

## S1 random direction

Conformal Γ̂ (compatible version): median 1.25 (quartiles 1.00–1.25); inside version 1.50 (1.50–2.50); true Γ_t: median 1.72.

| Method | Compatible with observed long-interval result | Observed value inside bound | Bound contains true mean | Median bound width | Wrong decision | Judged undetermined |
|---|---|---|---|---|---|---|
| conformal Γ̂ (compatible version) | 92.5% | 40.5% | 50.7% | 5.9 | 2.6% | 1.9% |
| conformal Γ̂ (inside version) | 99.7% | 88.7% | 98.2% | 13.1 | 0.5% | 45.2% |
| fixed Γ=2 | 99.9% | 93.5% | 99.8% | 15.0 | 0.0% | 59.4% |
| fixed Γ=3 | 99.9% | 97.7% | 99.8% | 18.2 | 0.0% | 80.1% |
| oracle: true Γ_t | 99.9% | 90.2% | 99.6% | 14.7 | 0.0% | 46.5% |
| single population (point prediction) | 89.2% | – | – | – | 2.4% | – |

Single-population point prediction: RMSE 2.1, mean error -0.3 (relative to the true mean).

The two earlier-stage rules (Γ set from the new problem's own Q2W data only; only the first trial of each replicate is evaluated):

| Rule | Median Γ | Compatible with long-interval result | Observed value inside bound | Bound contains true mean | Median bound width |
|---|---|---|---|---|---|
| rule B (earlier stage) | 1.25 | 100.0% | 86.0% | 100.0% | 10.4 |
| rule C (earlier stage) | 1.25 | 99.5% | 80.0% | 97.5% | 9.6 |

## S2 common direction

Conformal Γ̂ (compatible version): median 1.25 (quartiles 1.25–1.25); inside version 2.00 (1.50–2.50); true Γ_t: median 1.75.

| Method | Compatible with observed long-interval result | Observed value inside bound | Bound contains true mean | Median bound width | Wrong decision | Judged undetermined |
|---|---|---|---|---|---|---|
| conformal Γ̂ (compatible version) | 92.7% | 52.4% | 65.7% | 8.6 | 8.1% | 4.5% |
| conformal Γ̂ (inside version) | 99.7% | 88.7% | 96.7% | 14.2 | 1.0% | 50.7% |
| fixed Γ=2 | 100.0% | 91.7% | 99.8% | 14.9 | 0.0% | 56.3% |
| fixed Γ=3 | 100.0% | 96.5% | 100.0% | 18.1 | 0.0% | 73.6% |
| oracle: true Γ_t | 99.8% | 89.8% | 99.8% | 14.6 | 0.0% | 42.3% |
| single population (point prediction) | 79.2% | – | – | – | 8.7% | – |

Single-population point prediction: RMSE 3.6, mean error -0.5 (relative to the true mean).

The two earlier-stage rules (Γ set from the new problem's own Q2W data only; only the first trial of each replicate is evaluated):

| Rule | Median Γ | Compatible with long-interval result | Observed value inside bound | Bound contains true mean | Median bound width |
|---|---|---|---|---|---|
| rule B (earlier stage) | 1.50 | 100.0% | 81.5% | 94.5% | 10.8 |
| rule C (earlier stage) | 1.25 | 99.5% | 71.0% | 88.5% | 9.7 |

## S3 common unseen direction

Conformal Γ̂ (compatible version): median 1.25 (quartiles 1.00–1.25); inside version 2.50 (2.00–5.00); true Γ_t: median 2.52.

| Method | Compatible with observed long-interval result | Observed value inside bound | Bound contains true mean | Median bound width | Wrong decision | Judged undetermined |
|---|---|---|---|---|---|---|
| conformal Γ̂ (compatible version) | 92.8% | 32.2% | 39.8% | 7.3 | 0.0% | 5.9% |
| conformal Γ̂ (inside version) | 99.5% | 87.6% | 94.6% | 16.8 | 0.0% | 67.9% |
| fixed Γ=2 | 99.5% | 84.6% | 96.2% | 15.6 | 0.0% | 63.6% |
| fixed Γ=3 | 99.9% | 91.6% | 99.0% | 18.8 | 0.0% | 87.3% |
| oracle: true Γ_t | 99.8% | 89.5% | 99.5% | 17.7 | 0.0% | 71.2% |
| single population (point prediction) | 84.7% | – | – | – | 0.0% | – |

Single-population point prediction: RMSE 3.5, mean error -3.0 (relative to the true mean).

The two earlier-stage rules (Γ set from the new problem's own Q2W data only; only the first trial of each replicate is evaluated):

| Rule | Median Γ | Compatible with long-interval result | Observed value inside bound | Bound contains true mean | Median bound width |
|---|---|---|---|---|---|
| rule B (earlier stage) | 1.25 | 100.0% | 71.5% | 83.0% | 10.5 |
| rule C (earlier stage) | 1.25 | 99.5% | 62.0% | 77.0% | 10.1 |

Run time 3826 s (this run).
