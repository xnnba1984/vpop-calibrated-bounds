# Calibration reference data (as used by Miyano, Irvine, Tanaka)

Source: medRxiv preprint 2021.02.08.21251317, version 2, and its supplementary material (not redistributed here; available from medRxiv).

## reference_baseline.csv
Values as printed in Table S2 of the supplementary material: means and coefficients of variation (%CV) of 12 biological factors and baseline EASI, 26 reference values in total.

## reference_efficacy_normalized.csv
"Normalized %improved EASI" (denoted e) for 10 interventions at 55 time points, from Figure 1 of the paper. The paper gives no table of values, only the figure.
Extraction method (digitizing script not included in this archive):

1. Use the large figures F1.large.jpg (1280x424) and F3.large.jpg (1105x1280) from the medRxiv website.
2. Calibrate the axes by detecting grid lines; find marker blobs by color and convert the center of each bounding box to a value.
3. The three panels of Figure 1 show the same e in three forms, so they can be checked against each other:
   - mean EASI = 29.3 × (100 − e) / 100 (Eq. S2 of the supplementary material)
   - EASI-75 = 0.0104 e² + 0.0187 e + 0.4157 (regression printed on Figure S3 of the supplementary material)
   The values of e derived from the three panels usually differ by no more than 0.5.
4. Placebo (black x): the vertical center along the black curve within each week's column window; the three panels agree.
5. Six points hidden by other markers in Figure 1 were read instead from an enlarged single-drug panel of Figure 3b (see the note column).

Accuracy: the reading error of each e is estimated to be within ±1 percentage point (±1.5 for the 6 hidden points). For comparison, the sampling standard errors of the trial arms are 2 to 10 percentage points.

Important notes:
- These are values after normalization by the paper's authors, not the raw results of each trial. Normalization (Eq. S1 of the supplementary material):
  e_i(t) = difference in %improved EASI between the drug and its own trial's placebo arm + %improved EASI of the placebo arm of the dupilumab trial (CHRONOS).
- The 110 efficacy reference values used for fitting in the paper are 55 mean EASI and 55 EASI-75 values, both computed from e by the two formulas above.
  So, except for the dupilumab trial, the "reference EASI-75" is not the response rate actually reported by each trial.
- Time points per intervention: placebo and dupilumab 9 each, lebrikizumab 4, tralokinumab 8, secukinumab 4, fezakinumab 2,
  nemolizumab 6, tezepelumab 2, GBR 830 10, rIFNg 1, 55 in total, consistent with the paper's "110 reference values".
