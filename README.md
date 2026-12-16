# Code, data and results for "Calibrated Bounds for Virtual Population Predictions in Model-Informed Drug Development"

Lin Wang and Nan Miles Xi

This archive holds the analysis code, the input data, every result file that a number, table or figure of the article is taken from, the figures, and the full set of supplementary result tables. The virtual patient pools are too large for the repository itself. They are attached to release v1.0.0 of the GitHub repository (https://github.com/xnnba1984/vpop-calibrated-bounds/releases/tag/v1.0.0) as four tar files that unpack into the folder `pools/`. The archive without the pools is also deposited at Zenodo (https://doi.org/10.5281/zenodo.25308063).

## Contents

| Folder | Contents |
|---|---|
| `code/ad_qsp/` | Quantitative systems pharmacology (QSP) model of atopic dermatitis (AD), pool generation, and the linear programs and interior-point solver for the bounds |
| `code/pcsk9/` | Alirocumab pharmacokinetic/pharmacodynamic (PK/PD) model and pool generation |
| `code/calibration/` | Dual solver for the likelihood-ratio (LR) form, calibration of the deviation limit, two-level model, simulation studies and sensitivity analyses of the alirocumab model |
| `code/checks/` | Held-out comparison with error bands (Table 3), design replay, additional AD checks, sensitivity of the calibrated limit |
| `code/extensions/a` to `g` | Additional analyses: design rule with within-patient correlation (a), AD design on the full pool (b), pair selection for the two-level model (c), simulation extensions (d), structural changes at the calibrated limit and the 100,000-patient pool (e), numerical certificates (f, imported by a, b, e and g), pool-free tolerances in the AD model (g) |
| `code/diagnostics/` | Error-band comparator and Monte Carlo standard errors of the simulation study, bounds from the deviation limit alone, summary of structural changes |
| `code/figures/` | `make_figures.py`, which draws Figures 1 to 5 |
| `code/third_party/AD_QSP_model/` | Public code and parameter files of the AD QSP model by Miyano et al. (MIT License, see the `LICENSE` file there) |
| `code/paths.py` | Locations of all folders relative to the archive root |
| `data/` | Arm-level trial summaries from ClinicalTrials.gov (`data/pcsk9/`), the ClinicalTrials.gov records they were read from (`data/pcsk9/ctgov/`), calibration targets and tolerances of the AD model (`data/ad_qsp/reference/`), and the text of Supporting Information Section C on the trial data (`data/trial_summaries_SI_section_C.md`) |
| `results/` | Result files, in folders named like the code folders that write them |
| `results/number_sources.tsv` | The result file behind each number quoted in the article (212 entries; columns: section, quoted text, printed values, file) |
| `figures/` | Figures 1 to 5 of the article (PDF, PNG at 600 dpi, TIFF at 800 dpi) and `figure_numbers.json`, which records every number read from a figure |
| `supplementary_tables/` | The full set of supplementary result tables in Markdown, of which the Supporting Information of the article is a selection |
| `MANIFEST.sha256` | SHA-256 checksums of all files in this archive |

`supplementary_tables/` goes beyond the Supporting Information published with the article. It contains every result table we produced, including those that did not fit in the Supporting Information. Its section numbering follows this full set and differs from the article's Supporting Information. In these Markdown files, `{{tab:...}}` marks a table label and `[[...]]` a citation key of the article's reference list.

## Virtual patient pools (GitHub release v1.0.0)

Download `pools_ad_qsp.tar`, `pools_pcsk9.tar`, `pools_calibration.tar` and `pools_extensions_e.tar` from release v1.0.0 and unpack them in the archive root (for example, `tar -xf pools_ad_qsp.tar`). They create the folder `pools/`, which holds 14 pools and 36 cached simulations. To keep the pools elsewhere, unpack them there and set the environment variable `VPOP_POOLS_DIR` to the resulting `pools/` folder. `pools_MANIFEST.sha256` in the release lists the SHA-256 checksum of every pool file.

| File | Contents | Used by |
|---|---|---|
| `pools/ad_qsp/cohort_pub_n100000_s1.npz` | 100,000 virtual patients of the AD model drawn from the published parameter distribution | All AD analyses |
| `pools/ad_qsp/cohort_pubwide_<TAG>_n100000_s1.npz` (8 files) | 100,000 patients each, with the pathway parameters of one drug widened, for leave-one-drug-out checks | `e2b_lodo.py`, `b34_ad_checks.py` |
| `pools/pcsk9/pcsk9_pub_n100000_s1.npz` | 100,000 virtual patients of the alirocumab model from the published population model, simulated under 19 regimens | All alirocumab analyses (most use the first 30,000) |
| `pools/calibration/pcsk9_{BASE,ALT1,ALT2,ALT3}_n30000_s1.npz` | 30,000 patients each, under the published model and three alternative reference models | `s3_e3_alt_reference.py`, `e2_pool100k.py` |
| `pools/extensions_e/e1_cache/*.npz` (36 files) | Calibration and target quantities of 20,000 patients under each structural parameter change | `e1_struct_pert_g5.py` (recomputed when missing) |

Every pool can be regenerated from the code (see Reproduction). The pools are provided so that the results can be checked without repeating the simulation.

## Where each table, figure and number comes from

| Article item | Script (in `code/`) | Result file(s) |
|---|---|---|
| Table 1 | none (description of approaches) | none |
| Table 2, simulation study | `calibration/s3_a_conformal_sim.py`; error band and Monte Carlo standard errors: `diagnostics/sim_band_mcse.py` | `results/calibration/s3_a_conformal_sim.json`, `s3_a_partial.jsonl`; `results/diagnostics/sim_band_mcse.json` |
| Table 3, held-out Q4W outcomes | `checks/b1_oos_comparison.py`; MSC14864 bounds from the two-level model: `extensions/c/c_summarize.py` | `results/checks/b1_oos_comparison.json`; `results/extensions/c/results.json` (`table3_E3_recomputed`) |
| Figure 1, toy model | `figures/make_figures.py` (computed in the script) | `figures/figure_numbers.json` |
| Figure 2, calibration of the limit | `figures/make_figures.py` from `calibration/s3_a_real_calib.py`, `calibration/s3_d_extended.py` | `results/calibration/s3_a_real_calib.json`, `s3_d_extended.json` |
| Figure 3, held-out outcomes | `figures/make_figures.py` from `checks/b1_oos_comparison.py`, `extensions/c/` | `results/checks/b1_oos_comparison.json`, `results/extensions/c/results.json` |
| Figure 4, trials without data and added arms | `figures/make_figures.py` from `extensions/c/`, `checks/b2_design_replay.py`, `extensions/a/` | `results/extensions/c/results.json`, `results/extensions/a/a_design_b2format.json`, `results/calibration/s3_d_extended.json`, `s3_d_extended.md` |
| Figure 5, AD bounds and extreme populations | `figures/make_figures.py` from `ad_qsp/e2d_bounds_table.py`, `ad_qsp/e2c_extreme_vpops.py`, `diagnostics/cap_only_bounds.py` | `results/ad_qsp/e2/e2d_bounds_E_one.jsonl`, `e2d_bounds_E_two.jsonl`, `e2c_extreme_weights.npz`, `results/diagnostics/cap_only_bounds.json`, AD pool |
| Section 3, simulation study | `calibration/s3_a_conformal_sim.py`, `calibration/s3_b_inference_sim.py`, `extensions/d/` | `results/calibration/s3_a_conformal_sim.json`, `s3_b_inference_sim.json`, `results/extensions/d/results.json` |
| Section 4.1, alirocumab | `calibration/s3_a_real_calib.py`, `s3_a_tipping.py`, `s3_c_hierarchical.py`, `s3_d_extended.py`, `s3_d3_msc.py`, `s3_e_struct_pert.py`, `s3_e3_alt_reference.py`; `checks/b1_oos_comparison.py`, `b2_design_replay.py`; `extensions/a`, `c`, `e` | `results/calibration/`, `results/checks/`, `results/extensions/a`, `c`, `e`, `results/diagnostics/struct_shift_summary.json` |
| Section 4.2, atopic dermatitis | `ad_qsp/e1_reproduce.py`, `e2a_headline_bounds.py`, `e2c_extreme_vpops.py`, `e2d_bounds_table.py`, `e4a_comparators.py`, `e8_design.py`; `checks/b34_ad_checks.py`; `diagnostics/headline_cap_only.py`; `extensions/b`, `g` | `results/ad_qsp/`, `results/checks/b3b_strict.json`, `b4b_restarts_100k.json`, `b34_ad_checks.md`, `results/diagnostics/headline_cap_only.json`, `results/extensions/b`, `g` |
| Every number in the text | see `results/number_sources.tsv` | as listed there |

The AD calibration targets and their tolerances are in `data/ad_qsp/reference/tolerance_E.json` (written by `ad_qsp/make_tolerance_table.py`). The alirocumab trial summaries are in `data/pcsk9/arm_data_ldl.csv` (the six trials of the original model) and `data/pcsk9/arm_data_ldl_ext.csv` (the other trials, read from the ClinicalTrials.gov records by `calibration/build_arm_data_ldl_ext.py`).

## Software

All results were computed on macOS (arm64) with Python 3.12.7 and these packages:

| Package | Version | Use |
|---|---|---|
| numpy | 1.26.4 | all scripts |
| scipy | 1.13.1 | linear programs (HiGHS through `scipy.optimize.linprog`), ODE solvers, distributions |
| numba | 0.60.0 | simulation of the PK/PD and QSP models |
| matplotlib | 3.9.2 | figures |
| Pillow | 10.4.0 | reading the published figure in `extensions/g/g_fig3a_digitize.py` only |

The interior-point solver (`code/ad_qsp/ipmlp.py`) and the dual solver (`code/calibration/dualbound.py`) are part of this archive.

## Reproduction

Run every command from the archive root. Each script finds its inputs and writes its outputs through `code/paths.py`. Set the number of threads before running:

```
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=2
export VPOP_PROCS=4      # worker processes for the AD bound batches
```

The scripts that summarize stored results, and `make_figures.py`, need only the files in this repository and, for Figure 5 and two diagnostics, the AD pool. The scripts that compute bounds need the pools. Scripts that write a `.partial` file resume from it when restarted.

1. Pools (or download them from release v1.0.0, see above):

```
python3 -I code/ad_qsp/run_cohort.py --spec pub --n 100000 --seed 1 --repo code/third_party/AD_QSP_model --out pools/ad_qsp/cohort_pub_n100000_s1.npz
python3 -I code/ad_qsp/run_cohort.py --spec pubwide --widen "<params>" --pad 1.0 --n 100000 --seed 1 --repo code/third_party/AD_QSP_model --out pools/ad_qsp/cohort_pubwide_<TAG>_n100000_s1.npz
python3 -I code/pcsk9/run_pcsk9_cohort.py 100000 1 pools/pcsk9/pcsk9_pub_n100000_s1.npz
```

The eight widened AD pools use these `<TAG>` and `<params>` pairs: IL4 `b1,b7,k10`; IL13 `b2,b8`; IL31 `b5,d2`; TSLP `k25`; OX40L `b9`; IL22 `k2,b4,d6`; IL17 `b3,d5`; IFNg `d7,k9`. The four alternative-model pools are written by `s3_e3_alt_reference.py` in step 3.

2. AD model:

```
python3 -I code/ad_qsp/e1_reproduce.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e1
python3 -I code/ad_qsp/make_tolerance_table.py pools/ad_qsp/cohort_pub_n100000_s1.npz
python3 -I code/ad_qsp/e2a_headline_bounds.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2
python3 -I code/ad_qsp/e2a_headline_bounds.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2 30000
python3 -I code/ad_qsp/e2b_lodo.py wide results/ad_qsp/e2 30000
python3 -I code/ad_qsp/e2c_extreme_vpops.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2
python3 -I code/ad_qsp/e2d_bounds_table.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2 --mode two --cset E
python3 -I code/ad_qsp/e2d_bounds_table.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2 --mode one --cset E
python3 -I code/ad_qsp/e2d_bounds_table.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2 --mode one --cset S8
python3 -I code/ad_qsp/e4a_comparators.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e4 30000 200
python3 -I code/ad_qsp/e8_design.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e8 30000 2.0
python3 -I code/checks/b34_ad_checks.py b4a
python3 -I code/checks/b34_ad_checks.py b3a b3b b4b
python3 -I code/checks/b34_report.py
```

`make_tolerance_table.py` overwrites `data/ad_qsp/reference/tolerance_E.json` with an identical file.

3. Alirocumab model (P = `pools/pcsk9/pcsk9_pub_n100000_s1.npz`):

```
python3 -I code/calibration/build_arm_data_ldl_ext.py <new file>.csv
python3 -I code/calibration/s3_a_conformal_sim.py P results/calibration 200 6
python3 -I code/calibration/s3_b_inference_sim.py P results/calibration 500 8
python3 -I code/calibration/s3_c_hierarchical.py P results/calibration 30000 1.96
python3 -I code/calibration/s3_a_real_calib.py P results/calibration 30000
python3 -I code/calibration/s3_d_extended.py P results/calibration 30000
python3 -I code/calibration/s3_e3_alt_reference.py results/calibration 30000 2
python3 -I code/calibration/s3_a_tipping.py P results/calibration 30000
python3 -I code/calibration/s3_d3_msc.py P results/calibration 30000
python3 -I code/calibration/s3_e_struct_pert.py results/calibration 20000 6
python3 -I code/checks/b1_oos_comparison.py
python3 -I code/checks/b2_design_replay.py
python3 -I code/checks/b5_ghat_sensitivity.py
```

`build_arm_data_ldl_ext.py` refuses to overwrite an existing file. Give it a new file name and compare the output with `data/pcsk9/arm_data_ldl_ext.csv`. `s3_d3_msc.py` adds the MSC14864 result to `s3_d_extended.json` and must run after `s3_d_extended.py`.

4. Additional analyses (each folder in order):

```
python3 -I code/extensions/a/a_design_corr.py && python3 -I code/extensions/a/a_report.py
python3 -I code/extensions/b/b_design_3worlds.py && python3 -I code/extensions/b/b_make_results.py
python3 -I code/extensions/c/c_twolevel.py && python3 -I code/extensions/c/c_e11.py && python3 -I code/extensions/c/check_upper_cvar.py && python3 -I code/extensions/c/c_summarize.py
python3 -I code/extensions/d/d_sim.py 200 200 100 200 && python3 -I code/extensions/d/d_summarize.py
python3 -I code/extensions/e/e1_struct_pert_g5.py && python3 -I code/extensions/e/e2_pool100k.py && python3 -I code/extensions/e/e_results.py
python3 -I code/extensions/g/g_fig3a_digitize.py && python3 -I code/extensions/g/g_pool_free_tol.py && python3 -I code/extensions/g/g_make_results.py
```

`g_fig3a_digitize.py` reads Figure 3 of the medRxiv preprint of the AD model (medRxiv 2021.02.08.21251317, version 2), which is not redistributed here. Save it as `data/ad_qsp/source_figures/medrxiv_F3.large.jpg` to rerun this step. Its readings are in `results/extensions/g/g_fig3a_readings.json`.

5. Diagnostics and figures:

```
python3 -I code/diagnostics/sim_band_mcse.py
python3 -I code/diagnostics/struct_shift_summary.py
python3 -I code/diagnostics/cap_only_bounds.py
python3 -I code/diagnostics/headline_cap_only.py
python3 -I code/figures/make_figures.py
```

### Amount of computation

The size of each computation is given by the pool and the number of optimizations, as recorded in the result files.

| Step | Pool | Optimizations |
|---|---|---|
| `e2a_headline_bounds.py` | 100,000 AD patients (and the first 30,000) | 350 linear programs per pool size |
| `e2d_bounds_table.py` | 100,000 AD patients | 372 linear programs per run (two-sided E, one-sided E, one-sided S8) |
| `e2b_lodo.py wide` | first 30,000 of each of 8 widened pools | 270 linear programs |
| `b34_ad_checks.py` | 100,000 AD patients; first 30,000 of the widened pools for B3a | 108 (B3a), 16 (B3b) and 204 (B4b) optimizations |
| `e8_design.py` | first 30,000 AD patients | 75 candidate data items |
| `s3_a_conformal_sim.py` | first 20,000 alirocumab patients | 3 scenarios × 200 replicates × 6 problems × 11 values of the limit, each with a lower and an upper bound (79,200 bounds) |
| `d_sim.py` | first 20,000 alirocumab patients | 200, 200, 100 and 200 replicates of variants v1 to v4 |
| `s3_a_real_calib.py` | first 30,000 alirocumab patients | 5 problems, each over the grid of limits |
| `c_twolevel.py` | first 30,000 alirocumab patients | 824 cached solver results (`results/extensions/c/cache/c_cache.json`) |
| `s3_e_struct_pert.py`, `e1_struct_pert_g5.py` | 20,000 alirocumab patients re-simulated per change | 33 and 36 model variants |
| `run_cohort.py`, `run_pcsk9_cohort.py` | 100,000 patients per pool | one ODE solve per patient and regimen (46 scenarios in the AD model, 19 regimens in the alirocumab model) |

The summary scripts (`b1_oos_comparison.py`, `b5_ghat_sensitivity.py`, `b34_report.py`, the `*_report.py`, `*_results.py` and `*_summarize.py` scripts, the diagnostics and `make_figures.py`) read stored results and solve no optimization, apart from the small linear programs of the toy model in Figure 1.

## Licenses

The code in this archive is released under the MIT License (`LICENSE`). The data and result files (`data/`, `results/`, `figures/`, `supplementary_tables/`, and the virtual patient pools) are released under the Creative Commons Attribution 4.0 International License (CC BY 4.0). The files in `code/third_party/AD_QSP_model/` are the public code of Miyano et al. and keep their own MIT License (Copyright (c) 2021 Takuya Miyano). `code/ad_qsp/adqsp.py` is an independent implementation of that model. The alirocumab model in `code/pcsk9/pcsk9_model.py` was implemented from the published equations and parameter tables of Nolain et al. (Eur J Drug Metab Pharmacokinet 2022;47:789-802). The ClinicalTrials.gov records in `data/pcsk9/ctgov/` are public registry records, kept unchanged.

## Citation

Please cite the article (see `CITATION.cff`). To cite this archive, use its Zenodo DOI, https://doi.org/10.5281/zenodo.25308063.
