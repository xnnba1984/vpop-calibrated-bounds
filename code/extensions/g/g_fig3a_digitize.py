# -*- coding: utf-8 -*-
"""
Additional analysis g: read the reference values and the original model's simulated values (mean and SD) of the
13 baseline factors from Figure 3a of the AD model's medRxiv preprint (Miyano et al., v2).

In that figure the reference values (striped bars) are measurements from observational studies, the simulated
values (solid orange bars) are steady-state levels of 1,000 virtual patients, and the error bars are SDs. The
fit errors of the original study on the baseline targets give a model-error term δ that does not depend on our
pool. Method: (1) axis: the two vertical frame lines are 0 and 70, plus the light-grey grid lines every 5 units;
a least-squares line maps pixels to values; (2) each factor occupies one band, reference bar above, simulated
bar below; the bar end is found by tracing the bar to the right; (3) the error-bar cap is the rightmost dark
vertical line in the band after the bar end; SD = cap − bar end; (4) the readings are checked against the known
reference values (means and %CV of supplement Table S2).
Inputs: data/ad_qsp/source_figures/medrxiv_F3.large.jpg (Figure 3 of the preprint; not redistributed, obtain it
from medRxiv 2021.02.08.21251317 v2) and data/ad_qsp/reference/reference_baseline.csv.
Output: results/extensions/g/g_fig3a_readings.json.
Run from the archive root:
  python3 -I code/extensions/g/g_fig3a_digitize.py
"""
import json
import os

import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
IMG = os.path.join(paths.DATA, "ad_qsp", "source_figures", "medrxiv_F3.large.jpg")  # Figure 3 of the medRxiv preprint of the AD model (not redistributed)
REF = os.path.join(paths.DATA_AD_REF, "reference_baseline.csv")
FACTORS = ["EASI", "Th1", "Th2", "Th17", "Th22", "IL4", "IL13", "IL17", "IL22", "IL31", "IFNg", "TSLP", "OX40L"]


def main():
    im = np.asarray(Image.open(IMG)).astype(int)
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    # ---- 1. axis
    dark = (R < 90) & (G < 90) & (B < 90)
    cols = dark[80:395].sum(0)
    frame = [x for x in range(im.shape[1]) if cols[x] > 150]
    xl, xr = frame[0], frame[-1]
    rows = dark[:, xl + 2:xr - 2].sum(1)
    yframe = [y for y in range(400) if rows[y] > 0.8 * (xr - xl)]
    yt, yb = yframe[0], yframe[-1]
    gray = (np.abs(R - G) < 12) & (np.abs(G - B) < 12) & (R > 150) & (R < 235)
    gc = gray[yt + 2:yb - 2].sum(0)
    cand = [x for x in range(xl + 5, xr - 5) if gc[x] > 120]
    grid = []                                   # merge adjacent pixels into one line and take the weighted centre
    for x in cand:
        if grid and x - grid[-1][-1] <= 1:
            grid[-1].append(x)
        else:
            grid.append([x])
    gx = [float(np.average(g_, weights=gc[g_])) for g_ in grid]
    vals = [5.0 * (k + 1) for k in range(len(gx))]
    X = np.array([xl] + gx + [xr], dtype=float); V = np.array([0.0] + vals + [70.0])
    slope, icpt = np.polyfit(X, V, 1)
    resid_px = (V - (slope * X + icpt)) / slope
    tox = lambda x: slope * x + icpt              # noqa: E731
    # ---- 2. rows: the orange simulated bar locates each factor's simulated band; the reference band lies above it (same height, one row apart)
    S = R + G + B
    orange = (R - B > 60) & (R > 150)
    gridcols = set()
    for g_ in gx:
        gridcols.update(range(int(round(g_)) - 1, int(round(g_)) + 2))
    band_h = (yb - yt) / 13.0
    out = []
    ref = {}
    for line in open(REF, encoding="utf-8").read().strip().splitlines()[1:]:
        f, m, cv = line.split(",")[:3]
        ref[f] = (float(m), float(cv) / 100.0)

    def whisker_cap(a0, a1, x_e):
        """Follow the error bar to the right to its cap: the error bar is a thin dark line in the middle of the band; the cap is a dark vertical line spanning at least 3 rows of the band."""
        mid = range(a0 + 1, a1)
        x = x_e + 1
        miss = 0
        last = None
        while x < xr - 2 and miss < 3:
            if any(S[y, x] < 500 for y in mid):
                last, miss = x, 0
            else:
                miss += 1
            x += 1
        if last is None:
            return None
        capcols = []                       # cap: consecutive columns ending at the error-bar end with at least 3 dark rows in the band
        xx = last
        while xx > x_e and sum(S[y, xx] < 500 for y in range(a0, a1 + 1)) >= 3:
            capcols.append(xx)
            xx -= 1
        return float(np.mean(capcols)) if capcols else float(last)

    for k, f in enumerate(FACTORS):
        y0, y1 = int(yt + k * band_h), int(yt + (k + 1) * band_h)
        oc = orange[y0:y1, xl + 3:xl + 12].sum(1)
        sim_rows = [y0 + i for i in range(len(oc)) if oc[i] >= 5]
        s0, s1 = min(sim_rows), max(sim_rows)
        r1 = s0 - 2
        r0 = r1 - (s1 - s0)
        res = dict(factor=f, ref_rows=[r0, r1], sim_rows=[s0, s1])
        # simulated bar end: last column with at least 3 orange rows
        ocnt = orange[s0:s1 + 1, :].sum(0)
        x = xl + 3
        while x < xr - 3 and ocnt[x + 1] >= 3:
            x += 1
        sim_end = x + 0.5
        # reference bar end: the striped bar's top and bottom borders are light-blue lines (R − B < −12); follow them right until they end (stop after 2 empty columns)
        blu = (R - B < -12) & (S < 640)
        cnts = {y: int(blu[y, xl + 5:xl + 30].sum()) for y in range(r0 - 1, r1 + 2)}
        mx = max(cnts.values())
        mid = (r0 + r1) / 2.0
        # light-blue pixels sit on the borders and stripes; the error bar in the middle rows is also bluish near its start (compression), so rows within 1 of the centre line are excluded
        rows_b = [y for y, c in cnts.items() if c >= 0.6 * mx and abs(y - mid) > 1.0]
        inside = lambda xx: any(blu[y, xx] for y in rows_b)  # noqa: E731
        x = xl + 5
        while x < xr - 3:
            if not inside(x + 1) and not inside(x + 2):
                break
            x += 1
        ref_end = x + 0.5
        for tag, (a0, a1), x_e in (("ref", (r0, r1), ref_end), ("sim", (s0, s1), sim_end)):
            cap = whisker_cap(a0, a1, int(np.floor(x_e)))
            res[f"{tag}_mean"] = float(tox(x_e))
            res[f"{tag}_cap"] = float(tox(cap)) if cap is not None else None
            res[f"{tag}_sd"] = float(tox(cap) - tox(x_e)) if cap is not None else None
        u, v = ref[f]
        res["table_S2_mean"] = u; res["table_S2_sd"] = u * v
        res["ref_mean_read_err"] = res["ref_mean"] - u
        res["ref_sd_read_err"] = (res["ref_sd"] - u * v) if res["ref_sd"] is not None else None
        out.append(res)
    js = dict(source="Miyano et al. medRxiv 2021.02.08.21251317 v2, Figure 3a (file medrxiv_F3.large.jpg)",
              script="g_fig3a_digitize.py", axis=dict(x0_px=xl, x70_px=xr, grid_px=gx, units_per_px=slope,
                                                      fit_resid_px_max=float(np.max(np.abs(resid_px)))),
              frame_y=[yt, yb], factors=out)
    # ---- reading check
    em = np.array([r["ref_mean_read_err"] for r in out])
    es = np.array([r["ref_sd_read_err"] for r in out if r["ref_sd_read_err"] is not None])
    js["check"] = dict(ref_mean_abs_err_max=float(np.max(np.abs(em))), ref_mean_abs_err_median=float(np.median(np.abs(em))),
                       ref_sd_abs_err_max=float(np.max(np.abs(es))), ref_sd_abs_err_median=float(np.median(np.abs(es))),
                       px_in_units=float(slope))
    json.dump(js, open(paths.ext("g", "g_fig3a_readings.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"axis: 0 at x={xl}, 70 at x={xr}, {slope:.4f} per pixel, largest grid-line fit residual {np.max(np.abs(resid_px)):.2f} px")
    print("factor | reference mean read/Table S2 | reference SD read/Table S2 | simulated mean | simulated SD")
    for r in out:
        fm = lambda v: "  none" if v is None else f"{v:6.2f}"  # noqa: E731
        print(f"{r['factor']:6s} | {fm(r['ref_mean'])} / {r['table_S2_mean']:5.2f} | {fm(r['ref_sd'])} / {r['table_S2_sd']:5.2f} | "
              f"{fm(r['sim_mean'])} | {fm(r['sim_sd'])}   rows {r['ref_rows']} {r['sim_rows']}")
    print(js["check"])


if __name__ == "__main__":
    main()
