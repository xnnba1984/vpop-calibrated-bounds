#!/usr/bin/env python3
"""Figures 1-5 of the paper "Calibrated Bounds for Virtual Population Predictions in Model-Informed Drug Development".

Reads existing result files only. The one new computation is the toy model of Figure 1 (small linear programs).
Figure 5 (panels b and c) re-evaluates the saved extreme weights on the 100,000-patient atopic dermatitis cohort (no solver).

Run from the archive root:
  python3 -I code/figures/make_figures.py            # all figures
  python3 -I code/figures/make_figures.py 1 3        # selected figures
Outputs in figures/: figN.png (600 dpi), figN.tiff (800 dpi, LZW),
figN.pdf (vector), and figure_numbers.json (every number a caption or the text quotes from a figure).
Text in every figure is 6.5 to 9.5 pt at the printed width (6.6 in). Colours: slots 1-3 of the validated reference
palette (blue, orange, aqua), slot 4 (yellow) only with a distinct marker; black and grey for observed and reference
values; every series also differs by marker or line style.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import json
import re
import sys

import numpy as np
import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))  # archive code/ folder
import paths  # noqa: E402
AN = paths.RES_CHECKS
FIG = paths.FIGURES
os.makedirs(FIG, exist_ok=True)

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2, GRID, LIGHT = "#191919", "#666666", "#dddddd", "#bfbfbf"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.default": "regular",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.2, "axes.edgecolor": INK2, "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "axes.labelcolor": INK, "text.color": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.titlelocation": "left",
})

G, GS, LAM = "\u0393", "\u0393*", "\u039b"   # plain glyphs; the hat symbol of the text is written out as "largest \u0393*"
G0, GB = r"$\Gamma_{0}$", r"$\Gamma_{B}$"


def jload(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def letters(fig, axes, labels="abcdef", same_y=False):
    """Bold panel letters at the left edge of each panel's full extent (tick labels and axis label included).
    With same_y, all letters sit at the height of the tallest panel in the row."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    ytop = max(inv.transform((0, ax.get_window_extent(r).y1))[1] for ax in axes)
    for ax, s in zip(axes, labels):
        x0 = inv.transform((ax.get_tightbbox(r).x0, 0))[0]
        y1 = ytop if same_y else inv.transform((0, ax.get_window_extent(r).y1))[1]
        fig.text(x0, y1 + 0.012, s, fontsize=9.5, fontweight="bold", ha="left", va="bottom")


def grid(ax, axis="x"):
    ax.grid(axis=axis, color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def logx(ax, ticks):
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.set_xticklabels([("%g" % v) for v in ticks])
    ax.minorticks_off()


def save(fig, name):
    fig.savefig(os.path.join(FIG, f"{name}.png"), dpi=600, bbox_inches="tight", pad_inches=0.03,
                metadata={"Software": None})
    fig.savefig(os.path.join(FIG, f"{name}.pdf"), bbox_inches="tight", pad_inches=0.03,
                metadata={"Creator": None, "Producer": None, "CreationDate": None})
    fig.savefig(os.path.join(FIG, f"{name}.tiff"), dpi=800, bbox_inches="tight", pad_inches=0.03,
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("saved", name)


def bkey(bnd, g):
    for k in bnd:
        if abs(float(k) - g) < 1e-9:
            return bnd[k]
    raise KeyError(g)


def gstar(bnd, obs, se, crit):
    """Smallest grid value from which every larger grid value meets the criterion (inside or compatible).
    Infeasible (NaN) bounds count as not meeting it. Returns inf when even the largest grid value fails."""
    gs = sorted(float(k) for k in bnd)
    ok = []
    for g in gs:
        lo, hi = bkey(bnd, g)[:2]
        if crit == "inside":
            ok.append(bool(lo <= obs <= hi))
        else:
            ok.append(bool(lo <= obs + 1.96 * se and hi >= obs - 1.96 * se))
    best = None
    for i in range(len(gs) - 1, -1, -1):
        if ok[i]:
            best = gs[i]
        else:
            break
    return best if best is not None else float("inf")


# ----------------------------------------------------------------------------------------------- Figure 1 (toy model)
TOY = dict(N=5000, seed=20261206, k0=0.35, ec0=0.6, tau_tested=2.0, tau_new=4.0, se=2.0,
           grid=[1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0],
           betas=[(0.2, 0.3), (-0.4, 0.5), (0.5, -0.4), (0.25, 0.7), (-0.6, -0.5)], beta_new=(0.3, 0.45))


def fig1():
    c = TOY
    rng = np.random.default_rng(c["seed"])
    N = c["N"]
    th = rng.standard_normal((N, 2))                      # th1: log potency, th2: log elimination rate
    k = c["k0"] * np.exp(0.5 * th[:, 1])
    ec50 = c["ec0"] * np.exp(0.5 * th[:, 0])

    def resp(tau):
        conc = np.exp(-k * tau) / (1 - np.exp(-k * tau))  # steady-state trough concentration after unit doses
        return 100 * conc / (conc + ec50)

    g, h = resp(c["tau_tested"]), resp(c["tau_new"])
    tol = 1.96 * c["se"]

    def bounds(y, gam):
        res = []
        for sgn in (1, -1):
            r = linprog(sgn * h, A_ub=np.vstack([g, -g]), b_ub=[y + tol, -(y - tol)], A_eq=np.ones((1, N)),
                        b_eq=[1.0], bounds=(0, gam / N), method="highs")
            res.append((sgn * r.fun, r.x) if r.status == 0 else (np.nan, None))
        return res

    def problem(beta, seed):
        r2 = np.random.default_rng(seed)
        wt = np.exp(th @ np.asarray(beta))
        wt /= wt.sum()
        return float(wt @ g + r2.normal(0, c["se"])), float(wt @ h + r2.normal(0, c["se"]))

    probs = []
    for i, b in enumerate(c["betas"]):
        y, Y = problem(b, 100 + i)
        path = {gm: bounds(y, gm) for gm in c["grid"]}
        bnd = {str(gm): (path[gm][0][0], path[gm][1][0]) for gm in c["grid"]}
        probs.append(dict(y=y, Y=Y, path=path, bnd=bnd, gstar=gstar(bnd, Y, 0.0, "inside")))
    ghat = max(p["gstar"] for p in probs)
    ynew, Ynew = problem(c["beta_new"], 200)
    (lo_n, _), (hi_n, _) = bounds(ynew, ghat)

    order = sorted(range(len(probs)), key=lambda i: probs[i]["gstar"])
    ex = probs[order[len(order) // 2]]                     # example problem: median limit needed
    fig = plt.figure(figsize=(6.6, 2.4))
    gsp = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.95], wspace=0.55)
    ax1, ax2, ax3 = (fig.add_subplot(gsp[0, i]) for i in range(3))

    # (a) two populations that fit the tested regimen equally well, Gamma = 2
    (lo2, wlo), (hi2, whi) = ex["path"][2.0]
    bins = np.linspace(-3.0, 3.0, 25)
    for w, col, ls, lab in ((np.full(N, 1.0 / N), INK2, (0, (3, 1.5)), "Reference population"),
                            (wlo, BLUE, "-", f"Lower extreme ({lo2:.0f}%)"),
                            (whi, ORANGE, "-", f"Upper extreme ({hi2:.0f}%)")):
        hist, edges = np.histogram(th[:, 1], bins=bins, weights=w)
        ax1.stairs(hist / np.diff(edges), edges, color=col, lw=1.0, ls=ls, label=lab)
    ax1.set_xlabel("Standardized log elimination rate")
    ax1.set_ylabel("Density")
    ax1.set_xlim(-3.0, 3.0)
    ax1.set_ylim(0, 1.0)
    ax1.legend(loc="upper left", handlelength=1.6, borderaxespad=0.0, fontsize=6.8)

    # (b) bounds widen with the limit; the outcome observed later enters at the needed limit
    gs = np.array(c["grid"])
    los = np.array([ex["path"][gm][0][0] for gm in c["grid"]])
    his = np.array([ex["path"][gm][1][0] for gm in c["grid"]])
    okm = ~np.isnan(los)
    ax2.fill_between(gs[okm], los[okm], his[okm], color=BLUE, alpha=0.18, lw=0)
    ax2.plot(gs[okm], los[okm], color=BLUE, lw=1.1)
    ax2.plot(gs[okm], his[okm], color=BLUE, lw=1.1)
    ax2.axhline(ex["Y"], color=INK, lw=0.9, ls=(0, (4, 2)))
    ax2.text(5.0, ex["Y"] + 0.5, "outcome observed later", ha="right", va="bottom", fontsize=6.8)
    ax2.axvline(ex["gstar"], color=INK2, lw=0.8, ls=":")
    logx(ax2, [1, 1.5, 2, 3, 5])
    ax2.set_xlim(0.95, 5.3)
    yl = ax2.get_ylim()
    ax2.text(ex["gstar"] * 1.04, yl[0] + 0.05 * (yl[1] - yl[0]), f"{GS} = {ex['gstar']:g}", fontsize=7, va="bottom")
    ax2.set_xlabel(f"Deviation limit {G}")
    ax2.set_ylabel("Response to untested regimen (%)")
    grid(ax2, "y")

    # (c) calibration across past problems; the new problem takes the largest needed limit
    K = len(probs)
    ys = np.arange(K)[::-1] + 1.0
    for yv, p in zip(ys, probs):
        ax3.plot([1.0, p["gstar"]], [yv, yv], color=LIGHT, lw=1.0)
        ax3.plot(p["gstar"], yv, "o", ms=4.5, color=INK, mec="white", mew=0.6)
    ax3.axvline(ghat, color=BLUE, lw=1.1)
    ax3.plot(ghat, 0, "s", ms=4.5, color=BLUE)
    ax3.text(ghat * 1.06, 0, f"uses the largest {GS}", fontsize=7, va="center")
    ax3.set_yticks(list(ys) + [0])
    ax3.set_yticklabels([f"Problem {i + 1}" for i in range(K)] + ["New problem"])
    logx(ax3, [1, 1.5, 2, 3, 5])
    ax3.set_xlim(0.95, 5.3)
    ax3.set_ylim(-0.7, K + 0.6)
    ax3.set_xlabel(f"Limit {GS} needed")
    grid(ax3, "x")
    fig.subplots_adjust(left=0.07, right=0.99, bottom=0.2, top=0.9)
    letters(fig, [ax1, ax2, ax3])
    save(fig, "fig1")
    return dict(gstars=[p["gstar"] for p in probs], ghat=ghat, new_bound=[lo_n, hi_n], new_obs=Ynew,
                new_inside=bool(lo_n <= Ynew <= hi_n), example=dict(y_tested=ex["y"], lo_g2=lo2, hi_g2=hi2,
                                                                     outcome=ex["Y"], gstar=ex["gstar"]),
                min_feasible=float(gs[okm][0]))


# ----------------------------------------------------------------------------------------------- Figure 2
PROB_EN = {"DFI11565": "DFI11565 (three Q2W arms)", "CL-1003": "CL-1003 (one Q2W arm)",
           "CHOICE I statin stratum": "CHOICE I, statin stratum", "CHOICE I no-statin stratum": "CHOICE I, no-statin stratum",
           "CHOICE II": "CHOICE II"}


def fig2():
    d = jload(os.path.join(paths.RES_CAL, "s3_a_real_calib.json"))
    dx = jload(os.path.join(paths.RES_CAL, "s3_d_extended.json"))
    item = d["problems"]["DFI11565"]["items"][1]
    assert item["label"].startswith("DFI11565|300mg_Q4W")
    bnd = item["bnd"]
    gs = sorted(float(k) for k in bnd)
    lo = np.array([bkey(bnd, g)[0] for g in gs])
    hi = np.array([bkey(bnd, g)[1] for g in gs])
    gin = gstar(bnd, item["obs"], item["se"], "inside")
    assert abs(gin - 5.0) < 1e-9, gin

    rows = []
    for key, lab in PROB_EN.items():
        pr = d["problems"][key]
        gi = max(gstar(it["bnd"], it["obs"], it["se"], "inside") for it in pr["items"])
        gc = max(gstar(it["bnd"], it["obs"], it["se"], "compatible") for it in pr["items"])
        assert abs(gi - pr["gstar_in"]) < 1e-9 and abs(gc - pr["gstar_comp"]) < 1e-9, (key, gi, gc)
        rows.append((lab, gi, gc))
    nip = [dx["D1"][k] for k in ("0|trough", "0|avg10_12")]
    gi_n = max(gstar(it["bnd"], it["obs"], it["se"], "inside") for it in nip)
    gc_n = max(gstar(it["bnd"], it["obs"], it["se"], "compatible") for it in nip)
    ghat_in = max(r[1] for r in rows)
    ghat_c = max(r[2] for r in rows)

    fig = plt.figure(figsize=(6.6, 2.7))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.2], wspace=0.75)
    ax1, ax2 = fig.add_subplot(gsp[0, 0]), fig.add_subplot(gsp[0, 1])
    obs, se = item["obs"], item["se"]
    ax1.axhspan(obs - 1.96 * se, obs + 1.96 * se, color=INK, alpha=0.07, lw=0)
    ax1.fill_between(gs, lo, hi, color=BLUE, alpha=0.18, lw=0)
    ax1.plot(gs, lo, color=BLUE, lw=1.1)
    ax1.plot(gs, hi, color=BLUE, lw=1.1)
    ax1.axhline(obs, color=INK, lw=0.9, ls=(0, (4, 2)))
    ax1.text(1.03, obs + 0.6, "observed (95% CI)", fontsize=7, va="bottom")
    ax1.axvline(gin, color=INK2, lw=0.8, ls=":")
    ax1.text(gin * 1.05, -73.5, f"{GS} = 5", fontsize=7, ha="left")
    logx(ax1, [1, 1.5, 2, 3, 5, 10, 20])
    ax1.set_ylim(-75, -40)
    ax1.set_xlabel(f"Deviation limit {G}")
    ax1.set_ylabel("LDL-C change, 300 mg Q4W (%)")
    grid(ax1, "y")

    labs = [r[0] for r in rows] + ["NIPPON (new problem)"]
    gi_all = [r[1] for r in rows] + [gi_n]
    gc_all = [r[2] for r in rows] + [gc_n]
    yy = np.arange(len(labs))[::-1].astype(float)
    yy[-1] -= 0.6
    for y, a, b in zip(yy, gi_all, gc_all):
        ax2.plot([min(a, b), max(a, b)], [y, y], color=LIGHT, lw=1.0)
        ax2.plot(a, y, "o", ms=5, color=BLUE, mec="white", mew=0.6, zorder=4)
        ax2.plot(b, y, "o", ms=5, mfc="white", mec=INK2, mew=1.0, zorder=4)
    ax2.axvline(ghat_in, color=BLUE, lw=1.0)
    ax2.axvline(ghat_c, color=INK2, lw=0.9, ls=(0, (3, 2)))
    ax2.axhline((yy[-2] + yy[-1]) / 2, color=GRID, lw=0.6)
    ax2.set_yticks(yy)
    ax2.set_yticklabels(labs)
    logx(ax2, [1, 1.25, 1.5, 2, 3, 5])
    ax2.set_xlim(0.9, 6.5)
    ax2.set_ylim(yy[-1] - 0.6, yy[0] + 0.6)
    ax2.set_xlabel(f"Limit {GS} needed by each extrapolation problem")
    h = [Line2D([], [], marker="o", ls="", color=BLUE, mec="white", ms=5, label="Observed estimate inside"),
         Line2D([], [], marker="o", ls="", mfc="white", mec=INK2, ms=5, label="Bounds meet its 95% CI"),
         Line2D([], [], color=BLUE, lw=1.0, label=f"Largest {GS}, inside criterion"),
         Line2D([], [], color=INK2, lw=0.9, ls=(0, (3, 2)), label=f"Largest {GS}, compatible criterion")]
    ax2.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=1.0,
               handletextpad=0.4, handlelength=1.6)
    grid(ax2, "x")
    fig.subplots_adjust(left=0.09, right=0.99, bottom=0.17, top=0.83)
    letters(fig, [ax1, ax2])
    save(fig, "fig2")
    return dict(problem_gstar=rows, nippon=(gi_n, gc_n), ghat=(ghat_in, ghat_c), dfi300=dict(obs=obs, se=se))


# ----------------------------------------------------------------------------------------------- Figure 3
NICE = {
    "DFI11565|200mg_Q4W_statin|w12|trough": "DFI11565  200 mg Q4W",
    "DFI11565|300mg_Q4W_statin|w12|trough": "DFI11565  300 mg Q4W",
    "CL-1003|150mg_Q4W_statin|w12|trough": "CL-1003  150 mg Q4W",
    "CL-1003|200mg_Q4W_statin|w12|trough": "CL-1003  200 mg Q4W",
    "CL-1003|300mg_Q4W_statin|w12|trough": "CL-1003  300 mg Q4W",
    "CHOICE I|300mg_Q4W_statin|w12|trough": "CHOICE I statin  300 mg Q4W",
    "CHOICE I|300mg_Q4W_nostatin|w12|trough": "CHOICE I no statin  300 mg Q4W",
    "CHOICE II|150mg_Q4W_nostatin|w12|trough": "CHOICE II  150 mg Q4W, week 12",
    "CHOICE II|150mg_Q4W_nostatin|w12|avg9to12": "CHOICE II  150 mg Q4W, mean of weeks 9 to 12",
    "NIPPON|150mg_Q4W_nostatin|w12|trough": "NIPPON  150 mg Q4W, week 12",
    "NIPPON|150mg_Q4W_nostatin|w12|avg10_12": "NIPPON  150 mg Q4W, mean of weeks 10 and 12",
    "MSC14864|300mg_Q4W_statin|w12|trough": "MSC14864  300 mg Q4W",
}


def c_twolevel():
    """Additional analysis c: the two-level model at the pair calibrated by Proposition 3."""
    cr = jload(paths.ext("c", "results.json"))
    ghat = tuple(cr["prop3_calibrated_pair"]["gamma_hat"])
    key = f"({ghat[0]:g},{ghat[1]:g})"
    items = {}
    for tg, blk in (("NIPPON", "new_trial_NIPPON"), ("MSC14864", "new_trial_MSC14864")):
        for it in cr[blk][key]["items"]:
            items[f"{tg}|{it['label'].split('|')[3]}"] = it
    return ghat, items


def fig3():
    d = jload(os.path.join(AN, "b1_oos_comparison.json"))
    outs = {o["label"]: dict(o) for o in d["outcomes"]}
    assert set(outs) == set(NICE), set(outs) ^ set(NICE)
    # MSC14864 at the calibrated pair of the two-level model in place of Gamma_0 = Gamma_B = 1.5
    ghat, citems = c_twolevel()
    it = citems["MSC14864|trough"]
    m = outs[it["label"]]
    assert abs(m["obs"] - it["obs"]) < 1e-9 and abs(m["se"] - it["se"]) < 1e-9 and "Γ0 = ΓB = 1.5" in m["rule"]
    m["lo"], m["hi"] = it["lo"], it["hi"]
    m["rule"] = f"two-level model (Γ0, ΓB) = ({ghat[0]:g},{ghat[1]:g}), calibrated by Proposition 3"
    never = [k for k in NICE if not k.startswith(("DFI11565", "CL-1003"))]
    used = [k for k in NICE if k.startswith(("DFI11565", "CL-1003"))]
    order = never + used
    fig, ax = plt.subplots(figsize=(6.6, 4.5))
    y = 0.0
    ypos = {}
    for k in order:
        if k == used[0]:
            y -= 1.0
        ypos[k] = y
        y -= 1.0
    inside = {}
    for k in order:
        o = outs[k]
        yv = ypos[k]
        ax.plot([o["lo"], o["hi"]], [yv + 0.16, yv + 0.16], color=BLUE, lw=2.6, solid_capstyle="butt")
        bs = o["band_single"]
        ax.plot([bs[0], bs[1]], [yv - 0.16, yv - 0.16], color=ORANGE, lw=1.2, solid_capstyle="butt")
        ax.plot(o["published"], yv, "D", ms=3.8, mfc="white", mec=INK2, mew=0.9, zorder=4)
        ax.errorbar(o["obs"], yv, xerr=1.96 * o["se"], fmt="o", ms=3.6, color=INK, elinewidth=0.9, capsize=1.8,
                    zorder=5)
        inside[k] = bool(o["lo"] <= o["obs"] <= o["hi"])
    for t in (-40, -50):
        ax.axvline(t, color=INK2, lw=0.7, ls=(0, (2, 2)), zorder=0)
    ax.set_yticks([ypos[k] for k in order])
    ax.set_yticklabels([NICE[k] for k in order])
    ax.set_xlim(-80, -15)
    ax.set_xlabel("LDL-C change from baseline (%)")
    ax.text(-79.5, ypos[never[0]] + 0.75, "Trials never used by the original model", fontsize=7.5, fontweight="bold",
            va="center")
    ax.text(-79.5, ypos[used[0]] + 0.85, "Trials used to build the original model", fontsize=7.5, fontweight="bold",
            va="center")
    ax.set_ylim(ypos[used[-1]] - 0.6, ypos[never[0]] + 1.2)
    h = [Line2D([], [], color=BLUE, lw=2.6, label="Bounds"),
         Line2D([], [], color=ORANGE, lw=1.2, label="Error band, single calibrated population"),
         Line2D([], [], marker="D", ls="", mfc="white", mec=INK2, ms=3.8, label="Published population model"),
         Line2D([], [], marker="o", ls="-", color=INK, ms=3.6, lw=0.9, label="Observed estimate (95% CI)"),
         Line2D([], [], color=INK2, lw=0.7, ls=(0, (2, 2)), label="Decision thresholds")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, columnspacing=1.5, handlelength=1.8)
    grid(ax, "x")
    fig.subplots_adjust(left=0.36, right=0.99, bottom=0.1, top=0.88)
    save(fig, "fig3")
    return dict(inside=inside, rules={k: outs[k]["rule"] for k in order})


# ----------------------------------------------------------------------------------------------- Figure 4
def parse_residuals():
    md = open(os.path.join(paths.RES_CAL, "s3_d_extended.md"), encoding="utf-8").read()
    sec = md.split("Standardized residuals of each population under the reference population")[1].split("## D3")[0]
    rows = []
    for line in sec.splitlines():
        m = re.match(r"\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|\s*(-?[\d.]+)\s*\|\s*(-?[\d.]+)\s*\|\s*([+-]?[\d.]+)\s*\|", line)
        if m:
            rows.append((m.group(1), m.group(2), float(m.group(3)), float(m.group(4)), float(m.group(5))))
    assert len(rows) == 25, len(rows)
    return rows


POP_EN = {"CHOICE I statin stratum": "CHOICE I statin", "CHOICE I no-statin stratum": "CHOICE I no statin"}


def fig4():
    rows = parse_residuals()
    dx = jload(os.path.join(paths.RES_CAL, "s3_d_extended.json"))
    # design rule with the within-patient covariance under each world (additional analysis a);
    # the replay part is identical to results/checks/b2_design_replay.json
    b2 = jload(paths.ext("a", "a_design_b2format.json"))
    # Two panels. The residual and prospective-ranking numbers are computed below for figure_numbers.json
    # but not plotted.
    fig = plt.figure(figsize=(6.6, 2.75))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.42)
    ax2 = fig.add_subplot(gsp[0, 0])
    ax3 = fig.add_subplot(gsp[0, 1])
    rs = sorted(rows, key=lambda r: r[4])

    # (a) trials with no Q2W data of their own: two-level model against one shared population
    items = [("NIPPON|trough", "NIPPON, week 12"), ("NIPPON|avg10_12", "NIPPON, mean of\nweeks 10 and 12"),
             ("MSC14864|trough", "MSC14864, week 12")]
    ghat, citems = c_twolevel()
    assert set(citems) == {k for k, _ in items}
    nb = {}
    for j, (key, lab) in enumerate(items):
        yv = len(items) - 1 - j
        two = citems[key]                                  # two-level model at the calibrated pair (additional analysis c)
        one = dx["D3"][f"{key}|3.0|1.0"]
        assert abs(two["obs"] - one["obs"]) < 1e-9 and abs(two["se"] - one["se"]) < 1e-9
        nb[key] = dict(two=(two["lo"], two["hi"]), one=(one["lo"], one["hi"]), obs=two["obs"], se=two["se"],
                       two_pair=list(ghat))
        ax2.plot([two["lo"], two["hi"]], [yv + 0.15, yv + 0.15], color=BLUE, lw=2.6, solid_capstyle="butt")
        ax2.plot([one["lo"], one["hi"]], [yv - 0.15, yv - 0.15], color=ORANGE, lw=2.6, solid_capstyle="butt")
        ax2.errorbar(two["obs"], yv, xerr=1.96 * two["se"], fmt="o", ms=3.6, color=INK, elinewidth=0.9, capsize=1.8,
                     zorder=5)
    ax2.set_yticks(range(len(items)))
    ax2.set_yticklabels([lab for _, lab in items][::-1])
    ax2.set_xlim(-80, -15)
    ax2.set_ylim(-0.6, len(items) + 0.3)
    ax2.set_xlabel("LDL-C change, Q4W regimen (%)")
    h = [Line2D([], [], color=BLUE, lw=2.6, label=f"Two-level model, {G0} = {ghat[0]:g}, {GB} = {ghat[1]:g}"),
         Line2D([], [], color=ORANGE, lw=2.6, label=f"One shared population, {G} = 3"),
         Line2D([], [], marker="o", ls="-", color=INK, ms=3.6, lw=0.9, label="Observed estimate (95% CI)")]
    ax2.legend(handles=h, loc="upper left", fontsize=6.8, handlelength=1.6, borderaxespad=0.0)
    grid(ax2, "x")

    # (b) replay: adding the published Q4W arms of CL-1003 one at a time (Gamma = 5)
    keys = ["CL-1003|150mg_Q2W_statin|5.0", "CL-1003|150mg_Q2W_statin+150mg_Q4W_statin|5.0",
            "CL-1003|150mg_Q2W_statin+150mg_Q4W_statin+200mg_Q4W_statin|5.0"]
    steps = ["150 mg\nQ2W", "+ 150 mg\nQ4W", "+ 200 mg\nQ4W"]
    obs = b2["replay"][keys[0]]["obs"]
    se = b2["replay"][keys[0]]["se"]
    ax3.axhspan(obs - 1.96 * se, obs + 1.96 * se, color=INK, alpha=0.07, lw=0)
    ax3.axhline(obs, color=INK, lw=0.9, ls=(0, (4, 2)))
    for i, k in enumerate(keys):
        r = b2["replay"][k]
        ax3.plot([i, i], [r["lo"], r["hi"]], color=BLUE, lw=3.0, solid_capstyle="butt")
        ax3.text(i + 0.1, r["lo"], f"{r['width']:.1f}", fontsize=7, va="bottom")
    ax3.set_xticks(range(3))
    ax3.set_xticklabels(steps)
    ax3.set_xlim(-0.45, 3.45)
    ax3.set_ylim(-82, -30)
    ax3.set_ylabel("LDL-C change, 300 mg Q4W (%)")
    ax3.text(3.42, obs + 0.8, "observed\n(95% CI)", fontsize=7, ha="right", va="bottom")
    ax3.set_xlabel("Calibration arms of CL-1003")
    grid(ax3, "y")

    # prospective ranking from one Q2W arm, target 600 mg Q12W (numbers only, not plotted)
    start = "DFI11565 one Q2W arm (150 mg)"
    target = "T2 600 mg Q12W, week 24 predose"
    cands = [("one 300 mg Q8W arm (week 24 predose)", "Q8W 300 mg"),
             ("single dose 150 mg (weeks 4, 6, 8)", "Single dose"),
             ("one 150 mg Q4W arm (week 12 predose)", "Q4W 150 mg"),
             ("one 200 mg Q4W arm (week 12 predose)", "Q4W 200 mg")]
    base = b2["design"][f"{start}|{target}|base"]["width"]
    ns = [30, 100, 300]
    design = {}
    for key, lab in cands:
        ws = [b2["design"][f"{start}|{target}|{key}|{n}"]["worst"] for n in ns]
        design[lab] = dict(worst=ws, shrink=[1 - w / base for w in ws])
    fig.subplots_adjust(left=0.2, right=0.99, bottom=0.25, top=0.95)
    letters(fig, [ax2, ax3])
    save(fig, "fig4")
    return dict(replay=[b2["replay"][k]["width"] for k in keys], replay_obs=obs, base_T2=base, design=design,
                new_trials=nb, residual_extremes=dict(max=rs[-1], min=rs[0]))


# ----------------------------------------------------------------------------------------------- Figures 5 and 6 (AD)
def ad_rows(fname, target):
    out = {}
    with open(os.path.join(paths.RES_AD, "e2", fname), encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r["target"] == target:
                out.setdefault(float(r["gamma"]), {})[r["sense"]] = r["val"]
    return out


def load_ad_cohort():
    sys.path.insert(0, paths.CODE_AD)
    import vpop  # noqa: E402
    C = vpop.Cohort(paths.AD_POOL)
    return vpop, C


def ad_combination_numbers(C):
    """Bounds on the combination gains and on the IL-22 minus IL-31 difference (numbers only, not plotted)."""
    cap = jload(os.path.join(paths.RES_DIAG, "cap_only_bounds.json"))
    gg = [1.1, 1.25, 1.5, 2.0, 3.0, 5.0]

    def check(bb, cj, side):
        for x in gg:
            assert abs(bb[x]["min"] - cj[side][str(x)]["cal"][0]) < 1e-6, (side, x)
            assert abs(bb[x]["max"] - cj[side][str(x)]["cal"][1]) < 1e-6, (side, x)

    combos = [("IL13+IL22", "IL-22"), ("IL13+IL31", "IL-31"), ("IL13+OX40L", "OX40L"), ("IL13+TSLP", "TSLP")]
    leb = C.resp("lebrikizumab", 24).mean() * 100
    gains = {}
    for sc, lab in combos:
        tgt = ["popdiff", sc, "lebrikizumab", 24, "r75"]
        b1, b2_ = ad_rows("e2d_bounds_E_one.jsonl", tgt), ad_rows("e2d_bounds_E_two.jsonl", tgt)
        cj = cap[f"{lab} gain"]
        check(b1, cj, "one")
        check(b2_, cj, "two")
        gains[lab] = dict(one_lo={x: b1[x]["min"] for x in gg},
                          one_lo_cap={x: cj["one"][str(x)]["cap"][0] for x in gg},
                          pub=C.resp(sc, 24).mean() * 100 - leb,
                          two2=(b2_[2.0]["min"], b2_[2.0]["max"]), one2=(b1[2.0]["min"], b1[2.0]["max"]))
    tgt = ["popdiff", "IL13+IL22", "IL13+IL31", 24, "r75"]
    d1, d2 = ad_rows("e2d_bounds_E_one.jsonl", tgt), ad_rows("e2d_bounds_E_two.jsonl", tgt)
    cj = cap["IL-22 minus IL-31"]
    check(d1, cj, "one")
    check(d2, cj, "two")
    pubd = (C.resp("IL13+IL22", 24).mean() - C.resp("IL13+IL31", 24).mean()) * 100
    rank = {side: {x: dict(cal=(bb[x]["min"], bb[x]["max"]), cap=tuple(cj[side][str(x)]["cap"])) for x in gg}
            for bb, side in ((d1, "one"), (d2, "two"))}
    return gains, rank, pubd, leb


def ad_extreme_stats(vpop, C):
    """Diagnostics of the two extreme populations for the headline quantity at Gamma = 2."""
    T = vpop.build_targets(C, fixed=vpop.load_tolerance_table())
    assert len(T) == 136, len(T)
    W = np.load(os.path.join(paths.RES_AD, "e2", "e2c_extreme_weights.npz"))
    wmin, wmax = W["w_min_g2.0"], W["w_max_g2.0"]
    N = C.N
    assert len(wmin) == N and len(wmax) == N
    pops = {"min": wmin / wmin.sum(), "max": wmax / wmax.sum()}
    X = C.logX
    mu, sd = X.mean(0), X.std(0)
    smd = {k: (w @ X - mu) / sd for k, w in pops.items()}
    sdr = {k: np.sqrt(w @ (X - (w @ X)) ** 2) / sd for k, w in pops.items()}

    def corr(w):
        m = w @ X
        Z = (X - m) * np.sqrt(w)[:, None]
        cv = Z.T @ Z
        s_ = np.sqrt(np.diag(cv))
        return cv / np.outer(s_, s_)

    c0 = np.corrcoef(X, rowvar=False)
    dcor = {k: float(np.abs(corr(w) - c0)[np.triu_indices(X.shape[1], 1)].max()) for k, w in pops.items()}

    def resid(w):
        return np.array([(w @ t["g"] - t["m"]) / t["se"] for t in T])

    rp = resid(np.full(N, 1.0 / N))
    rr = {k: resid(w) for k, w in pops.items()}
    half = np.array([t["half_E"] for t in T])
    dupi_nr = 1.0 - C.resp("dupilumab", 24)
    combo = C.resp("IL13+IL22", 24)
    allp = list(pops.items()) + [("pub", np.full(N, 1.0 / N))]
    headline = {k: float(w @ (dupi_nr * combo) / (w @ dupi_nr) * 100) for k, w in allp}
    cell = {k: float(w @ (dupi_nr * combo)) for k, w in allp}
    lim = float(max(np.abs(rp).max(), np.abs(rr["min"]).max(), np.abs(rr["max"]).max()) * 1.6)
    flo = 3e-3
    better = {k: int(np.sum(np.abs(rr[k]) < np.abs(rp) - 1e-9)) for k in rr}
    viol = {k: float((np.abs(rr[k]) - half).max()) for k in rr}
    ess = {k: float(1.0 / (N * np.sum(w ** 2))) for k, w in pops.items()}
    clipped = dict(reference=int(np.sum(np.abs(rp) < flo)), **{k: int(np.sum(np.abs(rr[k]) < flo)) for k in rr})
    zero = {k: float(np.mean(w * N < 1e-6)) for k, w in pops.items()}
    stats = dict(max_abs_smd={k: float(np.abs(v).max()) for k, v in smd.items()},
                 sd_ratio_range={k: (float(v.min()), float(v.max())) for k, v in sdr.items()},
                 max_abs_corr_change=dcor, better_than_published=better, max_excess_over_tolerance=viol,
                 ess_frac=ess, zero_weight_frac=zero, below_axis_floor=clipped, axis_floor=flo, headline=headline,
                 cell_nonresp_resp=cell, n_targets=len(T), residual_axis_limit=lim)
    return dict(smd=smd, rp=rp, rr=rr, lim=lim, flo=flo, nparam=X.shape[1]), stats


def fig5(vpop, C):
    """Figure 5: (a) bounds on the headline quantity; (b) and (c) the two extreme populations at Gamma = 2.
    The combination-gain numbers are logged but not plotted."""
    cond = ["cond", "IL13+IL22", 24, "dupilumab", 24]
    one = ad_rows("e2d_bounds_E_one.jsonl", cond)
    two = ad_rows("e2d_bounds_E_two.jsonl", cond)
    P, stats6 = ad_extreme_stats(vpop, C)
    gains, rank, pubd, leb = ad_combination_numbers(C)

    fig = plt.figure(figsize=(6.6, 2.75))
    gsp = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.9, 1.15], wspace=0.6)
    ax1, ax2, ax3 = (fig.add_subplot(gsp[0, i]) for i in range(3))

    # (a) bounds on the headline quantity along the path of the limit
    ax1.axhspan(17.4, 25.5, color=INK, alpha=0.08, lw=0)
    ax1.axhline(21.6, color=INK, lw=0.8, ls=(0, (4, 2)))
    for dct, col, mk, lab in ((one, BLUE, "o", f"One-sided {G}"), (two, ORANGE, "s", f"Two-sided {LAM}")):
        g = sorted(dct)
        ax1.plot(g, [dct[x]["min"] for x in g], color=col, lw=1.2, marker=mk, ms=2.8, label=lab)
        ax1.plot(g, [dct[x]["max"] for x in g], color=col, lw=1.2, marker=mk, ms=2.8)
    ax1.text(5.0, 26.3, "published estimate\n(95% interval)", fontsize=6.4, va="bottom", ha="right")
    logx(ax1, [1.1, 1.5, 2, 3, 5])
    ax1.set_ylim(-3, 100)
    ax1.set_xlabel("Deviation limit")
    ax1.set_ylabel("EASI-75 among dupilumab\nnonresponders (%)")
    ax1.legend(loc="upper left", handlelength=1.6, borderaxespad=0.0, fontsize=6.6)
    grid(ax1, "y")

    # (b) shift in the mean of each log-parameter in the two extreme populations
    smd = P["smd"]
    jit = np.random.default_rng(1).uniform(-0.18, 0.18, P["nparam"])
    for yv, k, col, mk in ((1, "min", BLUE, "o"), (0, "max", ORANGE, "s")):
        ax2.plot(smd[k], yv + jit, mk, ms=3.0, color=col, mec="white", mew=0.3, alpha=0.9)
    for xv in (-0.1, 0.1):
        ax2.axvline(xv, color=INK2, lw=0.7, ls=(0, (3, 2)))
    ax2.axvline(0, color=INK2, lw=0.6)
    ax2.set_yticks([1, 0])
    ax2.set_yticklabels(["Lower\nextreme", "Upper\nextreme"])
    ax2.set_xlim(-0.13, 0.13)
    ax2.set_xticks([-0.1, 0, 0.1])
    ax2.set_xticklabels(["\u22120.1", "0", "0.1"])
    ax2.set_ylim(-0.6, 1.6)
    ax2.set_xlabel("Standardized difference in\nlog-parameter mean (reference SDs)")
    grid(ax2, "x")

    # (c) absolute residuals of the 136 targets: extreme populations against the reference population
    rp, rr, lim, flo = P["rp"], P["rr"], P["lim"], P["flo"]
    xx = np.geomspace(flo, lim, 400)
    ax3.plot(xx, np.maximum(xx, 0.25), color=INK2, lw=0.8, ls=(0, (3, 2)), label="Tolerance")
    ax3.plot(np.clip(np.abs(rp), flo, None), np.clip(np.abs(rr["min"]), flo, None), "o", ms=2.4, color=BLUE,
             alpha=0.85, mec="none", label="Lower extreme")
    ax3.plot(np.clip(np.abs(rp), flo, None), np.clip(np.abs(rr["max"]), flo, None), "s", ms=2.2, color=ORANGE,
             alpha=0.85, mec="none", label="Upper extreme")
    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlim(flo, lim)
    ax3.set_ylim(flo, lim)
    for a_ in (ax3.xaxis, ax3.yaxis):
        a_.set_major_locator(matplotlib.ticker.FixedLocator([0.01, 0.1, 1, 10]))
        a_.set_major_formatter(matplotlib.ticker.FixedFormatter(["0.01", "0.1", "1", "10"]))
        a_.set_minor_locator(matplotlib.ticker.NullLocator())
    ax3.set_aspect("equal")
    ax3.set_anchor("S")
    ax3.set_xlabel("|Residual|, reference\n(standard errors)")
    ax3.set_ylabel("|Residual|, extreme\n(standard errors)")
    ax3.legend(loc="upper left", fontsize=6.2, handletextpad=0.3, borderaxespad=0.1)
    fig.subplots_adjust(left=0.09, right=0.99, bottom=0.27, top=0.93)
    letters(fig, [ax1, ax2, ax3], same_y=True)
    save(fig, "fig5")
    stats5 = dict(one={k: (v["min"], v["max"]) for k, v in one.items()},
                  two={k: (v["min"], v["max"]) for k, v in two.items()}, gains=gains,
                  rank_diff=rank, rank_diff_pub=pubd, leb_pub=leb)
    return stats5, stats6


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5"]
    path = os.path.join(FIG, "figure_numbers.json")
    log = jload(path) if os.path.exists(path) else {}
    if "1" in which:
        log["fig1"] = fig1()
    if "2" in which:
        log["fig2"] = fig2()
    if "3" in which:
        log["fig3"] = fig3()
    if "4" in which:
        log["fig4"] = fig4()
    if "5" in which or "6" in which:
        # Figure 5 also covers the extreme populations; their numbers are logged under the key "fig6"
        vpop, C = load_ad_cohort()
        log["fig5"], log["fig6"] = fig5(vpop, C)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(log, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({k: log[k] for k in log if k[3:] in which}, ensure_ascii=False, default=str)[:4000])
