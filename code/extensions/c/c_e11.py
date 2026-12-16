# -*- coding: utf-8 -*-
"""
Additional analysis c, Appendix E.11: the two-level pair recalibrated on each alternative set of past problems;
MSC14864 then uses that set's pair.

Same rule as st_p22 in c_twolevel.py: Γ*_k of each past problem is found by scanning pairs downward in the
order of the pair-selection rule (ΓB first, then Γ0) and taking the pair just above the first pair at which an
outcome falls outside; the pair of a set is the largest Γ*_k in that order. The sets follow
code/checks/b5_ghat_sensitivity.py:
  base    the five prespecified past problems (the two CHOICE I strata counted separately).
  merged  the two CHOICE I strata merged into one problem, with the larger Γ*_k of the two.
  drop    DFI11565 and CL-1003 removed.
  drop_m  both changes.
  arms    only problems with the same number of calibration arms as the target; in the two-level
          calibration every past problem is a new trial without data (0 calibration arms), as is MSC14864,
          so all five are kept.
  k6      NIPPON added as a sixth problem (no statin), treated as a new trial without data and calibrated on
          the predose summaries of the other 22 populations (world NEW|NIPPON).
Γ*_k of the other five problems come from p22 in c_raw.json and do not depend on the set.
Solver results are cached in results/extensions/c/cache/c_cache.json (same keys as c_twolevel.py); rerunning
the same command resumes. Output: results/extensions/c/c_e11_raw.json.
Run from the archive root after c_twolevel.py:
  python3 -I code/extensions/c/c_e11.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import sys
import json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import c_twolevel as CT          # import only loads data and the cache; no step runs (entry point is under __main__)

OUTF = CT.paths.ext("c", "c_e11_raw.json")
PAIRS = CT.PAIRS                 # order of the pair-selection rule (ascending)
lexkey = CT.lexkey
pk = CT.pk
P22 = CT.RES["p22"]
FOLDS = CT.FOLDS
GSTAR = {q: tuple(P22["gstar"][q]) for q in FOLDS}
assert all(GSTAR[q] is not None for q in FOLDS)


def lexmax(ps):
    return max(ps, key=lexkey)


def scan(W):
    """As in st_p22: scan downward from the largest pair, upper end first, lower end only if inside. Returns (first pair outside, reason, scan record)."""
    rec = []
    for pr in PAIRS[::-1]:
        items, why = [], None
        for tg in W.targets:
            hi = W.side(tg, pr, "max")
            if tg["obs"] > hi:
                why = dict(label=tg["label"], obs=tg["obs"], se=tg["se"], end="upper", bound=hi, distance=tg["obs"] - hi)
                items.append(dict(label=tg["label"], lo=None, hi=hi))
                break
            lo = W.side(tg, pr, "min")
            items.append(dict(label=tg["label"], lo=lo, hi=hi))
            if tg["obs"] < lo:
                why = dict(label=tg["label"], obs=tg["obs"], se=tg["se"], end="lower", bound=lo, distance=lo - tg["obs"])
                break
        rec.append(dict(pair=list(pr), items=items, inside=why is None))
        if why is not None:
            return pr, why, rec
    return None, None, rec


# ------------------------------------------------------------------ NIPPON as a sixth past problem
CT.log("c_e11: NIPPON as a new trial, scanning down in the order of the pair-selection rule")
Wn = CT.world_new("NEW|NIPPON", "NIPPON", excl={"MSC14864"})
assert Wn.K == 32 and Wn.npop == 22 and len(Wn.targets) == 2, (Wn.K, Wn.npop)
ff, why, rec = scan(Wn)
if ff is None:
    g_nip = PAIRS[0]                                   # even the smallest pair of the grid is inside
elif ff == PAIRS[-1]:
    g_nip = None                                       # even the largest pair is outside: Γ* = ∞
else:
    g_nip = PAIRS[PAIRS.index(ff) + 1]
CT.log(f"NIPPON: first outside {ff}, Γ*_NIPPON = {g_nip}")

# ------------------------------------------------------------------ pair of each set
merged_choice = lexmax([GSTAR["CHOICE I statin stratum"], GSTAR["CHOICE I no-statin stratum"]])
SETS = {
    "base": {q: GSTAR[q] for q in FOLDS},
    "merged": {"DFI11565": GSTAR["DFI11565"], "CL-1003": GSTAR["CL-1003"], "CHOICE I": merged_choice,
               "CHOICE II": GSTAR["CHOICE II"]},
    "drop": {q: GSTAR[q] for q in FOLDS if q not in ("DFI11565", "CL-1003")},
    "drop_m": {"CHOICE I": merged_choice, "CHOICE II": GSTAR["CHOICE II"]},
    "arms": {q: GSTAR[q] for q in FOLDS},
    "k6": dict({q: GSTAR[q] for q in FOLDS}, NIPPON=g_nip),
}
assert g_nip is not None, "Γ*_NIPPON = ∞: the k6 pair would be the whole range; needs separate handling"
PAIR = {v: lexmax(list(s.values())) for v, s in SETS.items()}
assert PAIR["base"] == tuple(P22["ghat"])
CT.log("pairs by set: " + "; ".join(f"{v} {p}" for v, p in PAIR.items()))

# ------------------------------------------------------------------ MSC14864 bounds under each set's pair
Wm = CT.world_new("NEW|MSC14864", "MSC14864")
assert Wm.K == 34 and Wm.npop == 23 and len(Wm.targets) == 1, (Wm.K, Wm.npop)
need = sorted(set(PAIR.values()), key=lexkey)
msc = CT.tgt_block(Wm, need)

OUT = dict(
    note="E.11 strict consistency: the two-level pair for MSC14864 is recalibrated on each alternative set of past problems "
         "(same rule as p22: Gamma*_k from a downward scan in the order (Gamma_B, then Gamma_0); pair = largest Gamma*_k in "
         "that order). Gamma*_k of the five past problems come from p22 and do not depend on the set.",
    order=[pk(p) for p in PAIRS],
    gstar_past={q: list(g) for q, g in GSTAR.items()},
    merged_choice_I=list(merged_choice),
    nippon=dict(world="NEW|NIPPON", K=Wn.K, npop=Wn.npop, first_outside=list(ff) if ff else None, reason=why,
                gstar=list(g_nip), scan=rec),
    sets={v: dict(problems={q: list(g) for q, g in s.items()}, pair=list(PAIR[v])) for v, s in SETS.items()},
    msc=msc,
)
with open(OUTF + ".tmp", "w", encoding="utf-8") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=1)
os.replace(OUTF + ".tmp", OUTF)
CT.log("c_e11 done. All done")
