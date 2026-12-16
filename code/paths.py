"""Locations of code, data, results and virtual patient pools, relative to the archive root.

Every script imports this module, so the archive can be moved anywhere. The virtual patient pools are not in the
GitHub repository itself; download them from release v1.0.0 of the repository and unpack them into pools/ under the archive root, or set the
environment variable VPOP_POOLS_DIR to the folder that holds them.
"""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE = os.path.join(ROOT, "code")
DATA = os.path.join(ROOT, "data")
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")
POOLS = os.environ.get("VPOP_POOLS_DIR", os.path.join(ROOT, "pools"))

# code
CODE_AD = os.path.join(CODE, "ad_qsp")              # atopic dermatitis QSP model, bound solvers
CODE_PCSK9 = os.path.join(CODE, "pcsk9")            # alirocumab PK/PD model
CODE_CAL = os.path.join(CODE, "calibration")        # calibration of the deviation limit, two-level model
CODE_CHECKS = os.path.join(CODE, "checks")          # out-of-sample comparison, design replay, AD checks
CODE_EXT = os.path.join(CODE, "extensions")         # additional analyses a-g
THIRD_PARTY_AD = os.path.join(CODE, "third_party", "AD_QSP_model")

# input data
DATA_AD_REF = os.path.join(DATA, "ad_qsp", "reference")
DATA_PCSK9 = os.path.join(DATA, "pcsk9")
CTGOV_PCSK9 = os.path.join(DATA_PCSK9, "ctgov")

# results
RES_AD = os.path.join(RESULTS, "ad_qsp")
RES_CAL = os.path.join(RESULTS, "calibration")
RES_CHECKS = os.path.join(RESULTS, "checks")
RES_DIAG = os.path.join(RESULTS, "diagnostics")
RES_EXT = os.path.join(RESULTS, "extensions")

# virtual patient pools (GitHub release v1.0.0)
POOL_AD = os.path.join(POOLS, "ad_qsp")
POOL_PCSK9 = os.path.join(POOLS, "pcsk9")
POOL_CAL = os.path.join(POOLS, "calibration")
POOL_EXT_E = os.path.join(POOLS, "extensions_e")

AD_POOL = os.path.join(POOL_AD, "cohort_pub_n100000_s1.npz")
PCSK9_POOL = os.path.join(POOL_PCSK9, "pcsk9_pub_n100000_s1.npz")


def ext(letter, *parts):
    """Result folder of additional analysis `letter` (a-g)."""
    return os.path.join(RES_EXT, letter, *parts)


# run-time caches that are rebuilt automatically (not archived)
NUMBA_CACHE = os.path.join(ROOT, ".numba_cache")
