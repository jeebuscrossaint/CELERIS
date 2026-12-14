"""Span + tolerance -> Strehl aperture (after the G3 freeze, 2026-12-14; exploratory, DEVIATIONS).

D_lib (metric.md Eq. 2) asks the library span to supply the whole delay a lens of diameter D needs:
c*tau_req(D) = sqrt(R^2 + f^2) - f. A Strehl >= 0.8 design tolerates some delay shortfall. Measure that
tolerance on each library from its own zero-delay-engineering baseline: the standard picker (gd_weight 0)
reaches D_S,std, so tau_tol = tau_req(D_S,std) is tolerated with no use of the span. Prediction:

    tau_req(D_pred) = span + tau_tol,   D_pred = 2 f sqrt((1 + c (span + tau_tol) / f)^2 - 1)

No parameter is fitted to the achromatic results. Compared with the achromatic picker's D_S (2 um grid,
so D_pred is also floored to the grid). Mock editor review #2 suggestion 1.

    python research/r1/model/ds_model.py > research/r1/model/ds_model.txt
"""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import metric  # noqa: E402
from ds_b13 import rows, ds  # noqa: E402

C = metric.C_UM_PER_FS


RES_RMS = 0.7  # post hoc, chosen after seeing the misses: PB libraries above it are TiO2 H1.2, H1.5 (the misses) and R2-6 H0.7
SWEEP = {"full": "full-B13", "control": "control-B13", "pw": "pw-B13", "shapes": "shapes-B13",
         "round2m10": "round2m10-B13", "round2m6": "round2m6-B13"}


def maxrms(d):
    """Largest phase-fit RMS (rad) among the library's atoms with amplitude >= 0.30 (as rmscut.py)."""
    import json
    out = HERE.parent / "out"
    f = out / SWEEP[d["_set"]] / f"{d['_name']}.json"
    if d["_set"] == "full" and d["_name"].startswith("prop-tio2"):
        f = out / "full-M10-B13" / f"{d['_name']}.json"
    lib = json.loads(f.read_text())
    return max(x["fit_rms_rad"] for x in lib["atoms"] if x["amp"] >= 0.30)


def tau_req(D, f):
    R = D / 2
    return (math.sqrt(R * R + f * f) - f) / C


def d_of_tau(tau, f):
    return 2 * f * math.sqrt((1 + C * tau / f) ** 2 - 1)


def main():
    R = rows()
    print(f"{'library':44s} {'span':>5s} {'DS_std':>6s} {'tau_tol':>7s} {'D_pred':>6s} {'grid':>4s} "
          f"{'DS_ach':>6s} {'err':>5s} {'D_lib':>5s}")
    res = {}
    for d in R:
        f = d["focal_um"]
        s, a = ds(d, "standard"), ds(d, "achromat")
        tol = tau_req(s, f)
        dp = d_of_tau(d["span_fs"] + tol, f)
        g = 2 * math.floor(dp / 2)
        res.setdefault(d["kind"], []).append((dp, a, d["d_lib_um"]))
        if d["kind"] == "pb" and maxrms(d) <= RES_RMS:
            res.setdefault("pb, no atom fit RMS > 0.7 rad (post hoc)", []).append((dp, a, d["d_lib_um"]))
        print(f"{d['_set'][:1]}:{d['_name']:42s} {d['span_fs']:5.2f} {s:6.0f} {tol:7.2f} {dp:6.1f} {g:4d} "
              f"{a:6.0f} {a - dp:+5.1f} {d['d_lib_um']:5.1f}")
    print()
    print("measured achromatic D_S minus prediction (um); D_lib alone for comparison")
    for kind, v in res.items():
        if len(v) < 3:
            continue
        dp, a, lib = (np.array(x) for x in zip(*v))
        e, el = a - dp, a - lib
        print(f"  {kind:42s} n={len(v):2d}  span+tol: RMS {np.sqrt(np.mean(e**2)):4.1f} bias {e.mean():+4.1f} "
              f"[{e.min():+.1f}, {e.max():+.1f}]   D_lib: RMS {np.sqrt(np.mean(el**2)):4.1f} bias {el.mean():+5.1f}"
              f"   corr(pred, D_S) {np.corrcoef(dp, a)[0, 1]:+.2f}")


if __name__ == "__main__":
    main()
