"""Mode-selection threshold sensitivity (after the G3 freeze, 2026-12-14; exploratory, DEVIATIONS).

The model takes, per polarisation, the highest-index Bloch mode whose zero-order content is >= 2 %
(run_modes.py, thr = 0.02). neff_cache_M6.json stores the six highest-index modes of every geometry with
their x/y zero-order content, so the selection can be redone at another threshold without new mode
solves. A selection that would need a mode below the sixth is counted as unresolved and the 2 % value is
kept for it (reported). Then the headline statistics (stats_r1.py's fully predictive estimator, on the
13-band-point builds) are recomputed.

    python research/r1/model/thr_sensitivity.py > research/r1/model/thr_sensitivity.txt
"""
import copy
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import g1_baselines as G  # noqa: E402

BASE = copy.deepcopy(A.cache)
THRS = (0.005, 0.01, 0.02, 0.05, 0.10, 0.20)


def reselect(thr):
    """Cache with the fundamental re-selected at `thr`; returns (cache, n changed, n unresolved)."""
    new, changed, unres = {}, 0, 0
    for k, rows in BASE.items():
        out = []
        for e in rows:
            e = dict(e)
            for pol, i in (("nx", 1), ("ny", 2)):
                sel = [m for m in e["top"] if m[i] >= thr]
                if sel:
                    n = sel[0][0]
                elif len(e["top"]) < 6:
                    n = 1.0  # no mode reaches thr at all (same rule as run_modes.py)
                else:
                    unres += 1
                    continue  # would need a mode below the sixth: keep the 2 % value
                if abs(n - e[pol]) > 1e-4:  # top is rounded to 5 decimals
                    changed += 1
                e[pol] = n
            out.append(e)
        new[k] = out
    return new, changed, unres


def headline():
    rec = G.records()
    full = [r for r in rec if r["cfg"] == "full"]
    y = np.array([r["meas"] for r in full])
    p = np.array([r["BLOCHf"] for r in full])
    e = p - y
    ctrl = [r for r in rec if r["cfg"] == "control"]
    cerr = [abs(r["BLOCHf"] - r["meas"]) for r in ctrl]
    return np.sqrt(np.mean(e ** 2)), np.mean(e), 100 * np.mean(np.abs(e) / y), max(cerr)


n_entries = sum(2 * len(r) for r in BASE.values())
with tempfile.TemporaryDirectory() as t:
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    print(f"fully predictive Bloch estimate vs mode-selection threshold (13-point libraries, n = 36;")
    print(f"{n_entries} geometry x wavelength x polarisation selections in the cache)")
    print(f"{'thr':>6s} {'changed':>8s} {'unresolved':>10s} {'RMS fs':>7s} {'bias':>6s} {'MAPE':>5s} "
          f"{'max ctrl err':>12s}")
    for thr in THRS:
        A.cache, ch, un = reselect(thr)
        rms, bias, mape, cmax = headline()
        tag = "  <- model as registered" if thr == 0.02 else ""
        print(f"{thr:6.3f} {ch:8d} {un:10d} {rms:7.2f} {bias:+6.2f} {mape:4.0f}% {cmax:12.2f}{tag}")
    A.cache = BASE
