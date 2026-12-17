"""Amplitude-threshold sensitivity of the headline and held-out span RMS (mock review #3, stats referee
item 3; 2026-12-17, after the G3 freeze; exploratory, DEVIATIONS). Stored library JSON only, no RCWA solve.

The span is taken over the atoms with amplitude (mean |t| for prop, mean |a_cross| for PB) >= thr.
The libraries store only atoms with amplitude >= 0.30 (the builder's cut), so thresholds BELOW 0.30
(e.g. 0.20) cannot be evaluated from stored data: they need a rebuild. This scores thr 0.30, 0.40, 0.50.

  measured  RCWA span at thr (the library's own curve[] entry, 13 band points)
  Bloch, fully predictive (headline, stats_b13 definition): prop = all 24 grid atoms (no amplitude
            enters, so unchanged with thr); PB = grid atoms whose MODEL |sin(dphi/2)| has band mean
            >= thr and band min >= 0.05 (the same thr applied to the model amplitude, as analyze.model_pb)
  Bloch, RCWA-kept atoms: the frozen per-atom model delay on the atoms with RCWA amplitude >= thr
Held-out: the 13 registered span predictions (registered numbers, made at 0.30) vs the measured span at
thr; and, for the 2 PB held-out libraries, the fully predictive model recomputed at thr.

    python research/r1/model/amp_threshold.py > research/r1/model/amp_threshold.txt
"""
import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import test57 as T  # noqa: E402
import test_round2 as T2  # noqa: E402

THRS = (0.30, 0.40, 0.50)
rng = np.random.default_rng(20261217)


def span_curve(d, thr):
    """RCWA span at thr (NaN if fewer than 2 atoms reach thr)."""
    for c in d["curve"]:
        if abs(c["threshold"] - thr) < 1e-9:
            return float("nan") if c["span_fs"] is None else c["span_fs"]
    raise KeyError(thr)


def pb_free(d, thr):
    P, H, mat = d["period_um"], d["height_um"], d["material"]
    free = []
    for fx in A.grid_fills(P):
        for fy in A.grid_fills(P):
            nx, ny, _ = A.bloch(mat, P, "rect", fx, fy)
            s = [abs(math.sin(math.pi / l * H * (a - b))) for l, a, b in zip(A.LAMS, nx, ny)]
            if np.mean(s) >= thr and min(s) >= 0.05:
                free.append(0.5 * H * (A.tau_per_um_from_n(nx) + A.tau_per_um_from_n(ny)))
    return (max(free) - min(free)) if len(free) >= 2 else float("nan")


def prop_free(d):
    P, H, mat = d["period_um"], d["height_um"], d["material"]
    free = [H * A.tau_per_um_from_n(A.bloch(mat, P, s, f, f)[0]) for f in A.grid_fills(P) for s in ("rect", "ellipse")]
    return max(free) - min(free)


def kept(d, thr):
    if d["kind"] == "prop":
        meas, mb, *_ = A.model_prop(d)
        amps = [at["amp"] for at, *_ in A.prop_atoms(d)]
    else:
        meas, mb, *_ = A.model_pb(d)
        amps = [at["amp"] for at in d["atoms"]]
    m = np.array(amps) >= thr
    return float(mb[m].max() - mb[m].min()) if m.sum() >= 2 else float("nan")


def stats(y, p):
    ok = np.isfinite(y) & np.isfinite(p)
    y, p = y[ok], p[ok]; e = p - y
    bs = [np.sqrt(np.mean(e[i] ** 2)) for i in (rng.integers(0, len(e), len(e)) for _ in range(10000))]
    return (f"n {len(e):2d}  RMS {np.sqrt(np.mean(e ** 2)):.2f} fs [{np.percentile(bs, 2.5):.2f}, "
            f"{np.percentile(bs, 97.5):.2f}]  bias {e.mean():+.2f}  MAPE {100 * np.mean(np.abs(e) / y):4.1f} %")


with tempfile.TemporaryDirectory() as t:
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    libs = A.load("full")

print("Dev set: the 36 published 13-point libraries (TiO2 prop at M 10), iid bootstrap 95 % CI")
for thr in THRS:
    y = np.array([span_curve(d, thr) for d in libs])
    pf = np.array([prop_free(d) if d["kind"] == "prop" else pb_free(d, thr) for d in libs])
    pk = np.array([kept(d, thr) for d in libs])
    ch = {k: sum(1 for d in libs if d["kind"] == k and not abs(span_curve(d, thr) - span_curve(d, 0.30)) <= 1e-9)
          for k in ("prop", "pb")}
    nan = sum(1 for v in y if not np.isfinite(v))
    print(f" thr {thr:.2f}  (measured span changed vs 0.30 in {ch['prop']}/18 prop, {ch['pb']}/18 PB libraries; "
          f"{nan} libraries have < 2 atoms at thr)")
    print(f"   Bloch fully predictive  {stats(y, pf)}")
    print(f"   Bloch RCWA-kept atoms   {stats(y, pk)}")
    for kind in ("prop", "pb"):
        m = np.array([d["kind"] == kind for d in libs])
        print(f"     {kind:4s} fully predictive {stats(y[m], pf[m])}")

print("\nHeld-out: the 13 registered span predictions (made at thr 0.30) vs RCWA span at thr")
held = []
for (P, w), (ps, _) in T.PW.items():
    held.append((OUT / "pw-B13" / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json", ps))
for fam, ps in T.SHAPES.items():
    held.append((OUT / "shapes-B13" / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json", ps))
for dname, stem, ps in T2.PRED.values():
    held.append((OUT / dname / f"{stem}.json", ps))
ds = [json.loads(f.read_text()) for f, _ in held]
reg = np.array([ps for _, ps in held])
for thr in THRS:
    y = np.array([span_curve(d, thr) for d in ds])
    p2 = np.array([pb_free(d, thr) if d["kind"] == "pb" else r for d, r in zip(ds, reg)])
    print(f" thr {thr:.2f}  registered numbers          {stats(y, reg)}")
    pbs = ", ".join(f"{d['material']} H{d['height_um']}: {q:.2f}" for d, q in zip(ds, p2) if d["kind"] == "pb")
    print(f"            PB model recomputed at thr  {stats(y, p2)}  (PB predictions: {pbs})")
print("\n(thr < 0.30, e.g. 0.20: not computable from stored JSON; atoms below 0.30 are not stored.)")
