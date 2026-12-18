"""Period dependence of the held-out span error, and the estimator comparison stratified by period (2026-12-18).

EXPLORATORY (post-hoc, mock review #5 items 1 and 3), not pre-registered. Registered numbers only.

Rows: tables.held_out() = every registered span prediction with a built library (#57, #62, #63 T1, #65;
n 26), with the bulk n_g and a*H baselines (heldout_stats.bulk / AH). Period P (nm) from the library file.
fit_max = largest linear-phase-fit RMS among atoms with amp >= 0.30 (as heldout_r4.py).

(1) Least-squares slope of model/RCWA vs P (per +100 nm), with a permutation p (two-sided, 20 000
    permutations of P over the libraries, fixed seed), for: all, prop (non-PB), PB, fit_max <= 0.45 rad.
(2) Ratio by period: n, mean, # above 1.
(3) Held-out RMS of Bloch vs bulk n_g vs a*H, stratified by round and by period, with the per-library
    paired difference |bulk - RCWA| - |Bloch - RCWA| (fs).

    python research/r1/model/period_bias.py > research/r1/model/period_bias.txt
"""
import contextlib
import datetime
import io
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
with contextlib.redirect_stdout(io.StringIO()):
    import tables as TB  # noqa: E402

REPO = HERE.parent.parent.parent
SEED, NP = 20261218, 20000


def rows():
    rs = TB.held_out()
    for r in rs:
        d = json.loads((REPO / r["src"]).read_text())
        r["P"] = round(d["period_um"] * 1000)
        at = [a for a in d["atoms"] if a["amp"] >= 0.30]
        r["fit_max"] = max(a["fit_rms_rad"] for a in at)
    return rs


def slope(rs, rng):
    x = np.array([r["P"] for r in rs], float) / 100
    y = np.array([r["ratio"] for r in rs])
    if len(set(x)) < 2:
        return None
    b = np.polyfit(x, y, 1)[0]
    perm = np.array([np.polyfit(rng.permutation(x), y, 1)[0] for _ in range(NP)])
    return b, float(np.mean(np.abs(perm) >= abs(b) - 1e-15))


def rms(e):
    e = np.asarray(e, float)
    return float(np.sqrt(np.mean(e ** 2))) if len(e) else float("nan")


def main():
    rs = rows()
    rng = np.random.default_rng(SEED)
    print("EXPLORATORY (post-hoc, mock review #5), not pre-registered.")
    print(f"Run {datetime.date.today().isoformat()}. Script research/r1/model/period_bias.py (rows: tables.held_out()).")
    print(f"Permutation test: {NP} permutations of P, seed {SEED}, two-sided on |slope|.")
    print()
    print("(1) Slope of model/RCWA vs period")
    for lab, f in (("all", lambda r: True), ("non-PB", lambda r: r["mech"] != "pb"),
                   ("prop pillars", lambda r: r["mech"] == "prop"), ("PB", lambda r: r["mech"] == "pb"),
                   ("fit_max <= 0.45 rad", lambda r: r["fit_max"] <= 0.45),
                   ("PB, fit_max <= 0.45 rad", lambda r: r["mech"] == "pb" and r["fit_max"] <= 0.45)):
        s = [r for r in rs if f(r)]
        o = slope(s, rng)
        Ps = sorted({r["P"] for r in s})
        print(f"  {lab:26s} n {len(s):2d}  P {Ps}  " +
              ("slope -" if o is None else f"slope {o[0]:+.3f} per +100 nm  (perm p {o[1]:.3g})"))
    print()
    print("(2) Ratio by period")
    for P in sorted({r["P"] for r in rs}):
        for lab, f in (("all", lambda r: True), ("prop/non-PB", lambda r: r["mech"] != "pb"),
                       ("PB", lambda r: r["mech"] == "pb")):
            s = [r["ratio"] for r in rs if r["P"] == P and f(r)]
            if s:
                print(f"  P {P:3d}  {lab:12s} n {len(s):2d}  mean ratio {np.mean(s):.3f}  above 1: {sum(x > 1 for x in s)}/{len(s)}"
                      f"  range {min(s):.3f}-{max(s):.3f}")
    print()
    print("(3) Bloch vs bulk n_g vs a*H, held-out RMS (fs), stratified; paired = mean of |bulk-RCWA| - |Bloch-RCWA|")
    nb = [r for r in rs if r["mech"] != "holes"]
    strata = [("PB all", lambda r: r["mech"] == "pb")]
    strata += [(f"PB {rd}", (lambda rd: lambda r: r["mech"] == "pb" and r["round"] == rd)(rd))
               for rd in ("#62", "#63", "#65")]
    strata += [(f"PB P{P}", (lambda P: lambda r: r["mech"] == "pb" and r["P"] == P)(P))
               for P in sorted({r["P"] for r in nb if r["mech"] == "pb"})]
    strata += [("PB fit_max > 0.45", lambda r: r["mech"] == "pb" and r["fit_max"] > 0.45),
               ("PB fit_max <= 0.45", lambda r: r["mech"] == "pb" and r["fit_max"] <= 0.45),
               ("non-PB (no holes)", lambda r: r["mech"] != "pb")]
    strata += [(f"non-PB P{P}", (lambda P: lambda r: r["mech"] != "pb" and r["P"] == P)(P))
               for P in sorted({r["P"] for r in nb if r["mech"] != "pb"})]
    for lab, f in strata:
        s = [r for r in nb if f(r)]
        if not s:
            continue
        y = np.array([r["rcwa"] for r in s])
        eb, ek, ea = (np.array([r[k] for r in s]) - y for k in ("pred", "bulk", "aH"))
        print(f"  {lab:20s} n {len(s):2d}  Bloch {rms(eb):.2f}  bulk {rms(ek):.2f}  a*H {rms(ea):.2f}  "
              f"paired bulk-Bloch {np.mean(np.abs(ek) - np.abs(eb)):+.2f}  Bloch closer {int(np.sum(np.abs(eb) < np.abs(ek)))}/{len(s)}")
    print()
    print("(4) Per-library list")
    print(f"  {'id':14s} {'round':5s} {'mech':5s} {'P':>3s} {'H':>5s} {'mat':6s} {'ratio':>6s} {'bulk/RCWA':>9s} {'fit_max':>7s}")
    for r in sorted(rs, key=lambda r: (r["P"], r["mech"], r["ratio"])):
        b = r["bulk"] / r["rcwa"] if r["bulk"] == r["bulk"] else float("nan")
        print(f"  {r['id']:14s} {r['round']:5s} {r['mech']:5s} {r['P']:3d} {r['H']:5.2f} {r['mat']:6s} {r['ratio']:6.3f} "
              f"{b:9.3f} {r['fit_max']:7.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
