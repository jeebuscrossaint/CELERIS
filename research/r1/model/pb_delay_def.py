"""PB delay-definition check (exploratory, 2026-12-17; mock review #2 item 2 = review #1 item 7).

Question: the Bloch model gives a PB atom's delay as tau_avg = (tau_x + tau_y)/2. The RCWA library
(src/celeris/design/pb_achromatic.cpp:118-140) measures the least-squares slope of the unwrapped
arg(a_cross), a_cross = (t_x - t_y)/2. The two agree exactly only when |t_x| = |t_y|:
    e^{i phi_x} - e^{i phi_y} = 2i sin(D/2) e^{i (phi_x + phi_y)/2},  D = phi_x - phi_y.
For r = |t_y|/|t_x| != 1 (r frequency-independent), d arg(a_cross)/d omega = w tau_x + (1 - w) tau_y,
    w - 1/2 = (1 - r^2) / (2 (1 - 2 r cos D + r^2)),
so the error is (w - 1/2)(tau_x - tau_y), plus a term r' sin D / |1 - r e^{-iD}|^2 when r varies.

Data: the stored libraries keep only a_cross statistics (gd_fs, amp, power_band); complex t_x, t_y per
wavelength are NOT stored (checked: atom keys gd_fs, amp, power, power_band, fill_x, fill_y, shape,
fit_rms_rad, n_refined). So the RCWA side cannot be split into tau_x, tau_y without new solves.
Estimate used here, no engine compute: the single-mode Fabry-Perot slab of fp_model.py (each
polarisation a slab of its fundamental Bloch index n_x or n_y between air and the substrate, from
the existing neff_cache_M6.json) gives complex t_x, t_y with |t_x| != |t_y| from the interfaces. For
every atom the library kept (fills snapped to the model grid, as analyze.model_pb), compute
    tau_avg  = (slope arg t_x + slope arg t_y)/2   (the model's definition)
    tau_crs  = slope of unwrapped arg(t_x - t_y)   (the library's definition)
on the model's 7 band points, and the library span under each. The plain Bloch model (no
interfaces) has |t_x| = |t_y| = 1, so its two definitions are identical by construction.
celeris is imported only for the substrate index (materials), as fp_model.py does.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import fp_model as F  # noqa: E402

OUT = HERE.parent / "out"
DIRS = ("full-B13", "control-B13", "round2m6-B13")


def t_fp(ns, H, sub):
    """Complex single-mode FP slab transmission at the 7 model band points."""
    t = []
    for lam, n in zip(A.LAMS, ns):
        k = 2 * math.pi / lam
        n2 = F.nsub(sub, lam)
        r01, t01 = (1 - n) / (1 + n), 2 / (1 + n)
        r12, t12 = (n - n2) / (n + n2), 2 * n / (n + n2)
        e = np.exp(1j * k * n * H)
        t.append(t01 * t12 * e / (1 + r01 * r12 * e * e))
    return np.array(t)


def sl(z, nref, H):
    """Delay of z: unwrap arg(z) about the propagation phase k n_ref H (added back exactly). A plain
    np.unwrap of arg(z) slips by 2 pi on the 7-point band once k n H changes by > pi per step
    (e.g. n 2.4, H 1.5 um: 3.2 rad between the first two points)."""
    ph0 = np.array([2 * math.pi / l * n * H for l, n in zip(A.LAMS, nref)])
    return A.slope(ph0 + np.unwrap(np.angle(z * np.exp(-1j * ph0))))


def library(path):
    d = json.loads(path.read_text())
    P, H, mat, sub = d["period_um"], d["height_um"], d["material"], d["substrate"]
    avg, crs, ratio, small = [], [], [], 0
    for at in d["atoms"]:
        fx, fy = A.snap(at["fill_x"], P), A.snap(at["fill_y"], P)
        nx, ny, _ = A.bloch(mat, P, "rect", fx, fy)
        tx, ty = t_fp(nx, H, sub), t_fp(ny, H, sub)
        ac = (tx - ty) / 2
        if np.min(np.abs(ac)) < 0.05:
            small += 1
        nm = 0.5 * (np.array(nx) + np.array(ny))
        avg.append(0.5 * (sl(tx, nx, H) + sl(ty, ny, H)))
        crs.append(sl(ac, nm, H))
        ratio.append(np.abs(ty) / np.abs(tx))
    avg, crs = np.array(avg), np.array(crs)
    dd = crs - avg
    r = np.concatenate(ratio)
    return dict(name=f"{path.parent.name}/{path.stem}", n=len(avg), rms=float(np.sqrt(np.mean(dd ** 2))),
                max=float(np.max(np.abs(dd))), span_avg=float(np.ptp(avg)), span_crs=float(np.ptp(crs)),
                rlo=float(r.min()), rhi=float(r.max()), small=small, span_rcwa=d["curve"][0]["span_fs"])


def main():
    rows, skipped = [], []
    for sub in DIRS:
        for p in sorted((OUT / sub).glob("pb-*.json")):
            try:
                rows.append(library(p))
            except KeyError as e:
                skipped.append(f"{sub}/{p.stem} (no n_eff cache entry {e})")
    print(__doc__.split("\n\n")[0])
    print("Per-atom delay difference tau_crs - tau_avg in the single-mode FP slab model, on each library's "
          "kept atoms.\nspan_* = model span of the same atoms under each definition; dSpan = span_crs - span_avg; "
          "r = |t_y|/|t_x| range over atoms and band.\n")
    print(f"{'library':44s} {'n':>3s} {'RMS fs':>7s} {'max fs':>7s} {'span_avg':>8s} {'span_crs':>8s} "
          f"{'dSpan':>6s} {'r range':>11s} {'|a|<.05':>7s} {'RCWA span':>9s}")
    for x in rows:
        print(f"{x['name']:44s} {x['n']:3d} {x['rms']:7.3f} {x['max']:7.3f} {x['span_avg']:8.2f} "
              f"{x['span_crs']:8.2f} {x['span_crs'] - x['span_avg']:+6.2f} {x['rlo']:5.2f}-{x['rhi']:4.2f} "
              f"{x['small']:7d} {x['span_rcwa']:9.2f}")
    ds = np.array([x["span_crs"] - x["span_avg"] for x in rows])
    pa = np.array([x["rms"] for x in rows])
    print(f"\nAll {len(rows)} PB libraries: per-atom RMS difference median {np.median(pa):.3f} fs, "
          f"max {pa.max():.3f} fs; worst single atom {max(x['max'] for x in rows):.3f} fs.")
    print(f"Span change |dSpan|: median {np.median(np.abs(ds)):.3f} fs, max {np.abs(ds).max():.3f} fs; "
          f"libraries with |dSpan| > 0.1 fs: {int(np.sum(np.abs(ds) > 0.1))}.")
    if skipped:
        print("Skipped: " + "; ".join(skipped))
    print("\nReading: the frozen RCWA spans (memory/r1-g3-freeze.md) already use the arg(a_cross) definition "
          "(pb_achromatic.cpp:140), so they cannot change. What this bounds is the model-side mismatch: how much "
          "(tau_x + tau_y)/2 differs from what the library measures when |t_x| != |t_y|. Interface reflections are "
          "the only amplitude asymmetry in this estimate; multimode/resonant amplitude asymmetry is not captured "
          "(it would need t_x, t_y from RCWA: see the cost note in pb_delay_def.txt).")


if __name__ == "__main__":
    main()
