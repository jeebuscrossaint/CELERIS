"""Strehl-limited aperture D_S on the 13-band-point libraries (night 3, 2026-12-14). Exploratory.

Reads out/coverage-*-B13 (TiO2 prop at M = 10 from coverage-full-M10-B13, as analyze.load does).
For each library: span, span-based aperture D_lib (metric.md Eq. 2, f = 64.67 um), and D_S (largest
2 um-grid diameter with band-minimum Strehl >= 0.8, contiguous from 4 um) for the standard picker
(gd_weight 0) and the achromatic picker (gd_weight 1). Answers referee review #1 item 2: does the span
bind the aperture, and for which kind of library?

    python research/r1/model/ds_b13.py > research/r1/model/ds_b13.txt
"""
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent.parent / "out"
GRID_MAX = 48  # largest diameter on coverage.py's grid
SETS = ("full", "control", "pw", "shapes", "round2m10", "round2m6")


def rows():
    m10 = OUT / "coverage-full-M10-B13"
    out = []
    for s in SETS:
        for f in sorted((OUT / f"coverage-{s}-B13").glob("*.json")):
            if s == "full" and f.name.startswith("prop-tio2") and (m10 / f.name).exists():
                f = m10 / f.name
            d = json.loads(f.read_text())
            d["_set"] = s
            d["_name"] = f.stem
            out.append(d)
    return out


def ds(d, design):
    return d["designs"][design]["d_s_contig_um"]


def main():
    R = rows()
    print(f"{'set':9s} {'library':42s} {'M':>2s} {'span':>5s} {'D_lib':>5s} {'DS_std':>6s} {'DS_ach':>6s} "
          f"{'ach/lib':>7s} {'ach/std':>7s}")
    for d in R:
        a, s = ds(d, "achromat"), ds(d, "standard")
        print(f"{d['_set']:9s} {d['_name']:42s} {d['M']:2d} {d['span_fs']:5.2f} {d['d_lib_um']:5.1f} "
              f"{s:6.0f} {a:6.0f} {a / d['d_lib_um']:7.2f} {a / s:7.2f}")
    print()
    capped = [d["_name"] for d in R if ds(d, "achromat") >= GRID_MAX]
    print(f"libraries at the {GRID_MAX} um grid cap (D_S is a lower bound): {capped or 'none'}")
    print()
    print("Summary (achromatic picker; D_S contiguous; median [min, max]):")
    for kind in ("prop", "pb", "holes", "cross"):
        sel = [d for d in R if d["kind"] == kind]
        if not sel:
            continue
        r = np.array([ds(d, "achromat") / d["d_lib_um"] for d in sel])
        a = np.array([ds(d, "achromat") for d in sel])
        g = np.array([ds(d, "achromat") / ds(d, "standard") for d in sel])
        lib = np.array([d["d_lib_um"] for d in sel])
        sp = np.array([d["span_fs"] for d in sel])
        cc = np.corrcoef(sp, a)[0, 1] if len(sel) > 2 and a.std() > 0 else float("nan")
        print(f"  {kind:5s} n={len(sel):2d}  D_S {np.median(a):4.0f} um [{a.min():.0f}, {a.max():.0f}]  "
              f"D_lib {np.median(lib):4.1f} [{lib.min():.1f}, {lib.max():.1f}]  "
              f"D_S/D_lib {np.median(r):4.2f} [{r.min():.2f}, {r.max():.2f}]  "
              f"achromat/standard {np.median(g):4.2f}  corr(span, D_S) {cc:+.2f}")
    print()
    print("Reading: D_S/D_lib < 1 means the span is not what limits the aperture (coverage of the")
    print("phase-delay plane binds); D_S/D_lib >= 1 means the span limit is reached (D_S can exceed D_lib")
    print("because Strehl >= 0.8 tolerates residual delay error, while D_lib assumes none).")


if __name__ == "__main__":
    main()
