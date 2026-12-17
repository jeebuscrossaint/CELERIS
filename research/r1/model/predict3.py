"""Round-3 pre-registered predictions (written 2026-12-17, BEFORE any round-3 library or f/2 coverage
result exists). Mock review #3: the statistics referee found the dev set ties period to material and
substrate (GaN only at P 250 on Al2O3, TiO2/Si3N4 only at P 300 on SiO2) and the PB aperture chain is
post hoc; the editor asked for a prospective aperture test; the physics referee for an a-priori
resonance rule. Round 3 registers four tests.

T1 span (as #62): fully predictive Bloch estimator (prop: square + circular pillars, fills [w/P, 1-w/P],
   grid_cache_M6.json; PB: 12 x 12 rectangle grid, analyze.py free-set rule, tau = (tau_x + tau_y)/2).
   CELERIS libraries via sweep.py at 13 band points, span at the 0.30 amplitude threshold.
   Pass: model/RCWA span in [0.90, 1.10].
T2 PB aperture at f, fully a priori: D_pred from the MODEL span plus a tolerance tau_tol fixed now from
   the 22 development PB libraries (every one has standard-picker D_S = 20 um at f = 64.67 um, so
   tau_tol = tau_req(20 um, f)): tau_req(D_pred) = span_model + tau_tol, floored to the 2 um grid.
   Measured: coverage.py achromat d_s_contig_um at 13 band points. Pass: |D_S - D_pred| <= 4 um.
T3 library resonance rule (a priori, resonance_flag.py score s on the model's atom set: PB free set,
   prop all grid pillars): FLAGGED if the fraction of atoms with s >= 0.45 rad is >= 0.25. Prediction:
   a flagged library fails T1 or (PB) T2; an unflagged one passes T1 and (PB) T2. Scored as agreement.
T4 PB aperture at f/2 on the 22 development PB libraries (no f/2 result exists): D_pred(f/2) from each
   library's own 13-point RCWA span plus its own tolerance at f, tau_tol = tau_req(D_S,std(f), f) (the
   delay shortfall a Strehl-0.8 design tolerates is a band-phase quantity, independent of f), floored to
   the 2 um grid. Measured: coverage.py --focal-scale 0.5 achromat d_s_contig_um. Pass: |D_S - D_pred|
   <= 4 um. Success: >= 80 % of the libraries NOT flagged by the 12-17 library rule pass (the rule is T3's,
   applied to the stored library atoms of resonance_flag.txt: flagged fraction >= 0.25). All 22 reported.

    python research/r1/model/predict3.py > research/r1/model/predict3.txt
"""
import json
import math
import os
import re
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import modes  # noqa: E402
import predict2 as P2  # noqa: E402
import resonance_flag as RF  # noqa: E402
from ds_b13 import rows, ds  # noqa: E402
from ds_model import tau_req, d_of_tau  # noqa: E402

C = modes.C
F = 64.67
WIN, DWIN, FLAG_FRAC = (0.90, 1.10), 4.0, 0.25
LIBS = [  # id, material, substrate, kind, H (um), P (um), w (um), M
    ("R3-1", "gan", "sio2", "prop", 1.2, 0.30, 0.06, 6),
    ("R3-2", "si3n4", "sio2", "prop", 1.0, 0.20, 0.06, 6),
    ("R3-3", "gan", "sio2", "pb", 0.8, 0.30, 0.06, 6),
    ("R3-4", "tio2", "sio2", "pb", 1.0, 0.25, 0.06, 6),
    ("R3-5", "tio2", "sio2", "pb", 0.9, 0.30, 0.06, 6),
    ("R3-6", "tio2", "sio2", "pb", 1.1, 0.30, 0.06, 6),
    ("R3-7", "tio2", "sio2", "prop", 1.2, 0.25, 0.06, 10),
]


def pb_free(mat, P, H):
    """(fx, fy, tau) of the free-set PB rectangles (analyze.py rule, as predict2.pb_span)."""
    out = []
    for fx in A.grid_fills(P):
        for fy in A.grid_fills(P):
            nx, ny, _ = A.bloch(mat, P, "rect", fx, fy)
            dph = [2 * math.pi / l * H * (a - b) for l, a, b in zip(A.LAMS, nx, ny)]
            s = [abs(math.sin(x / 2)) for x in dph]
            if np.mean(s) >= 0.30 and min(s) >= 0.05:
                out.append((fx, fy, 0.5 * H * (A.tau_per_um_from_n(nx) + A.tau_per_um_from_n(ny))))
    return out


def flag_fraction(mat, P, w, H, kind):
    """Fraction of the model's atom set with mode-beating score s >= 0.45 rad (resonance_flag.py)."""
    if kind == "pb":
        geoms = [("rect", fx, fy) for fx, fy, _ in pb_free(mat, P, H)]
    else:
        lo, hi = w / P, 1 - w / P
        fills = [lo + (hi - lo) * i / 11 for i in range(12)]
        geoms = [(s, f, f) for f in fills for s in ("rect", "ellipse")]
    flagged = 0
    with Pool(int(os.environ.get("NPROC", "12"))) as pool:
        mls = pool.map(RF.job, [(mat, P, shape, fx, fy, False) for shape, fx, fy in geoms])
    for _, ml in mls:
        sx = RF.phase_rms(ml, H, 1)
        s = max(sx, RF.phase_rms(ml, H, 2)) if kind == "pb" else sx
        flagged += s >= RF.FLAG
    return flagged / len(geoms)


def main():
    tol0 = tau_req(20.0, F)
    print("ROUND 3 (pre-registered 2026-12-17). T1 pass: model/RCWA span in [0.90, 1.10]; "
          "T2/T4 pass: |D_S - D_pred| <= 4 um; T3 flag: fraction(s >= 0.45) >= 0.25")
    print(f"T2 tolerance fixed from the 22 dev PB libraries (all D_S,std = 20 um): tau_tol = {tol0:.3f} fs\n")
    print(f"{'id':5s} {'material/sub':12s} {'kind':4s} {'H':>4s} {'P':>4s} {'w':>3s} {'M':>3s} {'span':>6s} "
          f"{'T1 RCWA range':>13s} {'flagfr':>6s} {'T3':>7s} {'D_pred':>6s} {'T2 range':>9s}")
    for i, mat, sub, kind, H, P, w, M in LIBS:
        if kind == "prop":
            sp = P2.prop_span(mat, P, w, H)
        else:
            t = [x[2] for x in pb_free(mat, P, H)]
            sp = max(t) - min(t)
        ff = flag_fraction(mat, P, w, H, kind)
        t2 = ""
        if kind == "pb":
            g = 2 * math.floor(d_of_tau(sp + tol0, F) / 2)
            t2 = f"{g:6d} {g - DWIN:4.0f}-{g + DWIN:<4.0f}"
        print(f"{i:5s} {mat + '/' + sub:12s} {kind:4s} {H:4.2f} {P*1000:4.0f} {w*1000:3.0f} {M:3d} {sp:6.2f} "
              f"{sp/WIN[1]:6.2f}-{sp/WIN[0]:<6.2f} {ff:6.2f} {'FLAG' if ff >= FLAG_FRAC else 'clear':>7s} {t2}")

    print("\nT4: PB D_S at f/2 = 32.335 um (development libraries; RCWA span and own tolerance at f)")
    flags = {}
    for line in (HERE / "resonance_flag.txt").read_text().splitlines():
        m = re.match(r"^\s+\*?\s*(\S+)\s+n\s+\d+\s+flagged ([\d.]+)", line)
        if m:
            flags[m.group(1)] = float(m.group(2))
    print(f"{'library':44s} {'span':>5s} {'DS_std(f)':>9s} {'tau_tol':>7s} {'D_pred(f/2)':>11s} {'range':>9s} "
          f"{'flagfr':>6s}")
    n = 0
    for d in rows():
        if d["kind"] != "pb":
            continue
        name = (f"control/{d['_name']}" if d["_set"] == "control" else d["_name"])
        tol = tau_req(ds(d, "standard"), d["focal_um"])
        g = 2 * math.floor(d_of_tau(d["span_fs"] + tol, d["focal_um"] / 2) / 2)
        ff = flags[name]
        n += 1
        print(f"{d['_set'][:1]}:{d['_name']:42s} {d['span_fs']:5.2f} {ds(d, 'standard'):9.1f} {tol:7.2f} "
              f"{g:11d} {g - DWIN:4.0f}-{g + DWIN:<4.0f} {ff:6.2f}{'  FLAG' if ff >= FLAG_FRAC else ''}")
    print(f"({n} libraries)")


if __name__ == "__main__":
    main()
