"""Round-2 pre-registered predictions (written 2026-12-06, BEFORE any round-2 library exists).

Round 1 (#57) tested only TiO2 propagation-phase libraries at H = 1 um, with an asymmetric
pass window. Round 2 tests the model out of sample on other materials, heights, both atom
kinds, and the period-vs-substrate question, with a SYMMETRIC window, using the FULLY
PREDICTIVE estimator (every fabricable grid atom; no RCWA information):
  prop: square + circular pillars, fills [w/P, 1 - w/P], n_g from grid_cache_M6.json
        (0.05 fill grid, linear interpolation), exactly as predict.py did for #57;
  PB:   rectangles on the 12 x 12 library fill grid with analyze.py's free-set rule
        (band-mean |sin(dphi/2)| >= 0.30 and band-min >= 0.05), tau = (tau_x + tau_y)/2.
Span = H (n_g,max - n_g,min) / c. The model scripts are unchanged since r1-prereg-v1.

Measurement protocol (registered here): CELERIS libraries built with sweep.py at 13 band
points (470-670 nm), the config's filters, span at the 0.30 amplitude threshold. The 25-point
convergence span and the span with the 0.45 rad linear-phase cut are reported alongside.
Pass: model/RCWA span in [0.90, 1.10]. Substrate test: RCWA spans of R2-1 and R2-2 differ
by <= 10 % of their mean (the model predicts them equal: the substrate enters only through P).
"""
import math
import numpy as np
import predict as Pm
import analyze as A

C = Pm.C
LIBS = [  # id, material, substrate, kind, H (um), P (um), w (um), M
    ("R2-1", "tio2", "sio2", "prop", 1.0, 0.25, 0.06, 10),
    ("R2-2", "tio2", "al2o3", "prop", 1.0, 0.25, 0.06, 10),
    ("R2-3", "si3n4", "sio2", "prop", 1.2, 0.25, 0.06, 6),
    ("R2-4", "gan", "al2o3", "prop", 0.8, 0.20, 0.06, 6),
    ("R2-5", "tio2", "sio2", "prop", 0.6, 0.30, 0.04, 10),
    ("R2-6", "tio2", "sio2", "pb", 0.7, 0.30, 0.06, 6),
    ("R2-7", "si3n4", "sio2", "pb", 1.3, 0.30, 0.06, 6),
]


def prop_span(mat, P, w, H):
    lo, hi = w / P, 1 - w / P
    a, b = Pm.rng(mat, P, [("rect", (max(lo, .1), min(hi, .9))), ("ellipse", (max(lo, .1), min(hi, .9)))])
    return H * (b - a) / C


def pb_span(mat, P, H):
    assert abs(P - 0.30) < 1e-9 and mat in ("tio2", "si3n4"), "PB n_eff cache exists for the R1 grids only"
    free = []
    for fx in A.grid_fills(P):
        for fy in A.grid_fills(P):
            nx, ny, _ = A.bloch(mat, P, "rect", fx, fy)
            dph = [2 * math.pi / l * H * (a - b) for l, a, b in zip(A.LAMS, nx, ny)]
            s = [abs(math.sin(x / 2)) for x in dph]
            if np.mean(s) >= 0.30 and min(s) >= 0.05:
                free.append(0.5 * H * (A.tau_per_um_from_n(nx) + A.tau_per_um_from_n(ny)))
    return max(free) - min(free)


def main():
    print("Round-2 predictions (fully predictive Bloch estimator; pass: model/RCWA in [0.90, 1.10])")
    print(f"{'id':5s} {'material/substrate':16s} {'kind':5s} {'H um':>5s} {'P nm':>5s} {'w nm':>5s} {'M':>3s} "
          f"{'span fs':>8s} {'pass range (RCWA fs)':>22s}")
    for i, mat, sub, kind, H, P, w, M in LIBS:
        sp = prop_span(mat, P, w, H) if kind == "prop" else pb_span(mat, P, H)
        print(f"{i:5s} {mat + '/' + sub:16s} {kind:5s} {H:5.2f} {P*1000:5.0f} {w*1000:5.0f} {M:3d} "
              f"{sp:8.2f} {sp/1.10:10.2f} - {sp/0.90:5.2f}")
    print("Substrate test: RCWA spans of R2-1 (silica) and R2-2 (sapphire), same P = 250 nm, w = 60 nm,")
    print("differ by <= 10 % of their mean (model: identical).")


if __name__ == "__main__":
    main()
