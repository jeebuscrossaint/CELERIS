"""Model predictions for the planned tests (zero free parameters; prop/polarization-
independent atoms only). eta_DL,model = (max n_g - min n_g)/(n_c - 1) over the
fabricable fills; span = H * (max n_g - min n_g)/c; eta_PM = 0.3509 * eta_DL.
n_g(f) is linearly interpolated on the 0.05 fill grid of grid_cache_M6.json."""
import json, math
import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
G = json.load(open(HERE / "grid_cache_M6.json"))
MAT = json.load(open(HERE / "materials_band.json"))
C = 0.299792458; FBW = 0.3509
LAMS = [0.47 + 0.2 * i / 6 for i in range(7)]
OM = np.array([2 * math.pi * C / l for l in LAMS])
FILLS = [round(0.10 + 0.05 * i, 4) for i in range(17)]

def ng(ns):
    ph = np.array([2 * math.pi / l * n for l, n in zip(LAMS, ns)])
    x = OM - OM.mean()
    return float(np.dot(x, ph - ph.mean()) / np.dot(x, x)) * C

def curve(mat, P, shape):
    return np.array(FILLS), np.array([ng(G[f"{mat}|{P:.2f}|{shape}|{f:.4f}"]) for f in FILLS])

def rng(mat, P, shapes_ranges):
    vals = []
    for shape, (lo, hi) in shapes_ranges:
        if lo > hi + 1e-9 or lo < 0.10 - 1e-9 or hi > 0.90 + 1e-9:
            continue
        f, g = curve(mat, P, shape)
        ff = np.linspace(lo, hi, 81)
        vals += list(np.interp(ff, f, g))
    return (min(vals), max(vals)) if vals else (float("nan"), float("nan"))

def ncen(mat):
    return MAT[mat][f"{LAMS[3]:.6f}"][0]

def main():
    out = []
    out.append("## B/C: square+circle pillars, span per um of height and eta vs period and min feature w")
    out.append("(fill range [w/P, 1-w/P]; P<=0.30 on silica and P<=0.25 on sapphire keep substrate orders evanescent)")
    out.append(f"{'mat':6s} {'P':>5s} {'w nm':>5s} {'fill':>11s} {'ng_min':>7s} {'ng_max':>7s} {'fs/um':>6s} {'etaDL':>6s} {'etaPM':>6s}")
    for mat in ("tio2", "si3n4", "gan"):
        for P in (0.20, 0.25, 0.30):
            for w in (0.04, 0.06, 0.08, 0.10):
                lo, hi = w / P, 1 - w / P
                a, b = rng(mat, P, [("rect", (max(lo, .1), min(hi, .9))), ("ellipse", (max(lo, .1), min(hi, .9)))])
                clip = "*" if lo < 0.1 or hi > 0.9 else " "
                e = (b - a) / (ncen(mat) - 1)
                out.append(f"{mat:6s} {P:5.2f} {w*1000:5.0f} {lo:5.2f}-{hi:4.2f}{clip} {a:7.3f} {b:7.3f} {(b-a)/C:6.2f} {e:6.3f} {FBW*e:6.3f}")
    out.append("(* fill range clipped to the 0.10-0.90 grid)")
    out.append("")
    out.append("## A: shape families at the R1 period, w = 60 nm (MetaShape conventions, shape_param 0.5)")
    out.append(f"{'mat':6s} {'P':>5s} {'family':28s} {'ng_min':>7s} {'ng_max':>7s} {'fs/um':>6s} {'etaDL':>6s} {'etaPM':>6s}")
    for mat, P in (("tio2", 0.30), ("gan", 0.25)):
        w = 0.06
        pil = (w / P, 1 - w / P)
        fam = {
            "pillars (square+circle)": [("rect", pil), ("ellipse", pil)],
            "holes (square+circle)": [("hole-rect", pil), ("hole-ellipse", pil)],
            "ring (fab: 0.25fP>=w)": [("ring", (4 * w / P, 1 - w / P))],
            "ring (ignoring fab)": [("ring", pil)],
            "cross (fab: 0.5fP>=w)": [("cross", (2 * w / P, 1 - w / P))],
            "pillars+holes": [("rect", pil), ("ellipse", pil), ("hole-rect", pil), ("hole-ellipse", pil)],
            "all fabricable": [("rect", pil), ("ellipse", pil), ("hole-rect", pil), ("hole-ellipse", pil),
                               ("ring", (4 * w / P, 1 - w / P)), ("cross", (2 * w / P, 1 - w / P))],
        }
        for name, sr in fam.items():
            a, b = rng(mat, P, sr)
            e = (b - a) / (ncen(mat) - 1)
            out.append(f"{mat:6s} {P:5.2f} {name:28s} {a:7.3f} {b:7.3f} {(b-a)/C:6.2f} {e:6.3f} {FBW*e:6.3f}")
    out.append("")
    out.append("## n_g(fill) curves")
    for mat, P in (("tio2", 0.30), ("tio2", 0.25), ("tio2", 0.20), ("gan", 0.25), ("si3n4", 0.30)):
        for shape in ("rect", "ellipse", "hole-rect", "ring", "cross"):
            k = f"{mat}|{P:.2f}|{shape}|0.1000"
            if k not in G: continue
            f, g = curve(mat, P, shape)
            out.append(f"{mat} P={P} {shape:10s} " + " ".join(f"{x:.2f}:{y:.2f}" for x, y in zip(f, g)))
    print("\n".join(out))


if __name__ == "__main__":
    main()
