"""Achievable single-etch fraction per material/substrate (exploratory design guideline, 2026-12-06).

NOT a strict ceiling: the model under-predicts prop spans by ~5 % and single outlier atoms
can stretch a span (per_atom.txt), so measured libraries exceed it by 5-10 %.

The substrate fixes the largest period with no propagating substrate order
(P <= 0.95 lambda_min / n_sub, 10 nm steps: 300 nm on silica, 250 nm on sapphire). The
Bloch model then gives the largest delay-span fraction eta_PM a square/circular pillar
library can reach for a minimum feature w. Compared with the best measured eta_PM of the
R1 propagation-phase libraries (H >= 0.8 um, where the model is most accurate)."""
import json
from pathlib import Path
import predict as Pm

OUT = Path(__file__).resolve().parents[1] / "out"
SUBS = {"sio2": 0.30, "al2o3": 0.25}  # period rule of sweep.choose_period_um at 470 nm


def eta_model(mat, P, w):
    lo, hi = w / P, 1 - w / P
    a, b = Pm.rng(mat, P, [("rect", (max(lo, .1), min(hi, .9))), ("ellipse", (max(lo, .1), min(hi, .9)))])
    return Pm.FBW * (b - a) / (Pm.ncen(mat) - 1)


def best_measured(mat, sub):
    best = None
    for d in ("full", "full-M10", "control"):
        for f in (OUT / d).glob(f"prop-{mat}-on-{sub}-H*.json"):
            if d == "full" and mat == "tio2":
                continue  # TiO2 prop is quoted at M = 10 (full-M10), as in the paper
            r = json.loads(f.read_text())
            if r["height_um"] >= 0.8:
                e = r["curve"][0]["eta_pm"]
                if best is None or e > best[0]:
                    best = (e, f"{d}/{f.stem}")
    return best


print("model estimate of eta_PM at the largest substrate-allowed period (not a strict bound)")
print(f"{'material/substrate':18s} {'P max':>6s} {'eta w40':>8s} {'eta w60':>8s} {'eta w100':>8s}  best measured (prop, H>=0.8)")
for mat, sub in (("tio2", "sio2"), ("si3n4", "sio2"), ("gan", "al2o3"), ("tio2", "al2o3"), ("gan", "sio2")):
    P = SUBS[sub]
    m = best_measured(mat, sub)
    print(f"{mat + '/' + sub:18s} {P*1000:5.0f}  {eta_model(mat, P, .04):8.3f} {eta_model(mat, P, .06):8.3f} "
          f"{eta_model(mat, P, .10):8.3f}  {'-' if m is None else f'{m[0]:.3f} ({m[1]})'}")
