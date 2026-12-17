"""End correction vs per-length bias of the Bloch model (mock review #3, physics referee action 5;
exploratory, after the G3 freeze; registered numbers untouched).

The model's per-atom delay is H * n_g / c: it has no interface (end) term. If interfaces matter, the
per-atom error  err(H) = model - RCWA  of ONE geometry followed across the 6 heights of a series has a
nonzero intercept a; a per-length index bias (mode solver vs engine factorization / truncation) shows
as a slope b (fs/um; Delta n_g = b * c). Fit err = a + b H per geometry, for geometries present at
>= 4 heights with phase-fit RMS <= 0.3 rad at every height used (clean delay lines), 13-point
libraries (TiO2 prop from full-M10-B13, per_atom_all.libraries). Summary per kind/material: median a
and b with a bootstrap 95 % CI over geometries (10 000 resamples, seed 1).

    ~/.venvs/celeris/bin/python research/r1/model/endcorr.py > research/r1/model/endcorr.txt
"""
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import per_atom_all as P  # noqa: E402
import modes  # noqa: E402

FIT_MAX = 0.3
MIN_H = 4


def boot_median(v, rng, n=10_000):
    b = np.median(rng.choice(v, size=(n, len(v)), replace=True), axis=1)
    return np.percentile(b, [2.5, 97.5])


def main():
    g = defaultdict(list)
    for d in P.libraries():
        meas, mod, lab, fit, _ = P.per_library(d)
        for m, o, l, f in zip(meas, mod, lab, fit):
            if f <= FIT_MAX:
                g[(d["kind"], d["material"], l)].append((d["height_um"], o - m))
    res = defaultdict(list)
    for k, v in g.items():
        if len(v) >= MIN_H:
            H, e = np.array(v).T
            b, a = np.polyfit(H, e, 1)
            res[(k[0], k[1])].append((a, b, len(v)))
    rng = np.random.default_rng(1)
    print(f"err = model - RCWA = a + b*H per geometry; geometries with >= {MIN_H} heights at phase-fit RMS "
          f"<= {FIT_MAX} rad")
    print(f"{'kind':4s} {'mat':6s} {'n geom':>6s} | {'a median (fs)':>13s} {'95% CI':>17s} | "
          f"{'b median (fs/um)':>16s} {'95% CI':>17s} | Delta n_g = b*c")
    for (kind, mat), v in sorted(res.items()):
        v = np.array(v)
        ca, cb = boot_median(v[:, 0], rng), boot_median(v[:, 1], rng)
        mb = np.median(v[:, 1])
        print(f"{kind:4s} {mat:6s} {len(v):6d} | {np.median(v[:, 0]):+13.3f} [{ca[0]:+.3f}, {ca[1]:+.3f}] | "
              f"{mb:+16.3f} [{cb[0]:+.3f}, {cb[1]:+.3f}] | {mb * modes.C:+.4f}")
    allv = np.array([x for v in res.values() for x in v])
    ca = boot_median(allv[:, 0], rng)
    print(f"all       {len(allv):6d} | {np.median(allv[:, 0]):+13.3f} [{ca[0]:+.3f}, {ca[1]:+.3f}] | "
          f"median |a| {np.median(np.abs(allv[:, 0])):.3f} fs")


if __name__ == "__main__":
    main()
