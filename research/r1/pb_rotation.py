#!/usr/bin/env python3
"""R1 mock review #3 (physics referee B, action 3): is a PB atom's group delay rotation-invariant?

The PB libraries characterise each fin at rotation 0 and assume rotating it by theta only adds the
geometric phase -2 theta (RCP in, cross-circular out) with an unchanged group delay. Rotation changes
the fin's footprint in the square lattice (near-field coupling to neighbours), so this is checked:

  for GaN PB H 1.0 (Al2O3) and TiO2 PB H 1.0 (SiO2), ~15 kept atoms (amp >= 0.30) spanning the stored
  13-point library's delay range, solve the ROTATED fin (celeris.verify_pb_phase: Jones matrix of the
  rotated cell, cross-circular component) at theta = 0, 22.5, 45, 90 deg over the 13 band points, and
  take the group delay of psi = arg(cross) + 2 theta (least-squares slope over the band, as the engine).

theta = 0 uses the analytic (separable) rectangle path; any nonzero theta goes through the rasterised
Laurent path (rcwa2d.hpp: rotation breaks the separable path). theta = 90 deg is the same physical fin
transposed, so its delay must equal theta = 0: its deviation is the rasterisation error at this M, the
floor below which a 22.5 / 45 deg difference is not physics.

Rotation is reached from Python only through verify_pb_phase, which needs an HwpAtom; HwpAtom has no
Python constructor, so the fin is made by find_hwp_atom on the 2 x 2 grid {fx, fy}^2 (the off-diagonal
cell wins: the square cells have no birefringence). If it returns the transposed fin, that is the same
atom rotated 90 deg: same delay, recorded.

    python research/r1/pb_rotation.py --smoke                          # seconds: plumbing only
    python research/r1/pb_rotation.py --json research/r1/out/pb-rotation.json   # the real run
"""
import argparse
import json
import math
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
C = 0.299792458  # um/fs
LIBS = (("gan", "al2o3", OUT / "full-B13" / "pb-gan-on-al2o3-H1.00.json"),
        ("tio2", "sio2", OUT / "full-B13" / "pb-tio2-on-sio2-H1.00.json"))
THETAS_DEG = (0.0, 22.5, 45.0, 90.0)
AMP_MIN = 0.30
REFINE_RAD = math.pi / 2  # insert a midpoint wavelength where the phase step exceeds this


def pick_atoms(atoms, n):
    """n kept atoms evenly spaced in delay rank, both extremes included."""
    kept = sorted((a for a in atoms if a["amp"] >= AMP_MIN), key=lambda a: a["gd_fs"])
    if len(kept) <= n:
        return kept
    idx = sorted(set(np.round(np.linspace(0, len(kept) - 1, n)).astype(int)))
    return [kept[i] for i in idx]


def ls_slope(om, ph):
    x = np.asarray(om) - np.mean(om)
    y = np.asarray(ph) - np.mean(ph)
    return float(np.dot(x, y) / np.dot(x, x))


def unwrap_refined(lams, phase_at, max_depth=4):
    """Phases at `lams` (any order of a sorted list), unwrapped through midpoint refinement.

    phase_at(lam) -> np.ndarray of wrapped phases (one per channel); channel 0 drives refinement,
    every channel is unwrapped on the same dense grid. Returns (array [len(lams), n_ch], n_extra)."""
    grid = {l: np.atleast_1d(phase_at(l)) for l in lams}
    extra = 0
    for _ in range(max_depth):
        ls = sorted(grid)
        new = []
        for a, b in zip(ls[:-1], ls[1:]):
            d = np.angle(np.exp(1j * (grid[b] - grid[a])))
            if np.max(np.abs(d)) > REFINE_RAD:
                new.append(0.5 * (a + b))
        if not new:
            break
        for l in new:
            grid[l] = np.atleast_1d(phase_at(l))
            extra += 1
    ls = sorted(grid)
    ph = np.unwrap(np.array([grid[l] for l in ls]), axis=0)
    pos = {l: i for i, l in enumerate(ls)}
    return np.array([ph[pos[l]] for l in lams]), extra


def bbox_half(fx, fy, th):
    """Half-extent (fraction of the period) of the rotated fin's bounding box along x and y."""
    c, s = abs(math.cos(th)), abs(math.sin(th))
    return 0.5 * (fx * c + fy * s), 0.5 * (fx * s + fy * c)


def job(a):
    """Solve one atom at every theta over the band. Returns a result dict."""
    import celeris as cel
    mat, sub, P, H, M, lams, lam_c, at = a
    pillar, substrate, air = cel.materials.by_name(mat), cel.materials.by_name(sub), cel.materials.air()
    fmin, fmax = sorted((at["fill_x"], at["fill_y"]))
    hwp = cel.find_hwp_atom(pillar, air, air, substrate, P, lam_c, H, fmin, fmax, 2, M)
    ths = [math.radians(t) for t in THETAS_DEG]
    eff = {}

    def phase_at(lam):
        pts = cel.verify_pb_phase(pillar, air, air, substrate, P, lam, hwp, ths, M)
        eff[lam] = [p.conversion_eff for p in pts]
        return np.array([math.radians(p.cross_phase_deg) + 2 * th for p, th in zip(pts, ths)])

    t0 = time.time()
    ph, extra = unwrap_refined(lams, phase_at)
    # relative unwrap per theta about theta 0 (small, smooth), so each theta shares theta 0's branch
    rel = np.unwrap(np.angle(np.exp(1j * (ph - ph[:, :1]))), axis=0)
    psi = ph[:, :1] + rel
    om = [2 * math.pi * C / l for l in lams]
    taus = [ls_slope(om, psi[:, k]) for k in range(len(ths))]
    return dict(fill_x=at["fill_x"], fill_y=at["fill_y"], gd_stored_fs=at["gd_fs"], amp_stored=at["amp"],
                hwp_fill=[hwp.fill_x, hwp.fill_y], transposed=abs(hwp.fill_x - at["fill_x"]) > 1e-9,
                theta_deg=list(THETAS_DEG), tau_fs=taus,
                mean_conv_eff=[float(np.mean([eff[l][k] for l in lams])) for k in range(len(ths))],
                bbox_half=[list(bbox_half(hwp.fill_x, hwp.fill_y, th)) for th in ths],
                n_extra_lams=extra, seconds=time.time() - t0)


def summarise(lib):
    rows = lib["atoms"]
    T = np.array([r["tau_fs"] for r in rows])  # [atom, theta]
    d0 = T[:, 0] - np.array([r["gd_stored_fs"] for r in rows])
    out = dict(theta0_vs_stored_max_abs_fs=float(np.max(np.abs(d0))), per_theta={})
    for k, th in enumerate(THETAS_DEG):
        d = T[:, k] - T[:, 0]
        out["per_theta"][str(th)] = dict(dtau_rms_fs=float(np.sqrt(np.mean(d ** 2))),
                                         dtau_max_abs_fs=float(np.max(np.abs(d))),
                                         span_fs=float(T[:, k].max() - T[:, k].min()),
                                         n_bbox_over_cell=int(sum(max(r["bbox_half"][k]) > 0.5 for r in rows)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-atoms", type=int, default=15)
    ap.add_argument("--procs", type=int, default=5, help="processes (each threads over 4 rotations)")
    ap.add_argument("--json", default=None)
    ap.add_argument("--smoke", action="store_true", help="2 atoms, 3 wavelengths, M 3, GaN only")
    ap.add_argument("--estimate", action="store_true",
                    help="time one full-settings atom at one wavelength and extrapolate, then exit")
    args = ap.parse_args()
    os.environ.setdefault("MKL_NUM_THREADS", "1")

    res = dict(script="pb_rotation.py", thetas_deg=list(THETAS_DEG), amp_min=AMP_MIN, libraries=[])
    for mat, sub, path in (LIBS[:1] if args.smoke else LIBS):
        d = json.loads(path.read_text())
        P, H, M = d["period_um"], d["height_um"], d["M"]
        lo, hi = d["band_um"]
        n = 3 if args.smoke else d["n_band"]
        lams = [lo + (hi - lo) * i / (n - 1) for i in range(n)]
        atoms = pick_atoms(d["atoms"], 2 if args.smoke else args.n_atoms)
        Mu = 3 if args.smoke else M
        if args.estimate:
            import celeris as cel
            pillar, substrate, air = (cel.materials.by_name(mat), cel.materials.by_name(sub),
                                      cel.materials.air())
            at = atoms[len(atoms) // 2]
            fmin, fmax = sorted((at["fill_x"], at["fill_y"]))
            t0 = time.time()
            hwp = cel.find_hwp_atom(pillar, air, air, substrate, P, d["lam_c_um"], H, fmin, fmax, 2, M)
            t1 = time.time()
            cel.verify_pb_phase(pillar, air, air, substrate, P, lams[0], hwp,
                                [math.radians(t) for t in THETAS_DEG], M)
            t2 = time.time()
            per_atom = (t1 - t0) + (t2 - t1) * n * 1.2  # ~20 % refined wavelengths
            print(f"{path.stem}: M {M}: find_hwp {t1 - t0:.1f} s, one wavelength x {len(THETAS_DEG)} thetas "
                  f"{t2 - t1:.1f} s -> ~{per_atom:.0f} s/atom, {len(atoms)} atoms ~{per_atom * len(atoms) / 60:.1f} "
                  f"min serial, ~{per_atom * len(atoms) / 60 / args.procs:.1f} min on {args.procs} procs")
            continue
        jobs = [(mat, sub, P, H, Mu, lams, d["lam_c_um"], at) for at in atoms]
        t0 = time.time()
        with Pool(args.procs) as pool:
            rows = pool.map(job, jobs)
        lib = dict(library=path.stem, material=mat, substrate=sub, period_um=P, height_um=H, M=Mu,
                   n_band=n, atoms=rows, seconds=time.time() - t0)
        lib["summary"] = summarise(lib)
        res["libraries"].append(lib)
        s = lib["summary"]
        print(f"{path.stem}  M {Mu}  {len(rows)} atoms  theta0 vs stored max |d| "
              f"{s['theta0_vs_stored_max_abs_fs']:.3g} fs  [{lib['seconds']:.0f} s]")
        for th, v in s["per_theta"].items():
            print(f"   theta {float(th):5.1f}: dtau RMS {v['dtau_rms_fs']:.3f} fs, max {v['dtau_max_abs_fs']:.3f} fs, "
                  f"span {v['span_fs']:.3f} fs, fins over cell edge {v['n_bbox_over_cell']}", flush=True)
    if args.json and not args.estimate:
        Path(args.json).write_text(json.dumps(res, indent=1))
        print("wrote", args.json)
    return 0


if __name__ == "__main__":
    sys.exit(main())
