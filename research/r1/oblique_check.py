#!/usr/bin/env python3
"""R1 mock review #3 (physics referee B, action 4): does an atom's group delay hold off normal incidence?

Every library atom is characterised at normal incidence (Gamma). A lens of NA 0.2 at f = 64.67 um sees
the edge sites lit at sin(theta) up to ~0.2-0.3. This re-solves ~15 kept atoms (amp >= 0.30) spanning the
stored 13-point library's delay range at sin(theta) = 0, 0.15, 0.30 (incidence in air, plane of incidence
phi = 0, and for PB also phi = 90 deg), 13 band points, and compares each atom's group delay with its
normal-incidence value:

  prop TiO2 H 1.0 on SiO2 (full-M10-B13, M 10): TE (E along y, t = ty0) and TM (tangential E along x,
      t = tx0), each its own delay.
  PB GaN H 1.0 on Al2O3 (full-B13, M 6), fin at rotation 0: Jones matrix from the two tangential inputs,
      cross-circular component as celeris.verify_pb_phase forms it (RCP in), at phi = 0 and 90 deg.

Solver convention (fixed 2026-12-18; the night-5 run had it wrong): off normal incidence, solve_rcwa_2d's
(Ex0, Ey0) are not Cartesian amplitudes, and tx0/ty0 are divided by the incident tangential Ex. For the
y input at phi = 0 the incident tangential Ey is 1/cos(theta), not 1 (checked in free space: |ty| = 1.0115
at sin 0.15, 1.0482 at sin 0.30), so the y-input column is rescaled to unit incident tangential field:
the factor is calibrated from a free-space solve (cos(theta) on the old engine; 1 after PR #64, which made
(Ex0, Ey0) the exact tangential field), so the script gives the same numbers on either engine. At phi = 90 deg
the y input has incident Ex ~ 1e-17 and the solver's ratio blows up (|t| ~ 1e17): the night-5 phi 90 rows
were numerical garbage. The phi 90 plane is therefore computed as phi = 0 with the fin rotated by 90 deg
(fill_x and fill_y swapped): rotating the whole problem (lattice P x P, isotropic media, incidence, RCP)
by 90 deg about z changes the cross-circular field only by a constant phase, so the delay is the same.
Atoms whose theta = 0 delay differs from the stored library value by more than UNWRAP_TOL_FS are
2*pi-ambiguous (strongly non-linear phase, e.g. stored fit RMS 0.40 rad); they are listed, and the
summary is given with and without them.

Reported per library and case: dtau = tau(theta) - tau(0) per atom (raw RMS / max), the same after
removing the across-atom mean (a uniform delay shift does not change a lens's achromatic behaviour,
only the span does), and the span of the picked atoms. Oblique incidence can open substrate diffraction
orders (P 300 nm on SiO2 at 470 nm: the -1 order propagates in the substrate once sin(theta) > ~0.11):
that is physics at the lens edge, not an error; the zero-order amplitude is recorded.

    python research/r1/oblique_check.py --smoke                            # seconds: plumbing only
    python research/r1/oblique_check.py --estimate                         # time one atom, extrapolate
    python research/r1/oblique_check.py --json research/r1/out/oblique.json   # the real run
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
sys.path.insert(0, str(HERE))
from pb_rotation import ls_slope, pick_atoms, unwrap_refined  # noqa: E402

OUT = HERE / "out"
C = 0.299792458  # um/fs
LIBS = (("tio2", "sio2", "prop", OUT / "full-M10-B13" / "prop-tio2-on-sio2-H1.00.json"),
        ("gan", "al2o3", "pb", OUT / "full-B13" / "pb-gan-on-al2o3-H1.00.json"))
# Mock review #4 (M5): the other mechanisms/materials at H 1.0 (select with --libs extra).
EXTRA = (("tio2", "sio2", "pb", OUT / "full-B13" / "pb-tio2-on-sio2-H1.00.json"),
         ("si3n4", "sio2", "pb", OUT / "full-B13" / "pb-si3n4-on-sio2-H1.00.json"),
         ("si3n4", "sio2", "prop", OUT / "full-B13" / "prop-si3n4-on-sio2-H1.00.json"))
SIN_THETA = (0.0, 0.15, 0.30)
SHAPES = {"Rectangle": "Rectangle", "Ellipse": "Ellipse", "pb": "Rectangle"}
UNWRAP_TOL_FS = 0.1  # theta 0 vs stored delay; larger = 2*pi-ambiguous unwrap, reported separately


def cases(kind):
    """(label, swap) channels, all at phi = 0. For prop each label is a polarisation; for PB a plane:
    "phi90" is the phi = 90 deg plane, computed as phi = 0 with the fin rotated 90 deg (swap = True)."""
    if kind == "prop":
        return [("TE", False), ("TM", False)]
    return [("phi0", False), ("phi90", True)]


_CY = {}


def y_scale(cel, lam, th):
    """Factor that puts the y-input column per unit incident tangential Ey at phi = 0: the x-input / y-input
    ratio of the zero-order transmission through free space (cos(theta) before PR #64, 1 after)."""
    key = (lam, th)
    if key not in _CY:
        air = cel.materials.air()
        st = cel.Rcwa2DStack(1.0, 1.0, [cel.RectCell2D(air, air, 0.5, 0.5, 0.1, cel.MetaShape.Rectangle, 0.5)])
        tx = cel.solve_rcwa_2d(air, st, air, lam, th, 0.0, 1 + 0j, 0j, 1, 1).tx0
        ty = cel.solve_rcwa_2d(air, st, air, lam, th, 0.0, 0j, 1 + 0j, 1, 1).ty0
        _CY[key] = tx / ty
    return _CY[key]


def field(cel, inc, stack, sub, lam, th, kind, label, M):
    """Complex zero-order transmission of the channel (plane of incidence phi = 0).

    The y input is rescaled so that both Jones columns are per unit incident tangential field (see the
    module docstring)."""
    cy = y_scale(cel, lam, th)
    if kind == "prop":
        if label == "TE":
            return cel.solve_rcwa_2d(inc, stack, sub, lam, th, 0.0, 0j, 1 + 0j, M, M).ty0 * cy
        return cel.solve_rcwa_2d(inc, stack, sub, lam, th, 0.0, 1 + 0j, 0j, M, M).tx0
    rx = cel.solve_rcwa_2d(inc, stack, sub, lam, th, 0.0, 1 + 0j, 0j, M, M)
    ry = cel.solve_rcwa_2d(inc, stack, sub, lam, th, 0.0, 0j, 1 + 0j, M, M)
    jxx, jyx, jxy, jyy = rx.tx0, rx.ty0, ry.tx0 * cy, ry.ty0 * cy
    s = 1 / math.sqrt(2)
    ex, ey = (jxx - 1j * jxy) * s, (jyx - 1j * jyy) * s
    return (ex - 1j * ey) * s  # cross-circular, as celeris circular_components


def job(a):
    import celeris as cel
    mat, sub, kind, P, H, M, lams, at = a
    pillar, substrate, air = cel.materials.by_name(mat), cel.materials.by_name(sub), cel.materials.air()
    shape = getattr(cel.MetaShape, SHAPES[at["shape"]])
    fx, fy = at["fill_x"], at["fill_y"]
    stacks = {sw: cel.Rcwa2DStack(P, P, [cel.RectCell2D(pillar, air, fy if sw else fx, fx if sw else fy, H,
                                                        shape, 0.5)]) for sw in (False, True)}
    chans = [(lab, sw, math.asin(s)) for lab, sw in cases(kind) for s in SIN_THETA]
    amp = {}

    def phase_at(lam):
        t = np.array([field(cel, air, stacks[sw], substrate, lam, th, kind, lab, M) for lab, sw, th in chans])
        amp[lam] = np.abs(t)
        return np.angle(t)

    t0 = time.time()
    ph, extra = unwrap_refined(lams, phase_at)
    rel = np.unwrap(np.angle(np.exp(1j * (ph - ph[:, :1]))), axis=0)
    ph = ph[:, :1] + rel
    om = [2 * math.pi * C / l for l in lams]
    taus = {}
    for k, (lab, phi, th) in enumerate(chans):
        taus.setdefault(lab, []).append(ls_slope(om, ph[:, k]))
    mean_amp = {}
    for k, (lab, _, _) in enumerate(chans):
        mean_amp.setdefault(lab, []).append(float(np.mean([amp[l][k] for l in lams])))
    return dict(shape=at["shape"], fill_x=at["fill_x"], fill_y=at["fill_y"], gd_stored_fs=at["gd_fs"],
                amp_stored=at["amp"], sin_theta=list(SIN_THETA), tau_fs=taus, mean_amp=mean_amp,
                n_extra_lams=extra, seconds=time.time() - t0)


def _stats(T):
    out = {}
    for k, s in enumerate(SIN_THETA):
        d = T[:, k] - T[:, 0]
        dc = d - d.mean()
        out[str(s)] = dict(dtau_rms_fs=float(np.sqrt(np.mean(d ** 2))), dtau_max_abs_fs=float(np.max(np.abs(d))),
                           dtau_mean_fs=float(d.mean()),
                           dtau_rms_common_removed_fs=float(np.sqrt(np.mean(dc ** 2))),
                           span_fs=float(T[:, k].max() - T[:, k].min()))
    return out


def summarise(rows, kind):
    """Per channel: theta-0 check against the stored library, then delay changes for all atoms and for the
    atoms whose theta-0 delay reproduces the stored one (consistent unwrap)."""
    out = {}
    stored = np.array([r["gd_stored_fs"] for r in rows])
    for lab, _ in cases(kind):
        T = np.array([r["tau_fs"][lab] for r in rows])  # [atom, sin_theta]
        mis = np.abs(T[:, 0] - stored)
        ok = mis <= UNWRAP_TOL_FS
        cs = dict(theta0_vs_stored_max_abs_fs=float(mis.max()),
                  theta0_vs_stored_max_abs_consistent_fs=float(mis[ok].max()) if ok.any() else None,
                  n_atoms=len(rows), n_consistent=int(ok.sum()),
                  ambiguous=[dict(shape=r["shape"], fill_x=r["fill_x"], fill_y=r["fill_y"],
                                  gd_stored_fs=r["gd_stored_fs"], tau0_fs=float(t0))
                             for r, t0, o in zip(rows, T[:, 0], ok) if not o],
                  all=_stats(T), consistent=_stats(T[ok]) if ok.sum() >= 2 else None)
        out[lab] = cs
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-atoms", type=int, default=15)
    ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--json", default=None)
    ap.add_argument("--libs", choices=("base", "extra"), default="base",
                    help="base: prop TiO2 + PB GaN (night 7); extra: PB TiO2, PB Si3N4, prop Si3N4 (review #4 M5)")
    ap.add_argument("--smoke", action="store_true", help="2 atoms, 3 wavelengths, M 3")
    ap.add_argument("--estimate", action="store_true",
                    help="time one full-settings atom at one wavelength and extrapolate, then exit")
    args = ap.parse_args()
    os.environ.setdefault("MKL_NUM_THREADS", "1")

    res = dict(script="oblique_check.py", sin_theta=list(SIN_THETA), libraries=[])
    for mat, sub, kind, path in (LIBS if args.libs == "base" else EXTRA):
        d = json.loads(path.read_text())
        P, H, M = d["period_um"], d["height_um"], d["M"]
        lo, hi = d["band_um"]
        n = 3 if args.smoke else d["n_band"]
        lams = [lo + (hi - lo) * i / (n - 1) for i in range(n)]
        atoms = pick_atoms(d["atoms"], 2 if args.smoke else args.n_atoms)
        Mu = 3 if args.smoke else M
        if args.estimate:
            import celeris as cel
            at = atoms[len(atoms) // 2]
            pillar, substrate, air = (cel.materials.by_name(mat), cel.materials.by_name(sub),
                                      cel.materials.air())
            stack = cel.Rcwa2DStack(P, P, [cel.RectCell2D(pillar, air, at["fill_x"], at["fill_y"], H,
                                                          getattr(cel.MetaShape, SHAPES[at["shape"]]), 0.5)])
            t0 = time.time()
            for lab, _ in cases(kind):
                for s in SIN_THETA:
                    field(cel, air, stack, substrate, lams[0], math.asin(s), kind, lab, M)
            dt = time.time() - t0
            per_atom = dt * n * 1.2
            print(f"{path.stem}: M {M}: one wavelength, all channels {dt:.1f} s (MKL threads as set) -> "
                  f"~{per_atom:.0f} s/atom, {len(atoms)} atoms ~{per_atom * len(atoms) / 60:.1f} min serial, "
                  f"~{per_atom * len(atoms) / 60 / min(args.procs, len(atoms)):.1f} min on "
                  f"{min(args.procs, len(atoms))} procs (if single-thread timing)")
            continue
        t0 = time.time()
        with Pool(min(args.procs, len(atoms))) as pool:
            rows = pool.map(job, [(mat, sub, kind, P, H, Mu, lams, at) for at in atoms])
        lib = dict(library=path.stem, kind=kind, material=mat, substrate=sub, period_um=P, height_um=H, M=Mu,
                   n_band=n, atoms=rows, seconds=time.time() - t0)
        lib["summary"] = summarise(rows, kind)
        res["libraries"].append(lib)
        print(f"{path.stem}  M {Mu}  {len(rows)} atoms  [{lib['seconds']:.0f} s]")
        for lab, cs in lib["summary"].items():
            print(f"   {lab}: theta0 vs stored max |d| {cs['theta0_vs_stored_max_abs_fs']:.3g} fs; "
                  f"{cs['n_consistent']}/{cs['n_atoms']} atoms within {UNWRAP_TOL_FS} fs"
                  + (f" (ambiguous: {[(a['shape'], round(a['fill_x'], 3)) for a in cs['ambiguous']]})"
                     if cs["ambiguous"] else ""))
            for part in ("all", "consistent"):
                if cs[part] is None:
                    continue
                for s in SIN_THETA:
                    v = cs[part][str(s)]
                    print(f"      [{part:10s}] sin {s:.2f}: dtau RMS {v['dtau_rms_fs']:.3f} (common removed "
                          f"{v['dtau_rms_common_removed_fs']:.3f}), max {v['dtau_max_abs_fs']:.3f}, mean "
                          f"{v['dtau_mean_fs']:+.3f} fs, span {v['span_fs']:.3f} fs", flush=True)
    if args.json and not args.estimate:
        Path(args.json).write_text(json.dumps(res, indent=1))
        print("wrote", args.json)
    return 0


if __name__ == "__main__":
    sys.exit(main())
