#!/usr/bin/env python3
"""R1.6: how good is the local periodic approximation (LPA) for group delay?

Every R1 library characterizes an atom in an infinite array of copies of itself
(the LPA). In a lens, an atom's neighbours differ. This check measures the error
that causes for the GROUP DELAY, in 1D (ridges, TE and TM), where a supercell of
many different atoms is cheap to solve exactly with RCWA.

For each atom j of a 1D library (TiO2 ridges in air on silica, height H, sub-cell
period P, fills like the R1 `full` config):
  LPA      : tau_j from the periodic grating (period P) -- what a library stores.
  supercell: N atoms side by side in one period N*P; the transmitted field just below
             the layer, averaged over atom j's cell (= its local zero order), gives
             phase_j(omega) and tau_j. Arrangements: sorted by LPA delay (a lens-like
             ramp), random orders, and alternating extremes (worst-case neighbours).
Reported: per-atom |tau_sc - tau_lpa| (RMS, max) and the library SPAN error
(max - min over the atoms), per arrangement and polarization.

Uses Segment1D supercell layers and the complex order amplitudes t_amp (PR #61).
Field convention (selftest [22]): E(x) = sum_m t_amp[m] exp(+i 2 pi m x / Lambda).

    python research/r1/lpa_check.py --smoke          # seconds: plumbing only
    python research/r1/lpa_check.py > out/lpa.txt    # the real check (queued compute)
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import metric  # noqa: E402

C = metric.C_UM_PER_FS


def band(lo, hi, n):
    return [lo + (hi - lo) * i / (n - 1) for i in range(n)]


def delay_fs(lams, field):
    """LS slope of the unwrapped phase vs omega (fs) and the fit RMS (rad)."""
    om = np.array([2 * math.pi * C / l for l in lams])
    order = np.argsort(om)
    ph = np.unwrap(np.angle(np.asarray(field)[order]))
    x = om[order] - om.mean()
    s = float(np.dot(x, ph - ph.mean()) / np.dot(x, x))
    rms = float(np.sqrt(np.mean((ph - ph.mean() - s * x) ** 2)))
    return s, rms


def run(args):
    import celeris as cel
    pol = {"TE": cel.Pol.TE, "TM": cel.Pol.TM}
    ridge, sub, air = (cel.materials.by_name(args.material), cel.materials.by_name("sio2"),
                       cel.materials.air())
    P, H, N = args.period, args.height, args.n_atoms
    fmin, fmax = args.min_feature / P, 1 - args.min_feature / P
    fills = [fmin + (fmax - fmin) * i / (N - 1) for i in range(N)]
    lams = band(0.470, 0.670, args.n_band)
    rng = np.random.default_rng(args.seed)
    out = dict(material=args.material, period_um=P, height_um=H, n_atoms=N, fills=fills,
               n_band=args.n_band, M_cell=args.M, results={})
    for pname, pv in pol.items():
        # LPA: each atom in its own periodic grating.
        lpa, lpa_rms = [], []
        for f in fills:
            t = [cel.solve_rcwa_1d(air, cel.Rcwa1DStack(P, [cel.GratingLayer1D(ridge, air, f, H)]),
                                   sub, l, 0.0, args.M, pv).t_amp[args.M] for l in lams]
            tau, rms = delay_fs(lams, t)
            lpa.append(tau); lpa_rms.append(rms)
        lpa, lpa_rms = np.array(lpa), np.array(lpa_rms)
        arrangements = {"sorted": list(np.argsort(lpa)),
                        "alternating": [int(i) for pair in zip(np.argsort(lpa)[:N // 2],
                                                                np.argsort(lpa)[::-1][:N // 2])
                                        for i in pair]}
        for k in range(args.n_random):
            arrangements[f"random{k}"] = list(rng.permutation(N))
        res = {"lpa_fs": lpa.tolist(), "lpa_fit_rms_rad": lpa_rms.tolist(),
               "lpa_span_fs": float(lpa.max() - lpa.min())}
        L = N * P
        Ms = N * args.M
        m = np.arange(-Ms, Ms + 1)
        for name, perm in arrangements.items():
            segs = [cel.Segment1D(-0.5 + (i + 0.5) / N, fills[j] / N) for i, j in enumerate(perm)]
            fields = np.zeros((N, len(lams)), complex)
            for b, lam in enumerate(lams):
                r = cel.solve_rcwa_1d(air, cel.Rcwa1DStack(L, [cel.GratingLayer1D(ridge, air, 0.0, H, segs)]),
                                      sub, lam, 0.0, Ms, pv)
                t = np.array(r.t_amp)
                for i in range(N):
                    xc = (-0.5 + (i + 0.5) / N) * L
                    # cell average of E(x) over [xc - P/2, xc + P/2]: the local zero order
                    fields[i, b] = np.sum(t * np.exp(2j * math.pi * m * xc / L) * np.sinc(m * P / L))
            sc, sc_rms, sc_amin = np.zeros(N), np.zeros(N), np.zeros(N)
            for i, j in enumerate(perm):
                sc[j], sc_rms[j] = delay_fs(lams, fields[i])
                sc_amin[j] = float(np.abs(fields[i]).min())
            err = sc - lpa
            # Linear-phase cut (same 0.45 rad as the library reports): an atom whose phase
            # is not linear in omega, periodic OR in the supercell, is not a delay element.
            ok = (sc_rms <= args.rms_cut) & (lpa_rms <= args.rms_cut)
            cut = dict(n_atoms=int(ok.sum()))
            if ok.sum() >= 2:
                cut.update(rms_err_fs=float(np.sqrt(np.mean(err[ok] ** 2))),
                           max_err_fs=float(np.abs(err[ok]).max()),
                           span_fs=float(sc[ok].max() - sc[ok].min()),
                           span_err_fs=float((sc[ok].max() - sc[ok].min()) - (lpa[ok].max() - lpa[ok].min())))
            res[name] = dict(order=[int(j) for j in perm], sc_fs=sc.tolist(),
                             sc_fit_rms_rad=sc_rms.tolist(), sc_min_amp=sc_amin.tolist(),
                             rms_err_fs=float(np.sqrt(np.mean(err ** 2))),
                             max_err_fs=float(np.abs(err).max()),
                             span_fs=float(sc.max() - sc.min()),
                             span_err_fs=float((sc.max() - sc.min()) - (lpa.max() - lpa.min())),
                             rms_cut=cut)
        out["results"][pname] = res
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--material", default="tio2")
    ap.add_argument("--period", type=float, default=0.30)
    ap.add_argument("--height", type=float, default=1.0)
    ap.add_argument("--min-feature", type=float, default=0.06)
    ap.add_argument("--n-atoms", type=int, default=12)
    ap.add_argument("--n-band", type=int, default=13)
    ap.add_argument("--M", type=int, default=12, help="Fourier half-count per cell (supercell: N*M)")
    ap.add_argument("--n-random", type=int, default=5)
    ap.add_argument("--seed", type=int, default=20261205)
    ap.add_argument("--rms-cut", type=float, default=0.45,
                    help="linear-phase cut (rad) for the filtered error rows")
    ap.add_argument("--json", default=None, help="also write the full result here")
    ap.add_argument("--smoke", action="store_true", help="tiny settings: plumbing check in seconds")
    a = ap.parse_args()
    if a.smoke:
        a.n_atoms, a.n_band, a.M, a.n_random = 4, 5, 4, 1
    out = run(a)
    print(f"LPA check: {a.material} ridges, P = {a.period*1000:.0f} nm, H = {a.height} um, "
          f"{a.n_atoms} atoms, {a.n_band} band points, M = {a.M} per cell")
    for pname, res in out["results"].items():
        print(f"{pname}: LPA span {res['lpa_span_fs']:.3f} fs")
        print(f"  {'arrangement':12s} {'RMS err fs':>10s} {'max err fs':>10s} {'span fs':>8s} {'span err':>9s}")
        for name, r in res.items():
            if isinstance(r, dict):
                c = r["rms_cut"]
                cs = (f"  | cut<= {a.rms_cut} rad: {c['n_atoms']:2d} atoms RMS {c['rms_err_fs']:.3f} "
                      f"max {c['max_err_fs']:.3f} span err {c['span_err_fs']:+.3f}") if "rms_err_fs" in c else ""
                print(f"  {name:12s} {r['rms_err_fs']:10.3f} {r['max_err_fs']:10.3f} "
                      f"{r['span_fs']:8.3f} {r['span_err_fs']:+9.3f}{cs}")
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
