#!/usr/bin/env python3
"""R1 mock review #2, item 6: full-wave check of a designed lens vs the local periodic approximation.

Every R1 aperture number (D_S, coverage.py) is computed in the LPA: each site radiates the field its
atom has in a periodic array. Here a whole cylindrical (1D) achromatic metalens is solved exactly with
RCWA as one supercell, and its focal Strehl is compared with the LPA prediction for the same design.

Geometry: TiO2 ridges on silica, light incident from the silica side, lens in air (as coverage.py, which
assumes a lens in air). Sub-cell period P, height H, TE and TM. 1D only: PB lenses need rotated 2D atoms,
so this checks propagation-phase lenses only.

  library : periodic ridge gratings, n_lib fills, 13 band points; per atom phase(omega), delay (LS slope),
            amplitude; kept if mean |t| >= 0.30 and phase-fit RMS <= 0.8 rad (the CELERIS prop filter).
  design  : sites x_j = (j - (n-1)/2) P, n = round(D/P); atom per site by coverage.py's cost (phase at the
            centre wavelength + delay + amplitude), offsets scanned (13 delay refs x 8 phase offsets);
            the scan keeps the pick with the best LPA band-minimum Strehl.
  LPA     : near field = piecewise constant u_j(lambda) over cell j.
  full    : the supercell (aperture + `--pad` um of bare substrate each side) solved at every band point.
Both near fields are reduced to their propagating plane-wave content (|k_x| <= k0) in the supercell's
order basis, sampled inside the aperture, and focused with the same functional as coverage.py:
  S(lambda) = |sum_x E(x) exp(i k sqrt(x^2 + f^2))|^2 / (sum_x |E(x)|)^2.
Reported per aperture and polarization: band-min S (LPA, full), the focal-intensity ratio full/LPA per
band point, and the focal phase error converted to a delay error.

    python research/r1/lens1d_check.py --smoke                     # seconds: plumbing only
    python research/r1/lens1d_check.py --json out/lens1d.json      # the real check (author go)
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import metric  # noqa: E402
from lpa_check import band, delay_fs  # noqa: E402

C = metric.C_UM_PER_FS


def library(cel, mats, P, H, fills, lams, M, pol):
    """Periodic ridge library: complex t at every band point, delay, phase at the centre, amplitude."""
    ridge, sub, air = mats
    T = np.array([[cel.solve_rcwa_1d(sub, cel.Rcwa1DStack(P, [cel.GratingLayer1D(ridge, air, f, H)]),
                                     air, l, 0.0, M, pol).t_amp[M] for l in lams] for f in fills])
    gd, rms = np.array([delay_fs(lams, t)[0] for t in T]), np.array([delay_fs(lams, t)[1] for t in T])
    amp = np.abs(T).mean(1)
    keep = (amp >= 0.30) & (rms <= 0.8)
    return dict(fills=np.asarray(fills)[keep], U=T[keep], gd=gd[keep], amp=amp[keep], rms=rms[keep])


def lpa_strehl(lib, idx, x, lams, f):
    u = lib["U"][idx]
    k = 2 * np.pi / np.asarray(lams)
    r = np.sqrt(x * x + f * f)
    field = (u * np.exp(1j * np.outer(r, k))).sum(0)
    return np.abs(field) ** 2 / np.abs(u).sum(0) ** 2


def design(lib, D, P, f, lams, lam_c, gd_weight=1.0, amp_weight=0.25, n_gd=13, n_phi=8):
    """Atom index per site (coverage.py's cost), best LPA band-minimum Strehl over the offset scan."""
    n = max(1, round(D / P))
    x = (np.arange(n) - (n - 1) / 2) * P
    sag = np.sqrt(x * x + f * f) - f
    req = (math.hypot(D / 2, f) - f) / C
    w = 2 * np.pi * C / np.asarray(lams)
    dw_half = 0.5 * abs(w[0] - w[-1])
    ic = int(np.argmin(np.abs(np.asarray(lams) - lam_c)))
    ph0 = np.angle(lib["U"][:, ic])
    k0 = 2 * np.pi / lams[ic]
    best = None
    for gref in np.linspace(lib["gd"].min(), lib["gd"].max() + req, n_gd):
        tgd = -sag / C + gref
        base = gd_weight * ((lib["gd"][None, :] - tgd[:, None]) * dw_half) ** 2 \
            + amp_weight * (1 - lib["amp"][None, :]) ** 2
        for po in np.linspace(0, 2 * np.pi, n_phi, endpoint=False):
            tphi = -k0 * sag + po
            cost = base + np.angle(np.exp(1j * (ph0[None, :] - tphi[:, None]))) ** 2
            idx = np.argmin(cost, axis=1)
            s = lpa_strehl(lib, idx, x, lams, f)
            if best is None or s.min() > best[1].min():
                best = (idx, s)
    return x, best[0], best[1]


def propagating_field(coef, L, lam, xs):
    """E(xs) from supercell order coefficients, keeping only orders with |k_x| <= k0 (air)."""
    m = np.arange(len(coef)) - (len(coef) - 1) // 2
    kx = 2 * np.pi * m / L
    ok = np.abs(kx) <= 2 * np.pi / lam
    return np.exp(1j * np.outer(xs, kx[ok])) @ np.asarray(coef)[ok]


def lpa_coefs(u, xc, P, L, Ms):
    """Order coefficients of the piecewise-constant LPA near field (cell j = u_j over [xc_j +- P/2])."""
    m = np.arange(-Ms, Ms + 1)
    return (u[None, :] * (P / L) * np.sinc(m[:, None] * P / L)
            * np.exp(-2j * np.pi * np.outer(m, xc) / L)).sum(1)


def focus(E, xs, lam, f):
    r = np.sqrt(xs * xs + f * f)
    a = np.sum(E * np.exp(2j * np.pi / lam * r))
    return a, float(np.abs(a) ** 2 / np.sum(np.abs(E)) ** 2)


def run(args):
    import celeris as cel
    mats = (cel.materials.by_name(args.material), cel.materials.by_name("sio2"), cel.materials.air())
    pols = {"TE": cel.Pol.TE, "TM": cel.Pol.TM}
    P, H, f = args.period, args.height, args.focal
    fmin, fmax = args.min_feature / P, 1 - args.min_feature / P
    fills = [fmin + (fmax - fmin) * i / (args.n_lib - 1) for i in range(args.n_lib)]
    lams = band(0.470, 0.670, args.n_band)
    _, wc, _ = metric.band(0.470, 0.670)
    lam_c = 2 * math.pi * C / wc
    out = dict(material=args.material, period_um=P, height_um=H, focal_um=f, n_band=args.n_band,
               M_cell=args.M, pad_um=args.pad, results={})
    for pname, pv in pols.items():
        t0 = time.time()
        lib = library(cel, mats, P, H, fills, lams, args.M, pv)
        res = dict(n_atoms=int(len(lib["gd"])), span_fs=float(lib["gd"].max() - lib["gd"].min()), apertures={})
        for D in args.apertures:
            x, idx, s_lpa_sites = design(lib, D, P, f, lams, lam_c)
            n = len(x)
            n_pad = 0 if args.validate else int(round(args.pad / P))
            N = n + 2 * n_pad
            L = N * P
            Ms = N * args.M
            xc = (np.arange(N) - (N - 1) / 2) * P          # cell centres, supercell frame (x = 0 on axis)
            if args.validate:  # identical atoms, no padding: the supercell IS the periodic grating
                idx = np.full_like(idx, int(np.argmax(lib["amp"])))
            # Segment centres are fractions of the period in [-0.5, 0.5] about x = 0 (as lpa_check.py),
            # the same frame as E(x) = sum_m t_amp[m] exp(+i 2 pi m x / L).
            segs = [cel.Segment1D(xc[n_pad + j] / L, lib["fills"][i] / N) for j, i in enumerate(idx)]
            xs = np.linspace(-D / 2, D / 2, int(D / P * args.samples_per_cell) + 1)
            row = dict(n_sites=n, n_cells=N, harmonics=Ms, S_lpa_sites=s_lpa_sites.tolist(),
                       S_lpa=[], S_full=[], I_ratio=[], dphase_rad=[], energy_t=[])
            for b, lam in enumerate(lams):
                r = cel.solve_rcwa_1d(mats[1], cel.Rcwa1DStack(L, [cel.GratingLayer1D(mats[0], mats[2], 0.0, H, segs)]),
                                      mats[2], lam, 0.0, Ms, pv)
                t = np.array(r.t_amp)
                u = np.zeros(N, complex)
                u[n_pad:n_pad + n] = lib["U"][idx, b]
                Ef = propagating_field(t, L, lam, xs)
                El = propagating_field(lpa_coefs(u, xc, P, L, Ms), L, lam, xs)
                af, sf = focus(Ef, xs, lam, f)
                al, sl = focus(El, xs, lam, f)
                row["S_full"].append(sf); row["S_lpa"].append(sl)
                row["I_ratio"].append(float(abs(af) ** 2 / abs(al) ** 2))
                row["dphase_rad"].append(float(np.angle(af / al)))
                row["energy_t"].append(float(r.sum_de))
            ph = np.unwrap(np.array(row["dphase_rad"]))
            om = 2 * np.pi * C / np.array(lams)
            xo = om - om.mean()
            row["focal_delay_err_fs"] = float(np.dot(xo, ph - ph.mean()) / np.dot(xo, xo))
            row["S_min_lpa"], row["S_min_full"] = min(row["S_lpa"]), min(row["S_full"])
            res["apertures"][str(D)] = row
            print(f"{pname} D {D:5.1f} um  cells {N:4d}  harmonics {Ms:5d}  S_min LPA {row['S_min_lpa']:.3f}  "
                  f"full {row['S_min_full']:.3f}  I_full/I_LPA {min(row['I_ratio']):.2f}-{max(row['I_ratio']):.2f}  "
                  f"focal delay err {row['focal_delay_err_fs']:+.2f} fs  [{time.time() - t0:.0f} s]", flush=True)
        out["results"][pname] = res
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--material", default="tio2")
    ap.add_argument("--period", type=float, default=0.30)
    ap.add_argument("--height", type=float, default=1.0)
    ap.add_argument("--min-feature", type=float, default=0.06)
    ap.add_argument("--focal", type=float, default=64.6665292094759, help="um (coverage.py's f)")
    ap.add_argument("--apertures", type=float, nargs="+", default=[12.0, 24.0])
    ap.add_argument("--pad", type=float, default=4.0, help="bare substrate each side of the aperture (um)")
    ap.add_argument("--n-lib", type=int, default=24)
    ap.add_argument("--n-band", type=int, default=13)
    ap.add_argument("--M", type=int, default=8, help="Fourier half-count per cell (supercell: N*M)")
    ap.add_argument("--samples-per-cell", type=int, default=8)
    ap.add_argument("--json", default=None)
    ap.add_argument("--validate", action="store_true",
                    help="every site the same atom, no padding: full must equal LPA (checks the plumbing)")
    ap.add_argument("--smoke", action="store_true", help="tiny settings: plumbing check in seconds")
    a = ap.parse_args()
    if a.smoke:
        a.apertures, a.n_lib, a.n_band, a.M, a.pad = [3.0], 8, 9, 3, 0.6  # >= 9 band points: unwrap
    out = run(a)
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
