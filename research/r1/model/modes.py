"""Fundamental Bloch mode of an infinite square array of dielectric pillars at Gamma.

Zero-free-parameter delay-line model for R1. A pillar array of height H is treated
as a section of a 2D-periodic waveguide that carries ONE mode (the fundamental,
highest-index mode with nonzero zero-order content). Its transmitted phase is
phi(omega) = omega * n_eff(omega) * H / c, so the atom's group delay is the
least-squares slope of phi over the band samples, exactly as CELERIS fits it.
Interfaces (Fresnel, Fabry-Perot) and higher Bloch modes are ignored.

The eigenproblem is the RCWA layer eigenproblem (Rumpf's normalized P/Q form),
normal incidence, Laurent factorization, M harmonics each way. The pillar
material permittivity comes from celeris.materials (no RCWA solve is called).
"""
from __future__ import annotations

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

C = 0.299792458  # um/fs

_mat_cache = {}


_MAT = json.load(open(Path(__file__).resolve().parent / "materials_band.json"))


def eps_of(name: str, lam: float) -> complex:
    """Permittivity from materials_band.json (celeris.materials values at the 7 band
    samples, dumped once). Only the band samples are available."""
    if name == "air":
        return 1.0 + 0j
    n, k = _MAT[name][f"{lam:.6f}"]
    return complex(n, k) ** 2


def _coeffs(shape: str, fx: float, fy: float, M: int, ngrid: int = 512):
    """Fourier coefficients of the pillar indicator function, orders -2M..2M."""
    K = 2 * M
    p = np.arange(-K, K + 1)
    if shape == "rect":
        cx = fx * np.sinc(p * fx)
        cy = fy * np.sinc(p * fy)
        return np.outer(cx, cy)  # [p, q]
    # non-separable shapes: supersampled raster (CELERIS MetaShape conventions,
    # shape_param 0.5: ring inner radius = 0.5 outer; cross arm width = 0.5 fill)
    s = (np.arange(ngrid) + 0.5) / ngrid - 0.5
    X, Y = np.meshgrid(s, s, indexing="ij")
    r2 = (X / (fx / 2)) ** 2 + (Y / (fy / 2)) ** 2
    if shape == "ellipse":
        ind = (r2 < 1.0).astype(float)
    elif shape == "ring":
        ind = ((r2 < 1.0) & (r2 >= 0.25)).astype(float)
    elif shape == "cross":
        w = 0.5 * fx
        ind = (((np.abs(X) < fx / 2) & (np.abs(Y) < w / 2)) |
               ((np.abs(Y) < fy / 2) & (np.abs(X) < w / 2))).astype(float)
    else:
        raise ValueError(shape)
    F = np.fft.fft2(ind) / ngrid**2
    # orders -K..K; account for half-cell shift (sample centres) -> origin at cell centre
    idx = p % ngrid
    G = F[np.ix_(idx, idx)]
    ph = np.exp(1j * math.pi * p * (1 - 1.0 / ngrid))  # shift so cell spans [-.5,.5]
    G = G * np.outer(ph, ph)
    return G.real


def modes(eps_p: complex, eps_b: complex, shape: str, fx: float, fy: float,
          period: float, lam: float, M: int = 6):
    """Return list of (n_eff, w_x0, w_y0) for propagating modes, sorted by n_eff desc.

    w_x0, w_y0: fraction of the eigenvector norm in the zero-order Ex / Ey harmonic.
    """
    N = 2 * M + 1
    ind = _coeffs_cached(shape, round(fx, 9), round(fy, 9), M)
    epsF = (eps_p - eps_b) * ind
    epsF[2 * M, 2 * M] += eps_b
    # convolution matrix
    pp = np.arange(-M, M + 1)
    P_, Q_ = np.meshgrid(pp, pp, indexing="ij")
    pf, qf = P_.ravel(), Q_.ravel()
    E = epsF[(pf[:, None] - pf[None, :]) + 2 * M, (qf[:, None] - qf[None, :]) + 2 * M]
    k0 = 2 * math.pi / lam
    kx = np.diag(2 * math.pi * pf / period / k0).astype(complex)
    ky = np.diag(2 * math.pi * qf / period / k0).astype(complex)
    Ei = np.linalg.inv(E)
    I = np.eye(N * N)
    P = np.block([[kx @ Ei @ ky, I - kx @ Ei @ kx], [ky @ Ei @ ky - I, -ky @ Ei @ kx]])
    Q = np.block([[kx @ ky, E - kx @ kx], [ky @ ky - E, -ky @ kx]])
    w, V = np.linalg.eig(P @ Q)
    neff2 = -w
    z0 = (N * N) // 2
    out = []
    for i in range(len(w)):
        if neff2[i].real <= 0 or abs(neff2[i].imag) > 1e-3 * abs(neff2[i]):
            continue
        v = V[:, i]
        nrm = np.vdot(v, v).real
        out.append((math.sqrt(neff2[i].real), abs(v[z0]) ** 2 / nrm,
                    abs(v[N * N + z0]) ** 2 / nrm))
    out.sort(key=lambda t: -t[0])
    return out


@lru_cache(maxsize=None)
def _coeffs_cached(shape, fx, fy, M):
    return _coeffs(shape, fx, fy, M)


def fundamental(eps_p, eps_b, shape, fx, fy, period, lam, M=6, pol="x", thr=0.02):
    """n_eff of the highest-index mode with zero-order content in `pol` >= thr.

    Also returns the number of modes with zero-order content >= thr in that pol
    (a multimode diagnostic)."""
    ms = modes(eps_p, eps_b, shape, fx, fy, period, lam, M)
    k = 1 if pol == "x" else 2
    sel = [m for m in ms if m[k] >= thr]
    if not sel:
        return 1.0, 0
    return sel[0][0], len(sel)


def lstsq_slope(x, y):
    x = np.asarray(x); y = np.asarray(y)
    A = np.vstack([x - x.mean(), np.ones_like(x)]).T
    return np.linalg.lstsq(A, y, rcond=None)[0][0]


def band(lo=0.47, hi=0.67, n=7):
    return [lo + (hi - lo) * i / (n - 1) for i in range(n)]


def delay_per_um(mat, shape, fx, fy, period, M=6, pol="x", lams=None):
    """Group delay per um of height [fs/um] = slope of omega*n_eff/c over the band."""
    lams = lams or band()
    om = [2 * math.pi * C / l for l in lams]
    ph, nm = [], []
    for l in lams:
        n, k = fundamental(eps_of(mat, l), 1.0 + 0j, shape, fx, fy, period, l, M, pol)
        ph.append(2 * math.pi / l * n)  # phase per um
        nm.append(k)
    return lstsq_slope(om, ph), ph, max(nm)


if __name__ == "__main__":
    # quick convergence check
    for M in (4, 6, 8):
        for shape in ("rect", "ellipse"):
            t, ph, nm = delay_per_um("tio2", shape, 0.6, 0.6, 0.3, M)
            print(M, shape, f"tau/um={t:.4f} fs/um  n_g={t*C:.4f}  nmodes={nm}")
