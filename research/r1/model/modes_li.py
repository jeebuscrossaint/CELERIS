"""Does the model's Fourier factorization explain its per-length bias? (mock review #3, physics referee
action 5; exploratory, after the G3 freeze; modes.py and every registered number untouched.)

modes.py builds the pillar-layer eigenproblem with Laurent's rule for every shape (one convolution
matrix [[eps]] for Ex, Ey and Ez). The CELERIS engine uses Li's inverse rule for plain rectangles
(rcwa2d.hpp): for D_x = eps E_x, E_x is normal to the x-walls, so along x use the inverse rule
[[1/eps]]^-1 and along y Laurent's rule (and the mirror for D_y); E_z stays Laurent (inverted [[eps]]).
For a rectangle in a uniform background this is closed form:
    E_xx = eps_b I + kron(inv(T_x[1/eps strip]) - eps_b I, T_y[rect_fy])
    E_yy = eps_b I + kron(T_x[rect_fx], inv(T_y[1/eps strip]) - eps_b I)
(index order p*N + q, as modes.py). Q = [[kx ky, E_yy - kx^2], [ky^2 - E_xx, -ky kx]].

For squares on a 4-fill grid (TiO2 P300, GaN P250, Si3N4 P300) and one PB-like rectangle 0.3 x 0.7 per
material (both polarisations), compute the fundamental Bloch n_g (modes.py's selection: highest-index
mode with zero-order content >= 0.02; n_g = c * slope of k0 n_eff over the 7 band samples) with Laurent
and Li at M = 4, 6, 8, 10, and a 1/M extrapolation (linear in 1/M over M = 6, 8, 10).
Compare Delta n_g = n_g(Laurent, M6) - n_g(Li, M) with the per-length bias of endcorr.txt
(Delta n_g = b c: prop GaN +0.012, Si3N4 +0.012, TiO2 +0.026; PB GaN +0.035, Si3N4 +0.023, TiO2 +0.133).

    ~/.venvs/celeris/bin/python research/r1/model/modes_li.py > research/r1/model/modes_li.txt
"""
import math
import os
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import modes  # noqa: E402

LAMS = modes.band()
MS = (4, 6, 8, 10)
COMBOS = (("tio2", 0.30), ("gan", 0.25), ("si3n4", 0.30))
FILLS = (0.30, 0.45, 0.60, 0.72)
PB_RECT = (0.30, 0.70)
ENDCORR = {("prop", "tio2"): 0.026, ("prop", "gan"): 0.012, ("prop", "si3n4"): 0.012,
           ("pb", "tio2"): 0.133, ("pb", "gan"): 0.035, ("pb", "si3n4"): 0.023}


def toeplitz(c, M):
    """T[m, j] = c(m - j) for orders -M..M; c holds orders -2M..2M."""
    i = np.arange(2 * M + 1)
    return c[(i[:, None] - i[None, :]) + 2 * M]


def rect_c(f, M):
    p = np.arange(-2 * M, 2 * M + 1)
    return f * np.sinc(p * f)


def layer_modes(eps_p, eps_b, fx, fy, period, lam, M, li):
    """(n_eff, w_x0, w_y0) of propagating modes, n_eff descending (modes.modes conventions)."""
    N = 2 * M + 1
    cx, cy = rect_c(fx, M), rect_c(fy, M)
    epsF = (eps_p - eps_b) * np.outer(cx, cy)
    epsF[2 * M, 2 * M] += eps_b
    pp = np.arange(-M, M + 1)
    P_, Q_ = np.meshgrid(pp, pp, indexing="ij")
    pf, qf = P_.ravel(), Q_.ravel()
    E = epsF[(pf[:, None] - pf[None, :]) + 2 * M, (qf[:, None] - qf[None, :]) + 2 * M]
    if li:
        I_N = np.eye(N)
        dinv = 1 / eps_p - 1 / eps_b
        ix = np.linalg.inv(toeplitz(dinv * cx + np.where(np.arange(-2 * M, 2 * M + 1) == 0, 1 / eps_b, 0), M))
        iy = np.linalg.inv(toeplitz(dinv * cy + np.where(np.arange(-2 * M, 2 * M + 1) == 0, 1 / eps_b, 0), M))
        Exx = eps_b * np.eye(N * N) + np.kron(ix - eps_b * I_N, toeplitz(cy, M))
        Eyy = eps_b * np.eye(N * N) + np.kron(toeplitz(cx, M), iy - eps_b * I_N)
    else:
        Exx = Eyy = E
    k0 = 2 * math.pi / lam
    kx = np.diag(2 * math.pi * pf / period / k0).astype(complex)
    ky = np.diag(2 * math.pi * qf / period / k0).astype(complex)
    Ei = np.linalg.inv(E)
    I = np.eye(N * N)
    Pm = np.block([[kx @ Ei @ ky, I - kx @ Ei @ kx], [ky @ Ei @ ky - I, -ky @ Ei @ kx]])
    Qm = np.block([[kx @ ky, Eyy - kx @ kx], [ky @ ky - Exx, -ky @ kx]])
    w, V = np.linalg.eig(Pm @ Qm)
    neff2 = -w
    z0 = (N * N) // 2
    out = []
    for i in range(len(w)):
        if neff2[i].real <= 0 or abs(neff2[i].imag) > 1e-3 * abs(neff2[i]):
            continue
        v = V[:, i]
        nrm = np.vdot(v, v).real
        out.append((math.sqrt(neff2[i].real), abs(v[z0]) ** 2 / nrm, abs(v[N * N + z0]) ** 2 / nrm))
    out.sort(key=lambda t: -t[0])
    return out


def ng(mat, fx, fy, period, M, li, pol):
    k = 1 if pol == "x" else 2
    om, ph = [], []
    for lam in LAMS:
        ms = [m for m in layer_modes(modes.eps_of(mat, lam), 1 + 0j, fx, fy, period, lam, M, li) if m[k] >= 0.02]
        n = ms[0][0] if ms else 1.0
        om.append(2 * math.pi * modes.C / lam)
        ph.append(2 * math.pi / lam * n)
    return modes.lstsq_slope(om, ph) * modes.C


def job(a):
    mat, P, fx, fy, pol, M, li = a
    return a, ng(mat, fx, fy, P, M, li, pol)


def main():
    jobs = []
    for mat, P in COMBOS:
        geoms = [("prop", f, f, "x") for f in FILLS] + [("pb", *PB_RECT, "x"), ("pb", *PB_RECT, "y")]
        for kind, fx, fy, pol in geoms:
            for M in MS:
                for li in (False, True):
                    jobs.append((mat, P, fx, fy, pol, M, li))
    with Pool(int(os.environ.get("NPROC", "16"))) as pool:
        R = dict(pool.imap_unordered(job, jobs))

    # sanity: Laurent here must reproduce modes.py exactly
    l6 = modes.delay_per_um("tio2", "rect", 0.6, 0.6, 0.3, 6)[0] * modes.C
    print(f"check: modes.py Laurent TiO2 P300 f0.60 M6 n_g {l6:.5f} vs this file {R[('tio2', 0.3, 0.6, 0.6, 'x', 6, False)]:.5f}"
          if ("tio2", 0.3, 0.6, 0.6, "x", 6, False) in R else
          f"check: modes.py Laurent TiO2 P300 f0.60 M6 n_g {l6:.5f} (fill not on this grid)")
    lt = ng("tio2", 0.6, 0.6, 0.3, 6, False, "x")
    print(f"       recomputed here (Laurent, f0.60): {lt:.5f}  diff {lt - l6:+.2e}\n")

    print(f"{'mat':6s} {'P':>4s} {'geom':>11s} {'pol':>3s} | {'n_g Laurent M4/6/8/10':>32s} | "
          f"{'n_g Li M4/6/8/10':>32s} | {'Li M->inf':>9s} | {'Lau6-Li6':>8s} {'Lau6-Li10':>9s} {'Lau6-Liinf':>10s}")
    summ = {}
    for mat, P in COMBOS:
        geoms = [("prop", f, f, "x") for f in FILLS] + [("pb", *PB_RECT, "x"), ("pb", *PB_RECT, "y")]
        for kind, fx, fy, pol in geoms:
            la = [R[(mat, P, fx, fy, pol, M, False)] for M in MS]
            lc = [R[(mat, P, fx, fy, pol, M, True)] for M in MS]
            x = 1 / np.array(MS[1:], float)
            inf = float(np.polyfit(x, lc[1:], 1)[1])
            d6, d10, dinf = la[1] - lc[1], la[1] - lc[3], la[1] - inf
            summ.setdefault((kind, mat), []).append((d6, d10, dinf))
            print(f"{mat:6s} {P:4.2f} {fx:.2f}x{fy:.2f} {pol:>3s} | " + " ".join(f"{v:7.4f}" for v in la) + " | "
                  + " ".join(f"{v:7.4f}" for v in lc) + f" | {inf:9.4f} | {d6:+8.4f} {d10:+9.4f} {dinf:+10.4f}")
    print("\nMean Delta n_g = n_g(Laurent M6, the model) - n_g(Li) vs the per-length bias b*c of endcorr.txt:")
    print(f"{'kind':4s} {'mat':6s} | {'vs Li M6':>8s} {'vs Li M10':>9s} {'vs Li inf':>9s} | {'endcorr b*c':>11s}")
    for (kind, mat), v in sorted(summ.items()):
        v = np.array(v).mean(0)
        print(f"{kind:4s} {mat:6s} | {v[0]:+8.4f} {v[1]:+9.4f} {v[2]:+9.4f} | {ENDCORR[(kind, mat)]:+11.4f}")
    print("(engine reference: M6 for all libraries except TiO2 prop at M10; PB delay = mean of x and y pol.)")


if __name__ == "__main__":
    main()
