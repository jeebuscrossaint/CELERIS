"""Single-mode Fabry-Perot variant of the Bloch model (exploratory, 2026-12-06; referee review #1).

The plain model takes tau = H n_g,B / c and ignores the layer's two interfaces. Here each atom
is a slab of index n_B(omega) (its fundamental Bloch-mode index, from the same n_eff cache)
between air and the substrate: t = t01 t12 e^{i phi} / (1 + r01 r12 e^{2 i phi}),
phi = omega n_B H / c, with normal-incidence Fresnel coefficients using n_B as the modal
index. tau = least-squares slope of arg t over the 7 band points (PB: mean of x and y).
Same fully predictive atom sets as BLOCHf. Tests whether interface reflections explain the
thin-H under-prediction."""
import math
import numpy as np
import analyze as A
import celeris as cel

SUBN = {}


def nsub(sub, lam):
    if sub not in SUBN:
        SUBN[sub] = cel.materials.by_name(sub)
    return complex(SUBN[sub].index(lam)).real


def tau_fp(ns, H, sub):
    ph = []
    for lam, n in zip(A.LAMS, ns):
        k = 2 * math.pi / lam; ns_ = nsub(sub, lam)
        r01, t01 = (1 - n) / (1 + n), 2 / (1 + n)          # air -> layer
        r12, t12 = (n - ns_) / (n + ns_), 2 * n / (n + ns_)  # layer -> substrate
        e = np.exp(1j * k * n * H)
        t = t01 * t12 * e / (1 + r01 * r12 * e * e)
        # unwrap relative to the single-pass phase k n H (fixed 2026-12-17: a plain np.unwrap of the
        # raw phase slipped by 2 pi for thick high-index pillars, step > pi between band samples)
        ph.append((k * n * H, np.angle(t * np.exp(-1j * k * n * H))))
    base = np.array([a for a, _ in ph])
    return A.slope(base + np.unwrap([b for _, b in ph]))  # A.slope regresses on A.OM, same (lambda) order


def free_span(d, fp):
    P, H, mat, sub = d["period_um"], d["height_um"], d["material"], d["substrate"]
    taus = []
    if d["kind"] == "prop":
        for f in A.grid_fills(P):
            for s in ("rect", "ellipse"):
                nx = A.bloch(mat, P, s, f, f)[0]
                taus.append(tau_fp(nx, H, sub) if fp else H * A.tau_per_um_from_n(nx))
    else:
        for fx in A.grid_fills(P):
            for fy in A.grid_fills(P):
                nx, ny, _ = A.bloch(mat, P, "rect", fx, fy)
                dph = [2 * math.pi / l * H * (a - b) for l, a, b in zip(A.LAMS, nx, ny)]
                s = [abs(math.sin(v / 2)) for v in dph]
                if np.mean(s) >= 0.30 and min(s) >= 0.05:
                    if fp:
                        taus.append(0.5 * (tau_fp(nx, H, sub) + tau_fp(ny, H, sub)))
                    else:
                        taus.append(0.5 * H * (A.tau_per_um_from_n(nx) + A.tau_per_um_from_n(ny)))
    return max(taus) - min(taus)


def main():
    rows = A.load("full")
    print(f"{'library':28s} {'H':>4s} {'RCWA':>6s} {'Bloch':>6s} {'Bloch+FP':>8s}")
    res = []
    for d in rows:
        m = d["curve"][0]["span_fs"]; b = free_span(d, False); f = free_span(d, True)
        res.append((d["kind"], d["height_um"], m, b, f))
        print(f"{d['kind'] + '-' + d['material'] + '/' + d['substrate']:28s} {d['height_um']:4.1f} {m:6.2f} {b:6.2f} {f:8.2f}")
    for lab, sel in (("all", res), ("H<=0.6", [r for r in res if r[1] <= 0.6]),
                     ("H>=0.8", [r for r in res if r[1] >= 0.8]),
                     ("prop H<=0.6", [r for r in res if r[1] <= 0.6 and r[0] == "prop"])):
        y = np.array([r[2] for r in sel])
        for k, name in ((3, "Bloch"), (4, "Bloch+FP")):
            p = np.array([r[k] for r in sel])
            print(f"{lab:12s} {name:9s} n={len(y):2d} RMS {np.sqrt(np.mean((p-y)**2)):.2f} fs  bias {np.mean(p-y):+.2f}  MAPE {100*np.mean(np.abs(p-y)/y):.0f}%")


if __name__ == "__main__":
    main()
