"""Test a zero-free-parameter delay-line model of the R1 delay span against the
existing R1 outputs (36 `full` libraries + 4 `control`).

Models (none has a fitted parameter):
  DLphase : span = H (n - 1)/c, n = pillar phase index at lambda_c (paper's eta_DL = 1)
  DLgroup : span = H (n_g - 1)/c, n_g = pillar bulk group index (LS over band)
  EMT     : each atom = homogeneous slab with 2D Maxwell-Garnett index of its area
            fraction (prop only); tau = H/c d(omega n)/d(omega), LS over band
  BLOCH   : each atom = section of the infinite pillar array carrying ONLY its
            fundamental Gamma-point Bloch mode (modes.py, M=6, Laurent);
            tau = H/c d(omega n_eff)/d(omega). PB: tau = (tau_x + tau_y)/2,
            the phase of (e^{i phi_x} - e^{i phi_y})/2 away from retardance zeros.
Spans are evaluated on the atoms the RCWA library kept (same set as measured), and,
for BLOCH, also fully predictively ("BLOCHfree": prop = all 24 grid atoms; PB = grid
atoms whose model |sin(dphi/2)| has band-mean >= 0.30 and band-min >= 0.05).
"""
import json, math, glob, os, sys
from pathlib import Path
import numpy as np

C = 0.299792458
OUT = Path("/home/amarnath/Projects/CELERIS/research/r1/out")
HERE = Path(__file__).resolve().parent
M = int(os.environ.get("MODES_M", "6"))
cache = json.load(open(HERE / f"neff_cache_M{M}.json"))
LAMS = [0.47 + 0.2 * i / 6 for i in range(7)]
OM = np.array([2 * math.pi * C / l for l in LAMS])


def slope(y):
    x = OM - OM.mean()
    return float(np.dot(x, np.asarray(y) - np.mean(y)) / np.dot(x, x))


_MAT = json.load(open(HERE / "materials_band.json"))


def bulk_n(mat):
    """celeris.materials index at the band samples (cached in materials_band.json)."""
    return [_MAT[mat][f"{l:.6f}"][0] for l in LAMS]


NB = {m: bulk_n(m) for m in ("tio2", "si3n4", "gan")}


def tau_per_um_from_n(ns):
    return slope([2 * math.pi / l * n for l, n in zip(LAMS, ns)])  # fs/um


def key(mat, P, shape, fx, fy):
    return f"{mat}|{P:.2f}|{shape}|{fx:.6f}|{fy:.6f}"


def bloch(mat, P, shape, fx, fy):
    """(n_x list, n_y list, nmodes max) for geometry; handles fx>fy by symmetry."""
    if shape == "rect" and fx > fy + 1e-9:
        nx, ny, nm = bloch(mat, P, shape, fy, fx)
        return ny, nx, nm
    r = cache[key(mat, P, shape, fx, fy)]
    return [e["nx"] for e in r], [e["ny"] for e in r], max(max(e["nmx"], e["nmy"]) for e in r)


def grid_fills(P):
    fmin, fmax = 0.06 / P, 1 - 0.06 / P
    return [fmin + (fmax - fmin) * i / 11 for i in range(12)]


def snap(f, P):
    return min(grid_fills(P), key=lambda g: abs(g - f))


def emt_mg(eps_p, A):
    # 2D Maxwell-Garnett, cylinders in air, in-plane field
    e = eps_p
    return ((1 + A) * e + (1 - A)) / ((1 - A) * e + (1 + A))


def prop_atoms(d):
    """Assign shapes: builder emits (Rectangle, Ellipse) per fill; filters may drop one."""
    a = d["atoms"]; P = d["period_um"]; mat = d["material"]; H = d["height_um"]
    out = []; i = 0
    while i < len(a):
        f = a[i]["fill_x"]
        if i + 1 < len(a) and abs(a[i + 1]["fill_x"] - f) < 1e-9:
            out.append((a[i], "rect", False)); out.append((a[i + 1], "ellipse", False)); i += 2
        else:
            # single survivor: pick shape whose BLOCH delay is closer (flagged ambiguous)
            fs = snap(f, P)
            best = min(("rect", "ellipse"), key=lambda s: abs(
                H * tau_per_um_from_n(bloch(mat, P, s, fs, fs)[0]) - a[i]["gd_fs"]))
            out.append((a[i], best, True)); i += 1
    return out


def model_prop(d):
    P, H, mat = d["period_um"], d["height_um"], d["material"]
    meas, mb, me, amb, nmodes = [], [], [], 0, []
    for at, shape, ambiguous in prop_atoms(d):
        f = snap(at["fill_x"], P)
        nx, _, nm = bloch(mat, P, shape, f, f)
        mb.append(H * tau_per_um_from_n(nx))
        A = f * f if shape == "rect" else math.pi / 4 * f * f
        me.append(H * tau_per_um_from_n([math.sqrt(emt_mg(n * n, A)) for n in NB[mat]]))
        meas.append(at["gd_fs"]); amb += ambiguous; nmodes.append(nm)
    # fully predictive: all 24 grid atoms
    free = [H * tau_per_um_from_n(bloch(mat, P, s, f, f)[0])
            for f in grid_fills(P) for s in ("rect", "ellipse")]
    return np.array(meas), np.array(mb), np.array(me), free, amb, max(nmodes)


def model_pb(d):
    P, H, mat = d["period_um"], d["height_um"], d["material"]
    meas, mb, nmodes = [], [], []
    for at in d["atoms"]:
        fx, fy = snap(at["fill_x"], P), snap(at["fill_y"], P)
        nx, ny, nm = bloch(mat, P, "rect", fx, fy)
        mb.append(0.5 * H * (tau_per_um_from_n(nx) + tau_per_um_from_n(ny)))
        meas.append(at["gd_fs"]); nmodes.append(nm)
    free = []
    for fx in grid_fills(P):
        for fy in grid_fills(P):
            nx, ny, _ = bloch(mat, P, "rect", fx, fy)
            dph = [2 * math.pi / l * H * (a - b) for l, a, b in zip(LAMS, nx, ny)]
            s = [abs(math.sin(x / 2)) for x in dph]
            if np.mean(s) >= 0.30 and min(s) >= 0.05:
                free.append(0.5 * H * (tau_per_um_from_n(nx) + tau_per_um_from_n(ny)))
    return np.array(meas), np.array(mb), None, free, 0, max(nmodes)


def load(cfg):
    rows = []
    for p in sorted((OUT / cfg).glob("*.json")):
        d = json.load(open(p))
        if cfg == "full" and d["kind"] == "prop" and d["material"] == "tio2":
            d = json.load(open(OUT / "full-M10" / p.name))  # paper quotes TiO2 prop at M=10
        d["_cfg"] = cfg
        rows.append(d)
    return rows


def r2(y, yhat):
    y, yhat = np.asarray(y), np.asarray(yhat)
    return 1 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2)


def main():
    rows = load("full") + load("control")
    lines = []
    hdr = (f"{'library':30s} {'H':>4s} {'meas':>6s} {'DLph':>6s} {'DLgr':>6s} {'EMT':>6s} "
           f"{'BLOCH':>6s} {'Bfree':>6s} {'B/meas':>6s} {'atomR2':>6s} {'atRMS':>6s} {'off':>6s} {'nm':>3s} {'amb':>3s}")
    lines.append(hdr)
    rec = []
    for d in rows:
        H, mat, kind = d["height_um"], d["material"], d["kind"]
        span = d["curve"][0]["span_fs"]
        n = NB[mat]; nc = d["n_max"]
        dl_ph = H * (nc - 1) / C
        ng = tau_per_um_from_n(n) * C
        dl_gr = H * (ng - 1) / C
        meas, mb, me, free, amb, nm = (model_prop if kind == "prop" else model_pb)(d)
        b_span = mb.max() - mb.min()
        e_span = (me.max() - me.min()) if me is not None else float("nan")
        f_span = (max(free) - min(free)) if len(free) >= 2 else float("nan")
        off = float(np.mean(meas - mb))
        at_r2 = r2(meas, mb + off)  # after removing the common offset
        at_rms = float(np.sqrt(np.mean((meas - mb - off) ** 2)))
        name = f"{d['_cfg'][:4]}:{kind}-{mat}/{d['substrate']}"
        rec.append(dict(name=name, cfg=d["_cfg"], kind=kind, mat=mat, sub=d["substrate"], H=H,
                        P=d["period_um"], meas=span, dl_ph=dl_ph, dl_gr=dl_gr, ng=ng, emt=e_span,
                        bloch=b_span, bfree=f_span, at_r2=at_r2, at_rms=at_rms, off=off,
                        nmodes=nm, amb=amb, tpm=d["tucker_bound_fs"]))
        lines.append(f"{name:30s} {H:4.1f} {span:6.2f} {dl_ph:6.2f} {dl_gr:6.2f} {e_span:6.2f} "
                     f"{b_span:6.2f} {f_span:6.2f} {b_span/span:6.2f} {at_r2:6.2f} {at_rms:6.2f} {off:6.2f} {nm:3d} {amb:3d}")
    print("\n".join(lines))
    json.dump(rec, open(HERE / f"model_vs_meas_M{M}.json", "w"), indent=1)

    def stats(sel, col):
        y = np.array([r["meas"] for r in sel]); p = np.array([r[col] for r in sel])
        ok = np.isfinite(p)
        y, p = y[ok], p[ok]
        h = np.array([r["H"] for r in sel])[ok]
        e = p - y
        return (f"n={len(y):2d} RMS={np.sqrt(np.mean(e**2)):5.2f} fs  bias={np.mean(e):+5.2f} fs  "
                f"R2(span)={r2(y, p):5.2f}  R2(span/H)={r2(y/h, p/h):6.2f}  "
                f"median ratio={np.median(p/y):4.2f}  MAPE={100*np.mean(np.abs(e)/y):4.0f}%")

    print()
    full = [r for r in rec if r["cfg"] == "full"]
    for label, sel in [("all full", full), ("prop", [r for r in full if r["kind"] == "prop"]),
                       ("PB", [r for r in full if r["kind"] == "pb"]),
                       ("prop H>=0.8", [r for r in full if r["kind"] == "prop" and r["H"] >= 0.8]),
                       ("PB H>=0.8", [r for r in full if r["kind"] == "pb" and r["H"] >= 0.8]),
                       ("control", [r for r in rec if r["cfg"] == "control"])]:
        for col in ("dl_ph", "dl_gr", "emt", "bloch", "bfree"):
            if col == "emt" and "PB" in label:
                continue
            print(f"{label:12s} {col:6s} {stats(sel, col)}")
        print()


if __name__ == "__main__":
    main()
