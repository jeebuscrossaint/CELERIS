"""A-priori resonance flag (review #2 item 1; exploratory, post-freeze; rule fixed in DEVIATIONS
2026-12-17 BEFORE this was run).

Score s per atom: the RMS residual (rad) of a linear-in-omega fit to the unwrapped phase of the
zero-order transmission of a multimode Bloch section,
    t(omega) = sum_m w_m exp(i omega n_m H / c),
over the 7 band samples, summed over every propagating Bloch mode whose zero-order content
w_m >= 0.02 (modes.py, M 6). No RCWA scattering solve: interfaces are ignored, so s is a pure
mode-beating estimate. PB atoms: max of the x and y polarisations. Holes: permittivities swapped.
Flag if s >= 0.45 rad.

Tests: (a) per-atom AUC of s for RCWA phase-fit RMS > 0.7 rad (success = AUC >= 0.80);
(b) do the 4 problem libraries (holes, R2-6 TiO2 PB H0.7, TiO2 PB H1.2, H1.5) have a higher
flagged-atom fraction than every other library?
"""
import json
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

OUT = HERE.parent / "out"
LAMS = modes.band()
W_MIN = 0.02
FLAG = 0.45
BAD = 0.7
PROBLEM = {"holes-tio2-on-sio2-H1.00-P300-w60", "pb-tio2-on-sio2-H0.70-P300-w60",
           "pb-tio2-on-sio2-H1.20", "pb-tio2-on-sio2-H1.50"}
SHAPE = {"Rectangle": "rect", "Ellipse": "ellipse", "Cross": "cross", "pb": "rect"}


def libraries():
    """(name, path) of every 13-point library; TiO2 prop of the 36 from full-M10-B13 (freeze rule)."""
    libs = []
    for p in sorted((OUT / "full-B13").glob("*.json")):
        if p.stem.startswith("prop-tio2"):
            p = OUT / "full-M10-B13" / p.name
        libs.append((p.stem, p))
    for d in ("pw-B13", "shapes-B13", "round2m6-B13", "round2m10-B13", "control-B13"):
        for p in sorted((OUT / d).glob("*.json")):
            libs.append((f"{d.replace('-B13', '')}/{p.stem}" if d == "control-B13" else p.stem, p))
    return libs


def phase_rms(mlist_per_lam, H, k):
    """Linear-fit residual RMS (rad) of arg sum_m w_m exp(i k0 n_m H), pol index k (1 x, 2 y)."""
    om, ph = [], []
    for lam, ms in zip(LAMS, mlist_per_lam):
        sel = [m for m in ms if m[k] >= W_MIN]
        if not sel:
            return 0.0
        k0 = 2 * math.pi / lam
        n1 = sel[0][0]
        rel = sum(m[k] * np.exp(1j * k0 * (m[0] - n1) * H) for m in sel)
        om.append(2 * math.pi * modes.C / lam)
        ph.append((k0 * n1 * H, np.angle(rel)))
    base = np.array([a for a, _ in ph])
    rel = np.unwrap(np.array([b for _, b in ph]))
    y, x = base + rel, np.array(om)
    A = np.vstack([x - x.mean(), np.ones_like(x)]).T
    r = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    return float(np.sqrt(np.mean(r ** 2)))


def job(a):
    mat, P, shape, fx, fy, hole = a
    res = []
    for lam in LAMS:
        e = modes.eps_of(mat, lam)
        ep, eb = (1 + 0j, e) if hole else (e, 1 + 0j)
        res.append(modes.modes(ep, eb, shape, fx, fy, P, lam, 6))
    return a, res


def main():
    libs = libraries()
    rows, geoms = [], set()
    for name, p in libs:
        d = json.loads(p.read_text())
        mat = d["material"].lower().replace("₂", "2").replace("₃", "3").replace("₄", "4")
        hole = name.startswith("holes")
        for at in d["atoms"]:
            g = (mat, round(d["period_um"], 6), SHAPE[at["shape"]], round(at["fill_x"], 9),
                 round(at["fill_y"], 9), hole)
            geoms.add(g)
            rows.append(dict(lib=name, H=d["height_um"], pb=at["shape"] == "pb", g=g,
                             rms=at["fit_rms_rad"], amp=at["amp"], gd=at["gd_fs"]))
    print(f"{len(libs)} libraries, {len(rows)} atoms, {len(geoms)} geometries", flush=True)
    with Pool(int(os.environ.get("NPROC", "16"))) as pool:
        M = dict(pool.imap_unordered(job, sorted(geoms), chunksize=4))
    for r in rows:
        ml = M[r["g"]]
        sx = phase_rms(ml, r["H"], 1)
        r["s"] = max(sx, phase_rms(ml, r["H"], 2)) if r["pb"] else sx
        r["nm"] = max(sum(1 for m in ms if m[1] >= W_MIN) for ms in ml)

    s = np.array([r["s"] for r in rows]); bad = np.array([r["rms"] > BAD for r in rows])
    # AUC (Mann-Whitney, ties = 1/2)
    pos, neg = s[bad], s[~bad]
    auc = (np.sum(pos[:, None] > neg[None, :]) + 0.5 * np.sum(pos[:, None] == neg[None, :])) / (len(pos) * len(neg))
    fl = s >= FLAG
    print(f"\n(a) per atom: n {len(s)}, RCWA phase-fit RMS > {BAD} rad: {bad.sum()}")
    print(f"    AUC of s = {auc:.3f}  -> {'SUCCESS' if auc >= 0.80 else 'FAIL'} (rule: >= 0.80)")
    print(f"    flag s >= {FLAG}: flagged {fl.sum()}, sensitivity {np.mean(fl[bad]):.2f}, "
          f"specificity {np.mean(~fl[~bad]):.2f}, PPV {np.mean(bad[fl]) if fl.any() else float('nan'):.2f}")
    for lab, m in (("prop", np.array([not r["pb"] for r in rows])), ("pb", np.array([r["pb"] for r in rows]))):
        pp, nn = s[m & bad], s[m & ~bad]
        a2 = ((np.sum(pp[:, None] > nn[None, :]) + 0.5 * np.sum(pp[:, None] == nn[None, :])) / (len(pp) * len(nn))
              if len(pp) and len(nn) else float("nan"))
        print(f"    {lab:4s}: n {m.sum():4d}, bad {(m & bad).sum():3d}, AUC {a2:.3f}, "
              f"sens {np.mean(fl[m & bad]) if (m & bad).any() else float('nan'):.2f}, spec {np.mean(~fl[m & ~bad]):.2f}")
    # rank correlation
    rk = lambda v: np.argsort(np.argsort(v)).astype(float)
    rho = float(np.corrcoef(rk(s), rk(np.array([r["rms"] for r in rows])))[0, 1])
    print(f"    Spearman(s, RCWA phase-fit RMS) = {rho:.3f}")

    print("\n(b) per library: flagged fraction (s >= 0.45), RCWA bad fraction (> 0.7 rad), max s")
    lib = {}
    for r in rows:
        lib.setdefault(r["lib"], []).append(r)
    tab = []
    for name, rs in lib.items():
        tab.append((np.mean([x["s"] >= FLAG for x in rs]), np.mean([x["rms"] > BAD for x in rs]),
                    max(x["s"] for x in rs), len(rs), name))
    tab.sort(reverse=True)
    for f, b, mx, n, name in tab:
        print(f"  {'*' if name in PROBLEM else ' '} {name:44s} n {n:3d}  flagged {f:.2f}  bad {b:.2f}  max s {mx:.2f}")
    pf = [t[0] for t in tab if t[4] in PROBLEM]; of = [t[0] for t in tab if t[4] not in PROBLEM]
    sep = min(pf) > max(of)
    print(f"\n    problem libraries flagged fraction min {min(pf):.2f} vs others max {max(of):.2f} "
          f"-> separates: {'YES' if sep else 'NO'}")
    json.dump([{k: v for k, v in r.items() if k != "g"} | {"geom": list(r["g"])} for r in rows],
              open(OUT / "resonance-flag.json", "w"))


if __name__ == "__main__":
    main()
