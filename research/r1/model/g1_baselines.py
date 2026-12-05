"""Gate G1 (2026-12-05, logged in DEVIATIONS.md): the Bloch group-index model against the
waveguide estimates in the prior work, on the same 36 `full` libraries + 4 `control`.

Not pre-registered: added after Khalilian et al. (arXiv 2611.40198, 2026-11-30) was found.
Imports the pre-registered analyze.py unchanged and only adds columns.

Span estimates compared (all zero-parameter, all on the atoms the RCWA library kept):
  DLph  : H (n_bulk(lc) - 1)/c                  phase delay line (paper's eta_DL = 1)
  KHAL  : H (n_g,bulk - 1)/c                    Khalilian 2026 Eq. 6 ceiling (bulk group index;
                                                 identical to analyze.py's DLgr)
  REN   : H (n_eff,max - n_eff,min)/c at lc     Ren 2022 Eq. 1 form: Bloch-mode PHASE index
                                                 (PB: (n_x + n_y)/2), kept atoms
  REN*  : same, all grid atoms (fully predictive)
  BLOCH : H (n_g,max - n_g,min)/c               fundamental Bloch-mode GROUP index (ours), kept atoms
  BLOCH*: same, all grid atoms (analyze.py's Bfree)
lc = 0.57 um (band centre, 4th of the 7 band samples).

Period test: the 4 `control` libraries swap the substrate, which changes the period by the
period rule. For each, the predicted sign of (control - matching full) is compared with the
measured sign. A model that does not depend on the period predicts 0 (no sign).
"""
import math
import numpy as np
import analyze as A  # pre-registered, unchanged

C, LAMS, H_IDX = A.C, A.LAMS, 3
assert abs(LAMS[H_IDX] - 0.57) < 1e-9


def ren_prop(d):
    P, H, mat = d["period_um"], d["height_um"], d["material"]
    kept = []
    for at, shape, _ in A.prop_atoms(d):
        f = A.snap(at["fill_x"], P)
        kept.append(A.bloch(mat, P, shape, f, f)[0][H_IDX])
    free = [A.bloch(mat, P, s, f, f)[0][H_IDX] for f in A.grid_fills(P) for s in ("rect", "ellipse")]
    return H * (max(kept) - min(kept)) / C, H * (max(free) - min(free)) / C


def ren_pb(d):
    P, H, mat = d["period_um"], d["height_um"], d["material"]
    kept = []
    for at in d["atoms"]:
        fx, fy = A.snap(at["fill_x"], P), A.snap(at["fill_y"], P)
        nx, ny, _ = A.bloch(mat, P, "rect", fx, fy)
        kept.append(0.5 * (nx[H_IDX] + ny[H_IDX]))
    free = []
    for fx in A.grid_fills(P):  # same retardance filter as analyze.model_pb's free set
        for fy in A.grid_fills(P):
            nx, ny, _ = A.bloch(mat, P, "rect", fx, fy)
            dph = [2 * math.pi / l * H * (a - b) for l, a, b in zip(LAMS, nx, ny)]
            s = [abs(math.sin(x / 2)) for x in dph]
            if np.mean(s) >= 0.30 and min(s) >= 0.05:
                free.append(0.5 * (nx[H_IDX] + ny[H_IDX]))
    return H * (max(kept) - min(kept)) / C, H * (max(free) - min(free)) / C


def records():
    """One dict per library (36 full + 4 control): measured span and every estimate."""
    rows = A.load("full") + A.load("control")
    rec = []
    for d in rows:
        H, mat, kind = d["height_um"], d["material"], d["kind"]
        n = A.NB[mat]
        ng = A.tau_per_um_from_n(n) * C
        meas, mb, _, free, _, _ = (A.model_prop if kind == "prop" else A.model_pb)(d)
        ren, renf = (ren_prop if kind == "prop" else ren_pb)(d)
        rec.append(dict(
            cfg=d["_cfg"], kind=kind, mat=mat, sub=d["substrate"], H=H, P=d["period_um"],
            meas=d["curve"][0]["span_fs"],
            DLph=H * (d["n_max"] - 1) / C, KHAL=H * (ng - 1) / C, REN=ren, RENf=renf,
            BLOCH=float(mb.max() - mb.min()),
            BLOCHf=(max(free) - min(free)) if len(free) >= 2 else float("nan")))
    return rec


def main():
    rec = records()
    cols = ("DLph", "KHAL", "REN", "RENf", "BLOCH", "BLOCHf")

    print(f"{'library':28s} {'P':>4s} {'H':>4s} {'meas':>6s} " + " ".join(f"{c:>6s}" for c in cols))
    for r in rec:
        nm = f"{r['cfg'][:4]}:{r['kind']}-{r['mat']}/{r['sub']}"
        print(f"{nm:28s} {r['P']:4.2f} {r['H']:4.1f} {r['meas']:6.2f} "
              + " ".join(f"{r[c]:6.2f}" for c in cols))

    def stats(sel, col):
        y = np.array([r["meas"] for r in sel]); p = np.array([r[col] for r in sel])
        ok = np.isfinite(p); y, p = y[ok], p[ok]
        h = np.array([r["H"] for r in sel])[ok]; e = p - y
        return (f"n={len(y):2d} RMS={np.sqrt(np.mean(e**2)):5.2f} fs bias={np.mean(e):+5.2f} "
                f"R2={A.r2(y, p):5.2f} R2(/H)={A.r2(y/h, p/h):6.2f} "
                f"ratio med={np.median(p/y):4.2f} MAPE={100*np.mean(np.abs(e)/y):4.0f}%")

    full = [r for r in rec if r["cfg"] == "full"]
    print()
    for label, sel in [("all full", full), ("prop", [r for r in full if r["kind"] == "prop"]),
                       ("PB", [r for r in full if r["kind"] == "pb"]),
                       ("H>=0.8", [r for r in full if r["H"] >= 0.8])]:
        for c in cols:
            print(f"{label:9s} {c:6s} {stats(sel, c)}")
        print()

    print("Period test (control - matching full; sign agreement with measured):")
    score = {c: 0 for c in cols}
    for r in [r for r in rec if r["cfg"] == "control"]:
        m = [f for f in full if (f["kind"], f["mat"], f["H"]) == (r["kind"], r["mat"], r["H"])]
        if len(m) != 1:
            print("  no unique match for", r["kind"], r["mat"], r["sub"], r["H"]); continue
        f = m[0]; dm = r["meas"] - f["meas"]
        out = []
        for c in cols:
            dp = r[c] - f[c]
            ok = abs(dp) > 1e-9 and np.sign(dp) == np.sign(dm)
            score[c] += ok
            out.append(f"{c}={dp:+5.2f}{'✓' if ok else '✗'}")
        print(f"  {r['kind']}-{r['mat']} H{r['H']:.1f} {f['sub']}(P{f['P']:.2f})->{r['sub']}(P{r['P']:.2f}): "
              f"meas {dm:+5.2f} | " + " ".join(out))
    print("  signs right:", " ".join(f"{c} {score[c]}/4" for c in cols))


if __name__ == "__main__":
    main()
