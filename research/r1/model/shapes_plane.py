"""Test-A framing: does shape diversity decorrelate phase (n_eff at lambda_c) from delay (n_g)?
For TiO2 P=0.30 and GaN P=0.25 (fabricable fills, w=60 nm), bin atoms by n_eff(lambda_c)
and report the n_g spread available at fixed n_eff, per family and for the union."""
import json, math
import numpy as np
import predict as Pm
G = Pm.G
def pts(mat, P, shape, lo, hi):
    out = []
    for f in Pm.FILLS:
        if lo - 1e-9 <= f <= hi + 1e-9:
            ns = G[f"{mat}|{P:.2f}|{shape}|{f:.4f}"]
            out.append((ns[3], Pm.ng(ns), shape, f))
    return out
for mat, P in (("tio2", 0.30), ("gan", 0.25)):
    w = 0.06; lo, hi = w / P, 1 - w / P
    fam = {"rect": (lo, hi), "ellipse": (lo, hi), "hole-rect": (lo, hi), "hole-ellipse": (lo, hi),
           "cross": (2 * w / P, hi)}
    allp = []
    for s, (a, b) in fam.items():
        allp += pts(mat, P, s, a, b)
    print(f"\n{mat} P={P}: n_eff(lambda_c) bins -> n_g spread [min..max] (families present)")
    for b0 in np.arange(1.0, 2.6, 0.2):
        sel = [p for p in allp if b0 <= p[0] < b0 + 0.2]
        if not sel: continue
        g = [p[1] for p in sel]
        fams = sorted(set(p[2] for p in sel))
        pill = [p[1] for p in sel if p[2] in ("rect", "ellipse")]
        ps = f"{min(pill):.2f}..{max(pill):.2f}" if pill else "-"
        print(f"  n_eff {b0:.1f}-{b0+0.2:.1f}: all {min(g):.2f}..{max(g):.2f}  pillars-only {ps}  {fams}")
