"""Model plateau: group index of the fundamental Bloch mode at each fill, per material/period.
eta_DL,model = (n_g,max - n_g,min)/(n_c - 1) over the allowed fill grid; eta_PM = 0.3509 * that."""
import json, math, os
import numpy as np
os.environ.setdefault("CELERIS_DATA_DIR", str(__import__("pathlib").Path(__file__).resolve().parents[3] / "data"))
import analyze as A
FBW = 0.3509
for mat, P in [("tio2", .30), ("si3n4", .30), ("gan", .25), ("tio2", .25), ("gan", .30)]:
    nb = A.NB[mat]; ng_bulk = A.tau_per_um_from_n(nb) * A.C; nc = nb[3]
    print(f"\n{mat} P={P}: bulk n_c={nc:.3f} n_g={ng_bulk:.3f}  (n_g-1)/(n_c-1)={(ng_bulk-1)/(nc-1):.3f}")
    for shape in ("rect", "ellipse"):
        row = []
        for f in A.grid_fills(P):
            nx, _, nm = A.bloch(mat, P, shape, f, f)
            row.append((f, nx[3], A.tau_per_um_from_n(nx) * A.C, nm))
        print(f"  {shape:7s} " + " ".join(f"{f:.2f}:{n:.2f}/{g:.2f}" for f, n, g, _ in row))
        gs = [g for *_, g, _ in row]
    allg = [A.tau_per_um_from_n(A.bloch(mat, P, s, f, f)[0]) * A.C for f in A.grid_fills(P) for s in ("rect", "ellipse")]
    eta_dl = (max(allg) - min(allg)) / (nc - 1)
    print(f"  prop model: n_g range {min(allg):.3f}..{max(allg):.3f}  eta_DL={eta_dl:.3f}  eta_PM={FBW*eta_dl:.3f}")
