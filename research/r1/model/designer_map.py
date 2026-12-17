"""Designer map (mock review #3 editor item 6; exploratory, model only, no RCWA): the zero-parameter
Bloch-model delay span vs height H and period P for each material and atom kind (w = 60 nm minimum
feature and gap), and for PB the predicted Strehl-0.8 aperture at f = 64.67 um from span + the
round-3 tolerance (tau_tol = tau_req(20 um, f) = 2.564 fs, issue #63; prop apertures are
coverage-limited, so no D is given for prop). Substrate rule: P <= 0.95 lam_min / n_sub
(SiO2: P <= 300 nm; Al2O3: P <= 250 nm).

    python research/r1/model/designer_map.py > research/r1/model/designer_map.txt
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import predict2 as P2  # noqa: E402
import predict3 as P3  # noqa: E402
from ds_model import tau_req, d_of_tau  # noqa: E402

F, W = 64.67, 0.06
HS = (0.4, 0.6, 0.8, 1.0, 1.2, 1.5)
TOL = tau_req(20.0, F)
PB_CACHED = {("tio2", 0.30), ("tio2", 0.25), ("si3n4", 0.30), ("gan", 0.25), ("gan", 0.30)}


def main():
    print(f"Model span (fs) vs H; PB also D_pred (um) at f = {F} um, tau_tol = {TOL:.3f} fs")
    print(f"{'material':8s} {'kind':4s} {'P nm':>4s} {'substrate':>9s} " + " ".join(f"H{h:<4.1f}".rjust(11) for h in HS))
    for mat in ("tio2", "gan", "si3n4"):
        for kind in ("prop", "pb"):
            for P in (0.20, 0.25, 0.30):
                if kind == "pb" and (mat, P) not in PB_CACHED:
                    continue
                sub = "SiO2/Al2O3" if P <= 0.25 + 1e-9 else "SiO2"
                cells = []
                for H in HS:
                    if kind == "prop":
                        sp = P2.prop_span(mat, P, W, H)
                        cells.append(f"{sp:6.2f}     ")
                    else:
                        t = [x[2] for x in P3.pb_free(mat, P, H)]
                        sp = max(t) - min(t)
                        d = 2 * math.floor(d_of_tau(sp + TOL, F) / 2)
                        cells.append(f"{sp:6.2f}/{d:3d}um")
                print(f"{mat:8s} {kind:4s} {P*1000:4.0f} {sub:>9s} " + " ".join(c.rjust(11) for c in cells))
    print("\nPB D_pred is valid only for libraries the round-3 resonance rule does not flag (TiO2 PB H >= 1.1-1.2 at P 300 is).")


if __name__ == "__main__":
    main()
