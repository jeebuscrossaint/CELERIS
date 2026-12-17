#!/usr/bin/env python3
"""R1 mock review #2, item 5: is the propagation-phase aperture limit the picker or the library?

coverage.py found propagation-phase (prop) libraries stall at D_S 12-20 um (f = 64.67 um) whatever their
delay span, while PB libraries follow the span. "Phase and delay are both set by one fill, so the library
cannot cover the phase-delay plane" was inferred, not measured. This measures it on rebuilt libraries
(same builder and settings as the 13-point coverage runs):

  picker  : coverage.py's picker (the C++ cost: linear delay + centre phase + amplitude), offset scan.
  oracle  : per site the atom with the smallest band phase error using the atom's FULL band response,
            cost sum_lambda (1 - cos(err_lambda)) about a linear reference phase psi0 + omega*gref (the
            same offset scan). No picker can do better with this library and these offsets.
  coverage: fraction of in-aperture sites whose oracle atom has band-RMS phase error <= 0.45 rad.
  efficiency: mean |u|^2 over the band and the in-aperture sites of the picked atoms.
Each at the design focal length f and at 2f (second focal length). D_S = largest D on the 2 um grid with
band-minimum Strehl >= 0.8, contiguous from 4 um (coverage.py's d_s_contig_um).

If the oracle also stalls near 20 um and the coverage fraction drops there, the library binds (the
coverage claim stands). If the oracle goes much further, the picker's cost is the limit.

    python research/r1/prop_limit.py --smoke                        # seconds: plumbing only
    python research/r1/prop_limit.py --json out/prop-limit.json     # the real run (author go)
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
import coverage as CV  # noqa: E402
import metric  # noqa: E402
import sweep  # noqa: E402

C = metric.C_UM_PER_FS
# (config, entry) pairs: three prop libraries at H = 1.0 um (one per material) and two PB for contrast.
LIBS = (("full", ("tio2", "sio2", 1.0, "prop"), 10),
        ("full", ("gan", "al2o3", 1.0, "prop"), None),
        ("full", ("si3n4", "sio2", 1.0, "prop"), None),
        ("full", ("gan", "al2o3", 1.0, "pb"), None),
        ("full", ("si3n4", "sio2", 1.0, "pb"), None))
RMS_COVER = 0.45


def oracle_pick(L, sag, gref, po):
    """Per site, the atom with the least band phase error (full band response)."""
    k = 2 * np.pi / L.lam
    w = 2 * np.pi * C / L.lam
    wc = 2 * np.pi * C / (2 * np.pi / L.k0)
    psi = po + (w - wc) * gref                      # linear reference phase per band point
    rs, inv = np.unique(np.round(sag, 9), return_inverse=True)  # cost depends on the radius only
    ph = np.angle(L.U)                                # atoms x band
    err = np.angle(np.exp(1j * (ph[None, :, :] + np.outer(rs, k)[:, None, :] - psi[None, None, :])))
    if L.kind == "pb":  # remove the per-site constant phase (set by rotation) before scoring
        err = np.angle(np.exp(1j * (err - np.angle(np.exp(1j * err).mean(2, keepdims=True)))))
    cost = (1 - np.cos(err)).sum(2)
    best = np.argmin(cost, axis=1)
    rms = np.sqrt((err[np.arange(len(rs)), best] ** 2).mean(1))
    return best[inv], rms[inv]


def strehl_oracle(L, idx, sag, inside):
    """Band Strehl of an oracle pick; PB sites get the rotation that best aligns each atom."""
    u = L.U[idx]
    k = 2 * np.pi / L.lam
    if L.kind == "pb":
        z = u * np.exp(1j * np.outer(sag, k))
        u = u * np.exp(-1j * np.angle(z.sum(1)))[:, None]
    u, s = u[inside], sag[inside]
    field = (u * np.exp(1j * np.outer(s, k))).sum(0)
    return np.abs(field) ** 2 / np.abs(u).sum(0) ** 2


def scan(L, D, f, oracle, n_gd=13, n_phi=8):
    """Best band-min Strehl over the offset scan; returns (S, efficiency, covered fraction)."""
    r, inside = L.sites(D)
    sag = np.sqrt(r * r + f * f) - f
    req = (math.hypot(D / 2, f) - f) / C
    phis = np.linspace(0, 2 * np.pi, n_phi, endpoint=False) if L.kind != "pb" else [0.0]
    best = None
    for gref in np.linspace(L.gd_min, L.gd_max + req, n_gd):
        for po in phis:
            if oracle:
                idx, rms = oracle_pick(L, sag, gref, po)
                s = strehl_oracle(L, idx, sag, inside)
                cov = float((rms[inside] <= RMS_COVER).mean())
            else:
                idx = L.pick(sag, gref, po, 1.0)
                s, cov = L.strehl(idx, sag, inside), float("nan")
            if best is None or s.min() > best[0].min():
                eff = float((np.abs(L.U[idx][inside]) ** 2).mean())
                best = (s, eff, cov)
    return best


def all_prop():
    """Every propagation-phase library with a 13-point coverage result (mock review #3 editor item 3:
    measure coverage on all prop libraries, not 3). TiO2 prop of "full" at M 10 (freeze rule)."""
    out = []
    for cfg_name in ("full", "control", "pw", "round2m10", "round2m6", "round3m10", "round3m6"):
        for entry in sweep.CONFIGS[cfg_name]["libraries"]:
            if entry[3] != "prop":
                continue
            M = 10 if (cfg_name == "full" and entry[0] == "tio2") else None
            out.append((cfg_name, entry, M))
    return out


def run(args):
    import celeris as cel
    out = dict(focal_um=[sweep.FOCAL_UM, 2 * sweep.FOCAL_UM], n_band=args.n_band, libraries=[])
    for cfg_name, entry, M in (LIBS[:1] + LIBS[3:4] if args.smoke else (all_prop() if args.all_prop else LIBS)):
        cfg = dict(sweep.CONFIGS[cfg_name]); cfg["n_band"] = args.n_band
        if M:
            cfg["M"] = M
        if args.smoke:
            cfg["M"], cfg["n_fill"] = 3, 6
        mat, sub, H, kind = entry[:4]
        lam_min, lam_max = cfg["band"]
        _, wc, _ = metric.band(lam_min, lam_max)
        P, fmin, fmax, _, _ = sweep.geometry(cel, cfg, entry)
        t0 = time.time()
        lib, _ = sweep.build(cel, kind, cel.materials.by_name(mat), cel.materials.by_name(sub), P,
                             sweep.wavelengths(lam_min, lam_max, cfg["n_band"]), 2 * math.pi * C / wc,
                             fmin, fmax, cfg["n_fill"], H, cfg["M"])
        L = CV.Library(lib, P, kind)
        rec = dict(key=sweep.key_of(entry), M=cfg["M"], n_atoms=len(lib.atoms),
                   span_fs=float(L.gd.max() - L.gd.min()), runs={})
        for fi, f in enumerate(out["focal_um"]):
            for oracle in (False, True):
                rows, ds, broken = [], None, False
                for D in (args.diameters or CV.DIAMETERS_UM):
                    s, eff, cov = scan(L, D, f, oracle)
                    rows.append(dict(D=D, S_min=float(s.min()), eff=eff, covered=cov))
                    if s.min() >= CV.STREHL_CUT and not broken:
                        ds = D
                    elif s.min() < CV.STREHL_CUT:
                        broken = True
                        if args.stop_after_fail and len(rows) >= 2 and rows[-2]["S_min"] < CV.STREHL_CUT:
                            break  # two fails in a row: D_S is settled
                name = f"{'oracle' if oracle else 'picker'}-f{fi + 1}"
                rec["runs"][name] = dict(d_s_um=ds, rows=rows)
                at = next((x for x in rows if x["D"] == ds), None)
                print(f"{rec['key']:28s} {name:10s} D_S {ds}  eff@D_S "
                      f"{at['eff'] if at else float('nan'):.2f}  covered@D_S "
                      f"{at['covered'] if at else float('nan'):.2f}  [{time.time() - t0:.0f} s]", flush=True)
        ref = HERE / "out" / (("coverage-full-M10-B13" if M == 10 else "coverage-full-B13") if cfg_name == "full"
                                else f"coverage-{cfg_name}-B13") / f"{rec['key']}.json"
        if ref.exists() and not args.smoke:  # the picker at f must reproduce night 3's D_S
            want = json.loads(ref.read_text())["designs"]["achromat"]["d_s_contig_um"]
            got = rec["runs"]["picker-f1"]["d_s_um"]
            rec["night3_d_s_um"] = want
            print(f"  check vs night 3: picker-f1 D_S {got} vs {want} -> {'OK' if got == want else 'MISMATCH'}",
                  flush=True)
        out["libraries"].append(rec)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-band", type=int, default=13)
    ap.add_argument("--diameters", type=float, nargs="+", default=None)
    ap.add_argument("--full-grid", dest="stop_after_fail", action="store_false",
                    help="scan every diameter (default: stop after two failing diameters in a row)")
    ap.add_argument("--json", default=None)
    ap.add_argument("--smoke", action="store_true", help="tiny settings: plumbing check in seconds")
    ap.add_argument("--all-prop", action="store_true", help="every prop library (all_prop()), not the 5 of LIBS")
    a = ap.parse_args()
    if a.smoke:
        a.n_band, a.diameters = 9, [4.0, 8.0]
    res = run(a)
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
