"""Robust span: how much of each library's delay span is set by atoms that are not clean delay lines
(mock review #3, physics referee action 1; exploratory, after the G3 freeze; registered numbers untouched).

For every 13-point library (the 36, TiO2 prop from full-M10-B13; plus the pw / shapes / round-2 test
libraries), atoms with amp >= 0.30 (per_atom.py's rule), at phase-fit RMS cuts none / 0.45 / 0.25 rad:
  RCWA span and model span over the SAME kept atoms (frozen zero-parameter model: analyze.model_prop /
  model_pb for the 36 and the PB tests, predict.curve on the 0.05 grid for prop / holes / cross tests,
  as per_atom.py), ratio model/RCWA;
  frac25 = 1 - RCWA span(cut 0.25) / RCWA span(none): the share of the span that exists only because of
  atoms with phase-fit RMS > 0.25 rad.
Then: AUC of the a-priori mode-beating score s (out/resonance-flag.json, resonance_flag.py) for the atoms
the 0.25 rad cut removes.

    ~/.venvs/celeris/bin/python research/r1/model/robust_span.py > research/r1/model/robust_span.txt
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import predict as Pm  # noqa: E402

OUT = HERE.parent / "out"
CUTS = (None, 0.45, 0.25)
SHAPE = {"Rectangle": "rect", "Ellipse": "ellipse", "Cross": "cross"}
TESTS = ("pw-B13", "shapes-B13", "round2m6-B13", "round2m10-B13")


def libraries():
    for p in sorted((OUT / "full-B13").glob("*.json")):
        d = json.loads(p.read_text())
        if d["kind"] == "prop" and d["material"] == "tio2":
            d = json.loads((OUT / "full-M10-B13" / p.name).read_text())
        d["_name"], d["_set"] = p.stem, "dev"
        yield d
    for sub in TESTS:
        for p in sorted((OUT / sub).glob("*.json")):
            d = json.loads(p.read_text())
            d["_name"], d["_set"] = p.stem, "test"
            yield d


def per_atom(d):
    """(atom index in d['atoms'], RCWA gd, model gd, fit rms) for atoms with amp >= 0.30."""
    idx = {id(a): i for i, a in enumerate(d["atoms"])}
    P, H, mat = d["period_um"], d["height_um"], d["material"]
    rows = []
    if d["kind"] == "pb":
        _, mod, *_ = A.model_pb(d)
        pairs = list(zip(d["atoms"], mod))
    elif d["_set"] == "dev":
        _, mod, *_ = A.model_prop(d)
        pairs = list(zip([at for at, _, _ in A.prop_atoms(d)], mod))
    else:  # test prop / holes / cross: the registered estimator's curves (predict.py), as per_atom.py
        hole = d["_name"].startswith("holes")
        pairs = []
        for at in d["atoms"]:
            sh = ("hole-" if hole else "") + SHAPE[at["shape"]]
            fs, gs = Pm.curve(mat, P, sh)
            pairs.append((at, H * float(np.interp(at["fill_x"], fs, gs)) / Pm.C))
    for at, m in pairs:
        if at["amp"] >= 0.30:
            rows.append((idx[id(at)], at["gd_fs"], float(m), at["fit_rms_rad"]))
    return rows


def span(v):
    return float(np.max(v) - np.min(v)) if len(v) else float("nan")


def auc(score, label):
    pos, neg = score[label], score[~label]
    if not len(pos) or not len(neg):
        return float("nan")
    return float((np.sum(pos[:, None] > neg[None, :]) + 0.5 * np.sum(pos[:, None] == neg[None, :]))
                 / (len(pos) * len(neg)))


def main():
    flag = {}
    for r in json.load(open(OUT / "resonance-flag.json")):
        flag.setdefault(r["lib"], []).append(r["s"])
    print(f"{'library':38s} {'n':>3s} | {'RCWA span (fs) none/0.45/0.25':>30s} | {'model/RCWA none/0.45/0.25':>26s} "
          f"| n0.25 frac25")
    res, atoms = [], []
    for d in libraries():
        rows = per_atom(d)
        if not rows:
            continue
        idx, meas, mod, fit = (np.array(c) for c in zip(*rows))
        sp, ra, n = [], [], []
        for cut in CUTS:
            k = np.ones(len(fit), bool) if cut is None else fit <= cut
            sp.append(span(meas[k])); ra.append(span(mod[k]) / span(meas[k]) if k.sum() >= 2 else float("nan"))
            n.append(int(k.sum()))
        frac = 1 - sp[2] / sp[0] if np.isfinite(sp[2]) else float("nan")
        print(f"{d['_name']:38s} {n[0]:3d} | {sp[0]:9.2f} {sp[1]:9.2f} {sp[2]:9.2f} | "
              f"{ra[0]:8.2f} {ra[1]:8.2f} {ra[2]:8.2f} | {n[2]:5d} {frac:6.2f}")
        res.append(dict(name=d["_name"], set=d["_set"], kind=d["kind"] if d["kind"] in ("prop", "pb") else "prop",
                        mat=d["material"], H=d["height_um"], sp=sp, ra=ra, frac=frac))
        s = flag.get(d["_name"])
        if s is not None and len(s) == len(d["atoms"]):
            for i, f in zip(idx, fit):
                atoms.append((s[int(i)], f > 0.25, d["kind"], d["material"]))

    print("\nSummary (dev = the 36; median over libraries; ratio = model span / RCWA span over the kept atoms):")
    for kind in ("prop", "pb"):
        for mat in ("tio2", "gan", "si3n4", None):
            sel = [r for r in res if r["set"] == "dev" and r["kind"] == kind and (mat is None or r["mat"] == mat)]
            if not sel:
                continue
            fr = np.array([r["frac"] for r in sel])
            ra = np.array([r["ra"] for r in sel])
            print(f"  {kind:4s} {mat or 'all':6s} n {len(sel):2d}  frac25 median {np.nanmedian(fr):.2f} max {np.nanmax(fr):.2f}"
                  f"  | ratio median none {np.nanmedian(ra[:, 0]):.2f}  0.45 {np.nanmedian(ra[:, 1]):.2f}"
                  f"  0.25 {np.nanmedian(ra[:, 2]):.2f}")
    for cut_i, lab in ((0, "none"), (1, "0.45"), (2, "0.25")):
        e = np.array([r["ra"][cut_i] for r in res if r["set"] == "dev"])
        e = e[np.isfinite(e)]
        print(f"  dev all, cut {lab:4s}: ratio RMS deviation from 1 = {np.sqrt(np.mean((e - 1) ** 2)):.3f}, "
              f"median {np.median(e):.3f} (n {len(e)})")
    hi = [r for r in res if r["set"] == "dev" and r["mat"] == "tio2" and r["H"] >= 0.6]
    print(f"  TiO2 dev H >= 0.6 (n {len(hi)}): frac25 median {np.nanmedian([r['frac'] for r in hi]):.2f}; "
          f"GaN+Si3N4 dev: frac25 median "
          f"{np.nanmedian([r['frac'] for r in res if r['set'] == 'dev' and r['mat'] != 'tio2']):.2f}")

    s = np.array([a[0] for a in atoms]); lab = np.array([a[1] for a in atoms])
    print(f"\nA-priori s-score vs the 0.25 rad cut (atoms with amp >= 0.30, all matched libraries): n {len(s)}, "
          f"removed {lab.sum()}, AUC {auc(s, lab):.3f}")
    for kind in ("prop", "pb"):
        m = np.array([a[2] == kind for a in atoms])
        print(f"  {kind:4s}: n {m.sum():4d} removed {(lab & m).sum():3d} AUC {auc(s[m], lab[m]):.3f}")
    for mat in ("tio2", "gan", "si3n4"):
        m = np.array([a[3] == mat for a in atoms])
        print(f"  {mat:5s}: n {m.sum():4d} removed {(lab & m).sum():3d} AUC {auc(s[m], lab[m]):.3f}")


if __name__ == "__main__":
    main()
