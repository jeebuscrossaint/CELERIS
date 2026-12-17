"""Per-atom accuracy of the Bloch model on ALL 36 published libraries, 13 band points (mock review #2
item 4; exploratory, after the G3 freeze). per_atom.py covers only the night-1 test libraries.

Data: out/full-B13, with TiO2 prop taken from out/full-M10-B13 (the freeze's M = 10 rule).
Model: the frozen zero-parameter per-atom Bloch delay of analyze.py (model_prop / model_pb, M = 6 cache,
fills snapped to the 12-point grid; PB tau = (tau_x + tau_y)/2). Nothing is fitted. Atoms with
amp < 0.30 are skipped (per_atom.py's rule). err = model - RCWA (fs).

    ~/.venvs/celeris/bin/python research/r1/model/per_atom_all.py > research/r1/model/per_atom_all.txt
"""
import sys
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402

OUT = HERE.parent / "out"


def libraries():
    for p in sorted((OUT / "full-B13").glob("*.json")):
        d = json.loads(p.read_text())
        if d["kind"] == "prop" and d["material"] == "tio2":
            d = json.loads((OUT / "full-M10-B13" / p.name).read_text())
        d["_name"] = p.stem
        yield d


def per_library(d):
    """Per-atom (meas, model, label, fit_rms) for the atoms the model sees, amp >= 0.30."""
    if d["kind"] == "prop":
        pairs = [(at, s) for at, s, _ in A.prop_atoms(d)]
        meas, mod, *_ = A.model_prop(d)
    else:
        pairs = [(at, "pb") for at in d["atoms"]]
        meas, mod, *_ = A.model_pb(d)
    keep = np.array([at["amp"] >= 0.30 for at, _ in pairs])
    lab = [f"{s} {at['fill_x']:.3f}" + (f"x{at['fill_y']:.3f}" if s == "pb" else "") for at, s in pairs]
    fit = np.array([at.get("fit_rms_rad", np.nan) for at, _ in pairs])
    idx = np.flatnonzero(keep)
    return meas[idx], mod[idx], [lab[i] for i in idx], fit[idx], int((~keep).sum())


def main():
    rows, pooled = [], []
    print(f"{'library':30s} {'n':>3s} {'drop':>4s} {'RMS':>5s} {'RMS-off':>7s} {'med|e|':>6s} {'bias':>6s} | "
          f"span ends (atom, err fs, phase-fit RMS rad)")
    for d in libraries():
        meas, mod, lab, fit, drop = per_library(d)
        e = mod - meas
        lo, hi = int(np.argmin(meas)), int(np.argmax(meas))
        rms = float(np.sqrt(np.mean(e ** 2)))
        rms_off = float(np.sqrt(np.mean((e - e.mean()) ** 2)))
        print(f"{d['_name']:30s} {len(e):3d} {drop:4d} {rms:5.2f} {rms_off:7.2f} {np.median(np.abs(e)):6.2f} "
              f"{e.mean():+6.2f} | low {lab[lo]} {e[lo]:+.2f} ({fit[lo]:.2f}), "
              f"high {lab[hi]} {e[hi]:+.2f} ({fit[hi]:.2f})")
        for i in range(len(e)):
            pooled.append(dict(kind=d["kind"], mat=d["material"], H=d["height_um"], err=float(e[i]),
                               end=i in (lo, hi), fit=float(fit[i])))
        rows.append(dict(name=d["_name"], kind=d["kind"], mat=d["material"], H=d["height_um"],
                         rms=rms, bias=float(e.mean()), elo=float(e[lo]), ehi=float(e[hi]),
                         span_err=float((mod.max() - mod.min()) - (meas.max() - meas.min()))))

    def stats(sel, label):
        e = np.array([r["err"] for r in sel])
        print(f"  {label:26s} n {len(e):4d}  RMS {np.sqrt(np.mean(e ** 2)):.2f}  med|e| {np.median(np.abs(e)):.2f}  "
              f"bias {e.mean():+.2f}  90th |e| {np.percentile(np.abs(e), 90):.2f}  max |e| {np.abs(e).max():.2f} fs")

    print("\nPooled per-atom error (all atoms with amp >= 0.30):")
    stats(pooled, "all 36")
    for k in ("prop", "pb"):
        stats([r for r in pooled if r["kind"] == k], k)
    for m in ("tio2", "si3n4", "gan"):
        stats([r for r in pooled if r["mat"] == m], m)
    for k in ("prop", "pb"):
        for m in ("tio2", "si3n4", "gan"):
            stats([r for r in pooled if r["kind"] == k and r["mat"] == m], f"{k} {m}")
    stats([r for r in pooled if r["H"] >= 0.8], "H >= 0.8")
    stats([r for r in pooled if r["H"] < 0.8], "H < 0.8")

    print("\nSpan-end atoms vs interior atoms:")
    for k, lab in ((None, "all"), ("prop", "prop"), ("pb", "pb")):
        sel = [r for r in pooled if k is None or r["kind"] == k]
        ee = np.abs([r["err"] for r in sel if r["end"]])
        ii = np.abs([r["err"] for r in sel if not r["end"]])
        print(f"  {lab:5s} ends n {len(ee):3d} RMS {np.sqrt(np.mean(ee ** 2)):.2f} med {np.median(ee):.2f} | "
              f"interior n {len(ii):4d} RMS {np.sqrt(np.mean(ii ** 2)):.2f} med {np.median(ii):.2f} fs | "
              f"ends with |e| > interior 90th pct ({np.percentile(ii, 90):.2f}): {int((ee > np.percentile(ii, 90)).sum())}"
              f"/{len(ee)}")
    fe = np.array([r["fit"] for r in pooled if r["end"]])
    fi = np.array([r["fit"] for r in pooled if not r["end"]])
    print(f"  phase-fit RMS (rad): ends median {np.nanmedian(fe):.3f}, interior median {np.nanmedian(fi):.3f}; "
          f"ends > 0.7 rad: {int((fe > 0.7).sum())}/{len(fe)}, interior > 0.7 rad: {int((fi > 0.7).sum())}/{len(fi)}")

    se = np.array([r["span_err"] for r in rows])
    print(f"\nKept-atom model span - RCWA span (amp >= 0.30 atoms): RMS {np.sqrt(np.mean(se ** 2)):.2f} fs, "
          f"bias {se.mean():+.2f} fs (n {len(se)}). Low-end err median {np.median([r['elo'] for r in rows]):+.2f}, "
          f"high-end err median {np.median([r['ehi'] for r in rows]):+.2f} fs.")


if __name__ == "__main__":
    main()
