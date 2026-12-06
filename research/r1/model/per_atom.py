"""Per-atom accuracy of the Bloch model on the night-1 test libraries (exploratory, after
#57 was scored; logged in DEVIATIONS.md). The #57 tests score SPANS, which are set by the
two extreme atoms; this reports how well each atom's delay is predicted, and which atoms
set each span. Model n_g by linear interpolation on the 0.05 fill grid (as predict.py)."""
import json
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import predict as Pm  # noqa: E402

OUT = HERE.parent / "out"
SHAPE = {"Rectangle": "rect", "Ellipse": "ellipse", "Cross": "cross"}


def model_tau(shape, f, P, H):
    fs, gs = Pm.curve("tio2", P, shape)
    return H * float(np.interp(f, fs, gs)) / Pm.C


def report(path, hole=False):
    d = json.loads(path.read_text())
    P, H = d["period_um"], d["height_um"]
    meas, mod, lab = [], [], []
    for a in d["atoms"]:
        if a["amp"] < 0.30:
            continue
        sh = ("hole-" if hole else "") + SHAPE[a["shape"]]
        meas.append(a["gd_fs"]); mod.append(model_tau(sh, a["fill_x"], P, H)); lab.append(f"{sh} {a['fill_x']:.3f}")
    meas, mod = np.array(meas), np.array(mod)
    e = mod - meas
    lo, hi = int(np.argmin(meas)), int(np.argmax(meas))
    print(f"{path.stem:42s} n={len(meas):2d} per-atom RMS {np.sqrt(np.mean(e**2)):.2f} fs, "
          f"median |err| {np.median(np.abs(e)):.2f} fs, bias {np.mean(e):+.2f} | "
          f"span ends: low {lab[lo]} err {e[lo]:+.2f}, high {lab[hi]} err {e[hi]:+.2f}")
    return e


def main():
    allerr = []
    for f in sorted((OUT / "pw").glob("*.json")):
        allerr += list(report(f))
    for fam in ("holes", "cross"):
        allerr += list(report(OUT / "shapes" / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json", hole=fam == "holes"))
    allerr = np.array(allerr)
    print(f"all night-1 test atoms: n={len(allerr)} RMS {np.sqrt(np.mean(allerr**2)):.2f} fs, "
          f"90th pct |err| {np.percentile(np.abs(allerr), 90):.2f} fs, max |err| {np.abs(allerr).max():.2f} fs")


if __name__ == "__main__":
    main()
