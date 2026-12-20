"""PB conversion efficiency of the fig3 PB libraries (exploratory, 2026-12-19).

A referee asked fig3's caption to quote the PB efficiency range; no file held it. Efficiency here is the
cross-polarized power |a_cross|^2 of each atom (sweep.band_power, stored per band point as power_band),
averaged over the 13 band points, for the atoms that set the 0.30-threshold span (amp >= 0.30). Reported per
library as the mean over those atoms and the band-and-atom minimum, for exactly the libraries fig3 (a) draws
(figures._pb_points: every coverage-{set}-B13/pb-*.json). Unit-cell (periodic) efficiency, not a lens
focusing efficiency.

Run: python research/r1/model/pb_efficiency.py > research/r1/model/pb_efficiency.txt
"""
import json
import pathlib
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE.parent))
from figures import COV_SETS  # noqa: E402  (same library set as fig3)

THR = 0.30


def rows():
    """(set, stem, n used, mean efficiency, band-and-atom min, best atom band mean) per fig3 PB library."""
    out = []
    for s in COV_SETS:
        for f in sorted((OUT / f"coverage-{s}-B13").glob("pb-*.json")):
            lib = OUT / f"{s}-B13" / f.name
            d = json.loads(lib.read_text())
            used = [a for a in d["atoms"] if a["amp"] >= THR]
            mean_eff = st.mean(st.mean(a["power_band"]) for a in used)
            min_eff = min(min(a["power_band"]) for a in used)
            max_eff = max(st.mean(a["power_band"]) for a in used)
            out.append((s, f.stem, len(used), mean_eff, min_eff, max_eff))
    return out


def main():
    rows_ = rows()
    print(f"PB conversion efficiency |a_cross|^2, atoms with amp >= {THR}, fig3 (a) libraries (n {len(rows_)})")
    print(f"{'set':10s} {'library':28s} {'n':>3s} {'mean':>6s} {'min':>6s} {'best':>6s}")
    for s, stem, n, m, lo, hi in rows_:
        print(f"{s:10s} {stem:28s} {n:3d} {m:6.3f} {lo:6.3f} {hi:6.3f}")
    means = [r[3] for r in rows_]
    print(f"\nlibrary-mean efficiency: range {min(means):.3f}-{max(means):.3f}, median {st.median(means):.3f}")
    print(f"worst atom at any band point: {min(r[4] for r in rows_):.3f}; "
          f"best atom (band mean): {max(r[5] for r in rows_):.3f}")
    print("Note: amp >= 0.30 is the mean cross amplitude, so each used atom has band-mean power >= ~0.09.")


if __name__ == "__main__":
    main()
