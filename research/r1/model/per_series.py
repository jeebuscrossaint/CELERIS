"""Per-series RMS (mock review #3 statistics item 4; exploratory): the 36 development libraries are
6 height series (material x kind); report the fully predictive Bloch and bulk-n_g errors per series,
from the same records as stats_cluster.py (13-point RCWA spans).

    python research/r1/model/per_series.py > research/r1/model/per_series.txt
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tempfile  # noqa: E402
import analyze as A  # noqa: E402
import g1_baselines as G  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "out"
with tempfile.TemporaryDirectory() as t:  # as stats_cluster.py: point analyze at the 13-point data
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    full = [r for r in G.records() if r["cfg"] == "full"]
series = sorted({(r["mat"], r["kind"]) for r in full})


def rms(rows, col):
    return float(np.sqrt(np.mean([(r[col] - r["meas"]) ** 2 for r in rows])))


print(f"{'series':14s} {'n':>2s} {'Bloch RMS':>9s} {'bias':>6s} {'MAPE':>5s} {'bulk RMS':>8s}  H range")
for s in series:
    rows = [r for r in full if (r["mat"], r["kind"]) == s]
    e = np.array([r["BLOCHf"] - r["meas"] for r in rows])
    m = np.array([r["meas"] for r in rows])
    print(f"{s[0] + ' ' + s[1]:14s} {len(rows):2d} {rms(rows, 'BLOCHf'):9.2f} {e.mean():+6.2f} "
          f"{100 * np.mean(np.abs(e) / m):4.0f}% {rms(rows, 'KHAL'):8.2f}  "
          f"{min(r['H'] for r in rows):.1f}-{max(r['H'] for r in rows):.1f} um")
