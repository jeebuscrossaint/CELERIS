"""Headline statistics with dependence and held-out rows (after the G3 freeze, 2026-12-14; exploratory,
DEVIATIONS). Mock referee review #2 item 1.

(a) The 36 libraries are 6 height series (material x kind), not 36 independent draws: bootstrap over
    series (resample the 6 series with replacement, keep each whole) for the RMS of the fully predictive
    Bloch estimate and for RMS(bulk) - RMS(Bloch). Same seed scheme as stats_r1.py.
(b) The model was developed on the 36 (#57 calls them the fit set), so the held-out result is the 13
    pre-registered span predictions (#57 4 pw + cross + holes, #62 7), registered numbers vs 13-point RCWA.

    python research/r1/model/stats_cluster.py > research/r1/model/stats_cluster.txt
"""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import g1_baselines as G  # noqa: E402
import test57 as T  # noqa: E402
import test_round2 as T2  # noqa: E402

rng = np.random.default_rng(20261214)
with tempfile.TemporaryDirectory() as t:
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    full = [r for r in G.records() if r["cfg"] == "full"]

series = sorted({(r["mat"], r["kind"]) for r in full})
by = {s: [r for r in full if (r["mat"], r["kind"]) == s] for s in series}


def rms(rows, col):
    return float(np.sqrt(np.mean([(r[col] - r["meas"]) ** 2 for r in rows])))


boot_b, boot_d = [], []
for _ in range(10000):
    pick = [by[series[i]] for i in rng.integers(0, len(series), len(series))]
    rows = [r for s in pick for r in s]
    b = rms(rows, "BLOCHf")
    boot_b.append(b)
    boot_d.append(rms(rows, "KHAL") - b)
print(f"(a) 36 libraries = {len(series)} height series; cluster bootstrap over series (10000 draws)")
print(f"    Bloch fully predictive RMS {rms(full, 'BLOCHf'):.2f} fs, 95 % CI "
      f"[{np.percentile(boot_b, 2.5):.2f}, {np.percentile(boot_b, 97.5):.2f}]")
print(f"    RMS(bulk) - RMS(Bloch) {rms(full, 'KHAL') - rms(full, 'BLOCHf'):.2f} fs, 95 % CI "
      f"[{np.percentile(boot_d, 2.5):.2f}, {np.percentile(boot_d, 97.5):.2f}]")

held = []
for (P, w), (ps, _) in T.PW.items():
    held.append(("#57", OUT / "pw-B13" / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json", ps))
for fam, ps in T.SHAPES.items():
    held.append(("#57", OUT / "shapes-B13" / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json", ps))
for dname, stem, ps in T2.PRED.values():
    held.append(("#62", OUT / dname / f"{stem}.json", ps))
y = np.array([json.loads(f.read_text())["curve"][0]["span_fs"] for _, f, _ in held])
p = np.array([ps for *_, ps in held])
e = p - y
print()
print(f"(b) held-out: the {len(held)} pre-registered span predictions (registered numbers, 13-point RCWA)")
print(f"    RMS {np.sqrt(np.mean(e**2)):.2f} fs, bias {e.mean():+.2f} fs, MAPE {100*np.mean(np.abs(e)/y):.1f} %, "
      f"under-predicted {int((e < 0).sum())}/{len(e)}")
for tag in ("#57", "#62"):
    s = np.array([x[0] == tag for x in held])
    print(f"    {tag}: n {s.sum()}, RMS {np.sqrt(np.mean(e[s]**2)):.2f} fs, bias {e[s].mean():+.2f}")
