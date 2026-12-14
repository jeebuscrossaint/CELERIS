"""Out-of-sample comparison on every pre-registered test library (after the G3 freeze, 2026-12-14;
exploratory, DEVIATIONS). Mock editor review #2 suggestion 2.

On the 36 published libraries the 6-parameter fit span = a(material, kind) * H matches the Bloch model
in-sample (0.33 vs 0.34 fs). Its weakness is transfer: it cannot see the period P or the minimum
feature w. This scores, on the 12 pre-registered test libraries that vary P, w, material/height or kind
(#57 pw, cross; #62 round 2; holes excluded because the a*H fit has no hole class), three predictors:
  Bloch  - the pre-registered prediction (test57.PW / SHAPES, test_round2.PRED; unchanged numbers)
  a*H    - a(mat, kind) fitted on the 36 13-point libraries (as stats_r1.py)
  bulk   - H (n_g,bulk - 1)/c (Khalilian's estimate)
against the 13-point RCWA spans.

    python research/r1/model/oos_baselines.py > research/r1/model/oos_baselines.txt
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

C = G.C

with tempfile.TemporaryDirectory() as t:
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    full = [r for r in G.records() if r["cfg"] == "full"]

a = {}
for g in sorted({(r["mat"], r["kind"]) for r in full}):
    sel = [r for r in full if (r["mat"], r["kind"]) == g]
    hh = np.array([r["H"] for r in sel]); yy = np.array([r["meas"] for r in sel])
    a[g] = float(np.dot(hh, yy) / np.dot(hh, hh))


def bulk(mat, H):
    return H * (A.tau_per_um_from_n(A.NB[mat]) * C - 1) / C


tests = []  # (id, file, kind-for-a*H, bloch prediction)
for (P, w), (ps, _) in T.PW.items():
    tests.append((f"#57 P{P} w{w}", OUT / "pw-B13" / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json", "prop", ps))
tests.append(("#57 cross", OUT / "shapes-B13" / "cross-tio2-on-sio2-H1.00-P300-w60.json", "prop", T.SHAPES["cross"]))
for i, (dname, stem, ps) in T2.PRED.items():
    tests.append((i, OUT / dname / f"{stem}.json", None, ps))

print(f"{'test':14s} {'library':40s} {'RCWA':>5s} {'Bloch':>6s} {'a*H':>6s} {'bulk':>6s}")
E = {"Bloch": [], "a*H": [], "bulk": []}
for tid, f, kind, ps in tests:
    d = json.loads(f.read_text())
    mat, H, k = d["material"], d["height_um"], kind or d["kind"]
    y = d["curve"][0]["span_fs"]
    ah, bk = a[(mat, k)] * H, bulk(mat, H)
    for n, p in (("Bloch", ps), ("a*H", ah), ("bulk", bk)):
        E[n].append(p - y)
    print(f"{tid:14s} {f.stem:40s} {y:5.2f} {ps:6.2f} {ah:6.2f} {bk:6.2f}")
print()
print(f"n = {len(tests)} out-of-sample test libraries (holes excluded: no a*H class)")
for n, e in E.items():
    e = np.array(e)
    print(f"  {n:6s} RMS {np.sqrt(np.mean(e**2)):.2f} fs  bias {e.mean():+.2f}  max |err| {np.abs(e).max():.2f}")
pw = [np.array(E[n][:4]) for n in E]
print("  the four #57 (P, w) libraries alone (same material and H; a*H and bulk give one value each):")
for n, e in zip(E, pw):
    print(f"    {n:6s} RMS {np.sqrt(np.mean(e**2)):.2f} fs")
