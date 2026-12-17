"""Held-out statistics with uncertainty and baselines (mock review #3, stats referee items 1;
2026-12-17, after the G3 freeze; exploratory, DEVIATIONS).

The held-out set is the 13 pre-registered span predictions (#57: 4 (P, w) + cross + holes; #62: 7),
registered numbers vs 13-point RCWA spans at the 0.30 amplitude threshold (as stats_cluster.py (b)).
  (a) Bloch: bootstrap 95 % CIs (10 000 resamples of the libraries, fixed seed) of RMS, bias, MAPE;
      holes scored at 13 band points (registered protocol) and, as a second row, at 25 points.
  (b) Paired differences RMS(baseline) - RMS(Bloch) with paired bootstrap CIs, on the libraries where the
      baseline is defined (n stated):
        bulk     H (n_g,bulk - 1)/c (Khalilian)
        a*H      a(material, kind) fitted on the 36 13-point libraries (oos_baselines.py)
        lookupA  linear interpolation in H of the MEASURED dev series of the same material and mechanism
                 (prop/PB), ignoring substrate, period, minimum feature and shape family
        lookupB  as lookupA but only where a dev series with the same material, mechanism, substrate,
                 period and pillar shape family exists (w is ignored)
  (c) Pass rates under the REGISTERED windows (pred/meas in [0.85, 1.05] for #57, [0.90, 1.10] for #62),
      Wilson 95 % CIs; plus which non-span registered tests a baseline would also pass.
  (d) Holes at 13 and 25 points.

    python research/r1/model/heldout_stats.py > research/r1/model/heldout_stats.txt
"""
import json
import math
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
SEED = 20261217
NB = 10000

with tempfile.TemporaryDirectory() as t:
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    full = [r for r in G.records() if r["cfg"] == "full"]

# a(mat, kind) as oos_baselines.py
AH = {}
for g in sorted({(r["mat"], r["kind"]) for r in full}):
    sel = [r for r in full if (r["mat"], r["kind"]) == g]
    hh = np.array([r["H"] for r in sel]); yy = np.array([r["meas"] for r in sel])
    AH[g] = float(np.dot(hh, yy) / np.dot(hh, hh))
# dev series for the lookups
SER = {}
for r in full:
    SER.setdefault((r["mat"], r["kind"]), []).append((r["H"], r["meas"], r["sub"], round(r["P"], 3)))


def bulk(mat, H):
    return H * (A.tau_per_um_from_n(A.NB[mat]) * C - 1) / C


def lookup(mat, mech, H, sub=None, P=None):
    s = sorted(SER.get((mat, mech), []))
    if not s:
        return float("nan")
    if sub is not None and not (s[0][2] == sub and abs(s[0][3] - P) < 1e-6):
        return float("nan")
    return float(np.interp(H, [x[0] for x in s], [x[1] for x in s]))


# held-out list: (id, test, file, family, registered prediction, window)
tests = []
for (P, w), (ps, _) in T.PW.items():
    tests.append((f"#57 P{P} w{w}", "#57", OUT / "pw-B13" / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json", "pillar", ps))
for fam, ps in T.SHAPES.items():
    tests.append((f"#57 {fam}", "#57", OUT / "shapes-B13" / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json", fam, ps))
for i, (dname, stem, ps) in T2.PRED.items():
    tests.append((i, "#62", OUT / dname / f"{stem}.json", "pillar", ps))
WIN = {"#57": (T.LO, T.HI), "#62": (T2.LO, T2.HI)}

rows = []
for tid, tag, f, fam, ps in tests:
    d = json.loads(f.read_text())
    assert d["n_band"] == 13 and abs(d["curve"][0]["threshold"] - 0.30) < 1e-9
    mat, H, sub, P = d["material"], d["height_um"], d["substrate"], round(d["period_um"], 3)
    mech = "pb" if d["kind"] == "pb" else "prop"
    y13 = d["curve"][0]["span_fs"]
    ch = (d.get("convergence") or {}).get("span_change_fs") or [None]
    y25 = y13 + ch[0] if ch[0] is not None else float("nan")
    hole = fam == "holes"
    rows.append(dict(
        id=tid, tag=tag, y13=y13, y25=y25,
        Bloch=ps,
        bulk=float("nan") if hole else bulk(mat, H),
        aH=float("nan") if hole else AH[(mat, mech)] * H,
        lookupA=float("nan") if hole else lookup(mat, mech, H),
        lookupB=lookup(mat, mech, H, sub, P) if fam == "pillar" else float("nan")))

rng = np.random.default_rng(SEED)


def rms(e):
    return float(np.sqrt(np.mean(e ** 2)))


def ci(v):
    return np.percentile(v, 2.5), np.percentile(v, 97.5)


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n; c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


print(f"{'test':14s} {'RCWA13':>6s} {'RCWA25':>6s} {'Bloch':>6s} {'bulk':>6s} {'a*H':>6s} {'lookA':>6s} {'lookB':>6s}")
for r in rows:
    print(f"{r['id']:14s} {r['y13']:6.2f} {r['y25']:6.2f} {r['Bloch']:6.2f} {r['bulk']:6.2f} {r['aH']:6.2f} "
          f"{r['lookupA']:6.2f} {r['lookupB']:6.2f}")

print("\n(a)+(d) Bloch, all 13 registered span predictions; 95 % bootstrap CI (10 000 resamples, seed "
      f"{SEED})")
for lab, ykey in (("holes at 13 points (registered protocol)", "y13"),
                  ("holes at 25 points (others at 13)", None)):
    y = np.array([(r["y25"] if (ykey is None and r["id"] == "#57 holes") else r["y13"]) for r in rows])
    p = np.array([r["Bloch"] for r in rows]); e = p - y
    bs = [[], [], []]
    for _ in range(NB):
        i = rng.integers(0, len(e), len(e))
        bs[0].append(rms(e[i])); bs[1].append(e[i].mean()); bs[2].append(100 * np.mean(np.abs(e[i]) / y[i]))
    print(f"  {lab}: n {len(e)}")
    print(f"    RMS  {rms(e):.2f} fs  [{ci(bs[0])[0]:.2f}, {ci(bs[0])[1]:.2f}]")
    print(f"    bias {e.mean():+.2f} fs  [{ci(bs[1])[0]:+.2f}, {ci(bs[1])[1]:+.2f}]   under-predicted "
          f"{int((e < 0).sum())}/{len(e)} (two-sided sign test p "
          f"{min(1.0, 2 * sum(math.comb(len(e), k) for k in range(max(int((e < 0).sum()), int((e > 0).sum())), len(e) + 1)) / 2 ** len(e)):.2f})")
    print(f"    MAPE {100 * np.mean(np.abs(e) / y):.1f} %  [{ci(bs[2])[0]:.1f}, {ci(bs[2])[1]:.1f}]")

print("\n(b) paired RMS(baseline) - RMS(Bloch) on the libraries where the baseline is defined (13-point spans)")
for b in ("bulk", "aH", "lookupA", "lookupB"):
    sel = [r for r in rows if np.isfinite(r[b])]
    y = np.array([r["y13"] for r in sel])
    eb = np.array([r["Bloch"] for r in sel]) - y
    ek = np.array([r[b] for r in sel]) - y
    d = []
    for _ in range(NB):
        i = rng.integers(0, len(y), len(y))
        d.append(rms(ek[i]) - rms(eb[i]))
    lo, hi = ci(d)
    print(f"  {b:8s} n {len(sel):2d}  RMS {rms(ek):.2f} vs Bloch {rms(eb):.2f}  diff {rms(ek) - rms(eb):+.2f} fs "
          f"[{lo:+.2f}, {hi:+.2f}]  ({', '.join(r['id'] for r in sel) if len(sel) < 8 else 'all but holes'})")
    if b == "lookupB":
        for r in sel:
            print(f"      {r['id']:14s} RCWA {r['y13']:.2f}  lookupB err {r[b] - r['y13']:+.2f}  Bloch err "
                  f"{r['Bloch'] - r['y13']:+.2f}")

print("\n(c) pass rates under the registered windows (pred/RCWA13: #57 [0.85, 1.05], #62 [0.90, 1.10]); Wilson 95 % CI")
for b in ("Bloch", "bulk", "aH", "lookupA", "lookupB"):
    for lab, sel in (("all defined", [r for r in rows if np.isfinite(r[b])]),
                     ("12 (holes out)", [r for r in rows if np.isfinite(r[b]) and r["id"] != "#57 holes"])):
        if b != "Bloch" and lab != "all defined":
            continue
        k = sum(WIN[r["tag"]][0] <= r[b] / r["y13"] <= WIN[r["tag"]][1] for r in sel)
        lo, hi = wilson(k, len(sel))
        print(f"  {b:8s} {lab:15s} {k:2d}/{len(sel):2d}  [{lo:.2f}, {hi:.2f}]")
k57 = {b: sum(T.LO <= r[b] / r["y13"] <= T.HI for r in rows if r["id"].startswith("#57 P")) for b in ("Bloch", "bulk", "aH", "lookupA")}
print(f"  #57 B+C (4 (P, w) spans) alone: " + ", ".join(f"{b} {v}/4" for b, v in k57.items()))
print("  Non-span registered tests:")
print("    #57 qualitative 1 (P 200 span > 20 % below each other (P, w)) and qualitative 2 (period effect >= 2x")
print("    the w effect) need a predictor that sees P and w: bulk, a*H and lookupA give one value for all four")
print("    (P, w) libraries, so they fail both. #57 union (pillars+holes+cross within 0.3 fs of pillars) and")
print("    #62 substrate (silica vs sapphire within 10 %) are scored on RCWA alone: any predictor that ignores")
print("    shape family or substrate 'passes' them, so they do not discriminate between predictors.")
