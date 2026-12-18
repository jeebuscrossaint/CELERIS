"""Held-out accuracy split by phase mechanism (mock review #4, referee item M1; 2026-12-18).

EXPLORATORY (post-hoc, mock review #4), not pre-registered. Computed on registered numbers only.

The held-out set is every registered SPAN prediction of #57 (tag r1-prereg-v1), #62 (r1-prereg-v2) and
#63 T1 (r1-prereg-v3): n = 6 + 7 + 7 = 20. RCWA = 13-band-point span at the 0.30 amplitude threshold
(the rule fixed 2026-12-07; #57 was first scored at 7 points, and both verdicts are listed for it).
Registered windows: pred/RCWA in [0.85, 1.05] for #57, [0.90, 1.10] for #62 and #63 T1.

Sources (imported, not re-derived):
  #57 + #62 rows: heldout_stats.rows (registered numbers from test57.PW/SHAPES and test_round2.PRED,
                  13-point RCWA spans from out/{pw,shapes}-B13 and out/round2m{6,10}-B13)
  #63 T1 rows:    test_round3.registered() (parses predict3.txt) + test_round3.STEM -> out/round3m{6,10}-B13
  windows:        test57.LO/HI, test_round2.LO/HI, test_round3.LO/HI
  #57 7-point:    out/pw/*.json, out/shapes/*.json (the data test57.py first scored)
  development:    heldout_stats.full = g1_baselines.records() on the 13-point view (36 'full' libraries),
                  Bloch = BLOCHf (fully predictive, the stats_b13.txt headline, RMS 0.34 fs)

Mechanism classes: 'prop' (propagation-phase pillars), 'pb' (geometric phase), 'cross' and 'holes'
(#57 test A shape families; both are propagation-phase, i.e. non-PB). Subsets reported: all 20; non-PB
(prop + cross + holes, n 14); non-PB without holes (n 13, the referee's set); pillar prop only (n 12);
PB (n 6); holes and cross listed separately.

Statistics per subset: RMS, MAPE, mean bias (pred - RCWA), # under-predicted with the exact two-sided
sign test, pass count under each item's registered window, and a bootstrap 95 % CI of the RMS
(10 000 resamples of the libraries, fixed seed). Same for the development set split prop / PB.

    python research/r1/model/heldout_split.py > research/r1/model/heldout_split.txt
"""
import contextlib
import datetime
import io
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE))
with contextlib.redirect_stdout(io.StringIO()):  # heldout_stats prints its own report at import
    import heldout_stats as HS  # noqa: E402
import test57 as T  # noqa: E402
import test_round2 as T2  # noqa: E402
import test_round3 as T3  # noqa: E402

SEED = 20261218
NB = 10000
WIN = {"#57": (T.LO, T.HI), "#62": (T2.LO, T2.HI), "#63": (T3.LO, T3.HI)}
# file each #57 / #62 held-out row was read from (same paths heldout_stats.py builds)
SRC = {f"#57 P{P} w{w}": OUT / "pw-B13" / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json" for (P, w) in T.PW}
SRC.update({f"#57 {fam}": OUT / "shapes-B13" / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json" for fam in T.SHAPES})
SRC.update({i: OUT / dname / f"{stem}.json" for i, (dname, stem, _) in T2.PRED.items()})
SRC7 = {f"#57 P{P} w{w}": OUT / "pw" / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json" for (P, w) in T.PW}
SRC7.update({f"#57 {fam}": OUT / "shapes" / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json" for fam in T.SHAPES})


def lib(f):
    d = json.loads(Path(f).read_text())
    assert abs(d["curve"][0]["threshold"] - 0.30) < 1e-9
    return d


def held_out():
    rows = []
    for r in HS.rows:  # #57 (6) + #62 (7), registered numbers + 13-point RCWA
        d = lib(SRC[r["id"]])
        assert d["n_band"] == 13 and abs(d["curve"][0]["span_fs"] - r["y13"]) < 1e-12
        rows.append(dict(id=r["id"], round=r["tag"], src=str(SRC[r["id"]].relative_to(OUT.parent.parent.parent)),
                         lib=SRC[r["id"]].stem, mech=d["kind"], pred=r["Bloch"], rcwa=r["y13"]))
    r3, _ = T3.registered()
    for i, (cfg, stem) in T3.STEM.items():
        f = OUT / f"{cfg}-B13" / f"{stem}.json"
        d = lib(f)
        assert d["n_band"] == 13 and d["kind"] == r3[i]["kind"]
        rows.append(dict(id=i, round="#63", src=str(f.relative_to(OUT.parent.parent.parent)), lib=stem,
                         mech=d["kind"], pred=r3[i]["span"], rcwa=d["curve"][0]["span_fs"]))
    for r in rows:
        lo, hi = WIN[r["round"]]
        r["ratio"] = r["pred"] / r["rcwa"]
        r["win"] = f"[{lo:.2f}, {hi:.2f}]"
        r["pass"] = lo <= r["ratio"] <= hi
        if r["id"] in SRC7:
            y7 = lib(SRC7[r["id"]])["curve"][0]["span_fs"]
            r["pass7"] = lo <= r["pred"] / y7 <= hi
            r["rcwa7"] = y7
    return rows


def sign_p(e):
    """Exact two-sided sign test on the signs of e (zeros dropped), as heldout_stats.py."""
    u, o = int((e < 0).sum()), int((e > 0).sum())
    n = u + o
    if n == 0:
        return 1.0
    return min(1.0, 2 * sum(math.comb(n, k) for k in range(max(u, o), n + 1)) / 2 ** n)


def summary(label, pred, y, ok, rng):
    e = pred - y
    n = len(e)
    rms = float(np.sqrt(np.mean(e ** 2)))
    if n >= 2:
        bs = []
        for _ in range(NB):
            i = rng.integers(0, n, n)
            bs.append(np.sqrt(np.mean(e[i] ** 2)))
        ci = f"[{np.percentile(bs, 2.5):.2f}, {np.percentile(bs, 97.5):.2f}]"
    else:
        ci = "(n 1)"
    ps = "-" if ok is None else f"{int(np.sum(ok))}/{n}"
    print(f"  {label:34s} n {n:2d}  RMS {rms:.2f} fs {ci:14s} MAPE {100 * np.mean(np.abs(e) / y):5.1f} %  "
          f"bias {e.mean():+.2f} fs  under {int((e < 0).sum()):2d}/{n:<2d} (sign p {sign_p(e):.2g})  pass {ps}")


def main():
    rows = held_out()
    print("EXPLORATORY (post-hoc, mock review #4), not pre-registered.")
    print(f"Run {datetime.date.today().isoformat()}. Script research/r1/model/heldout_split.py.")
    print("Source files read:")
    print("  research/r1/model/heldout_stats.py (imported: rows, full), test57.py, test_round2.py, test_round3.py,")
    print("  predict3.txt (via test_round3.registered()), g1_baselines.py + analyze.py (via heldout_stats),")
    for r in rows:
        print(f"  {r['src']}")
    for k, f in SRC7.items():
        print(f"  {f.relative_to(OUT.parent.parent.parent)}  (#57 7-point, as first scored)")
    print("  research/r1/out/{full,control,full-M10}-B13/*.json (development set, via heldout_stats.full)")
    print(f"Bootstrap: {NB} resamples of the libraries, seed {SEED}. Sign test: exact two-sided, zeros dropped.")
    print()

    print("(1) Held-out list: every registered span prediction (#57, #62, #63 T1); RCWA at 13 band points")
    print(f"{'id':14s} {'round':5s} {'library':38s} {'mech':5s} {'pred':>5s} {'RCWA':>5s} {'ratio':>6s} "
          f"{'window':12s} {'pass':4s}  {'#57 7-pt (as first scored)':s}")
    for r in rows:
        x = f"RCWA7 {r['rcwa7']:.2f} {'PASS' if r['pass7'] else 'FAIL'}" if "pass7" in r else ""
        print(f"{r['id']:14s} {r['round']:5s} {r['lib']:38s} {r['mech']:5s} {r['pred']:5.2f} {r['rcwa']:5.2f} "
              f"{r['ratio']:6.3f} {r['win']:12s} {'PASS' if r['pass'] else 'FAIL':4s}  {x}")
    print(f"n = {len(rows)}; by round: " + ", ".join(f"{t} {sum(r['round'] == t for r in rows)}" for t in WIN)
          + "; by mechanism: " + ", ".join(f"{m} {sum(r['mech'] == m for r in rows)}"
                                           for m in ("prop", "pb", "cross", "holes")))
    print("Classification: mech is the library JSON 'kind' field. cross and holes are #57 shape families of")
    print("TiO2 propagation-phase atoms, so they are non-PB; they are also listed on their own below.")
    print()

    rng = np.random.default_rng(SEED)
    print("(2) Held-out statistics (pred - RCWA13); pass under each item's registered window")
    subsets = [
        ("all", lambda r: True),
        ("non-PB (prop + cross + holes)", lambda r: r["mech"] != "pb"),
        ("non-PB without holes", lambda r: r["mech"] in ("prop", "cross")),
        ("prop pillars only", lambda r: r["mech"] == "prop"),
        ("PB", lambda r: r["mech"] == "pb"),
        ("cross", lambda r: r["mech"] == "cross"),
        ("holes", lambda r: r["mech"] == "holes"),
        ("all without holes", lambda r: r["mech"] != "holes"),
    ]
    for lab, f in subsets:
        sel = [r for r in rows if f(r)]
        summary(lab, np.array([r["pred"] for r in sel]), np.array([r["rcwa"] for r in sel]),
                np.array([r["pass"] for r in sel]), rng)
    print("  by round:")
    for t in WIN:
        for lab, f in (("all", lambda r: True), ("PB", lambda r: r["mech"] == "pb"),
                       ("non-PB", lambda r: r["mech"] != "pb")):
            sel = [r for r in rows if r["round"] == t and f(r)]
            if sel:
                summary(f"{t} {lab}", np.array([r["pred"] for r in sel]), np.array([r["rcwa"] for r in sel]),
                        np.array([r["pass"] for r in sel]), rng)
    p7 = [r for r in rows if "pass7" in r]
    print(f"  #57 at 7 points (as first scored): {sum(r['pass7'] for r in p7)}/{len(p7)} span items pass; "
          f"at 13 points: {sum(r['pass'] for r in p7)}/{len(p7)}")
    print("  PB items: " + ", ".join(f"{r['id']} ({r['lib']}, ratio {r['ratio']:.3f}, "
                                     f"{'PASS' if r['pass'] else 'FAIL'})" for r in rows if r["mech"] == "pb"))
    print()

    print("(3) Development set (36 'full' libraries, 13 points), Bloch fully predictive (BLOCHf); no registered")
    print("    window exists for these, so 'pass' applies the #62/#63 window [0.90, 1.10] for comparison only")
    dev = HS.full
    for lab, f in (("all dev", lambda r: True), ("dev prop", lambda r: r["kind"] == "prop"),
                   ("dev PB", lambda r: r["kind"] == "pb")):
        sel = [r for r in dev if f(r)]
        p = np.array([r["BLOCHf"] for r in sel]); y = np.array([r["meas"] for r in sel])
        summary(lab, p, y, (p / y >= T3.LO) & (p / y <= T3.HI), rng)
    print("  by material (dev):")
    for m in ("gan", "si3n4", "tio2"):
        for k in ("prop", "pb"):
            sel = [r for r in dev if r["mat"] == m and r["kind"] == k]
            p = np.array([r["BLOCHf"] for r in sel]); y = np.array([r["meas"] for r in sel])
            summary(f"dev {m} {k}", p, y, (p / y >= T3.LO) & (p / y <= T3.HI), rng)


if __name__ == "__main__":
    main()
