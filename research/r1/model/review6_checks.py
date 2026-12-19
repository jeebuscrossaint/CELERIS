"""Mock review #6 checks (2026-12-19): period regression, fixed-series ladders, Q2/Q4 robustness, multiplicity.

EXPLORATORY (post-hoc, after round 5 / #66 was scored), not pre-registered. Registered numbers only.

Rows: tables.held_out() (every registered span prediction with a built library, #57-#66, n 34), with
fit_max = largest phase-fit RMS among atoms with amp >= 0.30 and resonant = fit_max > 0.45 rad.

(1) Multiple regression ratio ~ P/100 + resonant + material + kind (least squares), with a permutation
    p for the P coefficient (P permuted over libraries, 20 000 times, fixed seed).
(2) Fixed material / substrate / kind / H series among the held-out libraries at >= 3 periods: ratio by P, slope.
(3) Q2 pooled: every held-out resonant PB library, raw span vs cut span (0.45 rad) in [0.90, 1.10].
(4) Q4 cut sensitivity: the registered #66 rule (TiO2 PB on SiO2 at P 300 with H >= 0.6, GaN PB on SiO2 at
    P 300 -> resonant; Si3N4 PB -> not) scored on the six #66 libraries and on all earlier PB libraries
    in its scope (development + held out), at cuts 0.35 / 0.40 / 0.45 / 0.50 / 0.55 rad.
(5) Every registered verdict that failed (span items + rule-level tests), from out/tables/table1_registered.md.
(6) Held-out RMS with a round-cluster bootstrap (resample the five rounds with replacement) next to the
    library bootstrap.

    python research/r1/model/review6_checks.py > research/r1/model/review6_checks.txt
"""
import contextlib
import datetime
import glob
import io
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
with contextlib.redirect_stdout(io.StringIO()):
    import tables as TB  # noqa: E402

REPO = HERE.parent.parent.parent
OUT = HERE.parent / "out"
SEED, NP, NB = 20261219, 20000, 10000
CUT = 0.45


def fitmax(d):
    return max(a["fit_rms_rad"] for a in d["atoms"] if a["amp"] >= 0.30)


def rows():
    rs = TB.held_out()
    for r in rs:
        d = json.loads((REPO / r["src"]).read_text())
        r["P"] = round(d["period_um"] * 1000)
        r["fit_max"] = fitmax(d)
        r["res"] = r["fit_max"] > CUT
        r["cut"] = d["curve"][0]["span_rms_cut_fs"]
    return rs


def design(rs, P=None):
    mats = sorted({r["mat"] for r in rs})
    X = []
    for i, r in enumerate(rs):
        x = [1.0, (r["P"] if P is None else P[i]) / 100, float(r["res"])]
        x += [float(r["mat"] == m) for m in mats[1:]]
        x += [float(r["mech"] == "pb")]
        X.append(x)
    return np.array(X), ["const", "P/100", "resonant"] + [f"mat={m}" for m in mats[1:]] + ["kind=pb"]


def rule(mat, sub, P, H):
    """The registered #66 Q4 rule; None = outside its scope."""
    if mat == "tio2" and sub == "sio2" and P == 300:
        return H >= 0.6
    if mat == "gan" and sub == "sio2" and P == 300:
        return True
    if mat == "si3n4":
        return False
    return None


def main():
    rs = rows()
    rng = np.random.default_rng(SEED)
    print("EXPLORATORY (post-hoc, mock review #6), not pre-registered.")
    print(f"Run {datetime.date.today().isoformat()}. Script research/r1/model/review6_checks.py (rows: tables.held_out(), n {len(rs)}).")
    print()

    print("(1) ratio ~ P/100 + resonant + material + kind (least squares)")
    y = np.array([r["ratio"] for r in rs])
    X, names = design(rs)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    Ps = np.array([r["P"] for r in rs], float)
    perm = []
    for _ in range(NP):
        Xp, _ = design(rs, rng.permutation(Ps))
        perm.append(np.linalg.lstsq(Xp, y, rcond=None)[0][1])
    p = float(np.mean(np.abs(perm) >= abs(b[1])))
    for n_, v in zip(names, b):
        print(f"  {n_:12s} {v:+.4f}")
    print(f"  P/100 coefficient {b[1]:+.4f}, permutation p {p:.3g}  (pooled slope without covariates: period_bias_r5.txt)")
    print()

    print("(2) Fixed material/substrate/kind/H series at >= 3 periods (held-out libraries)")
    allf = {}
    for f in glob.glob(str(OUT / "*-B13" / "*.json")):
        if "coverage" in f or "M10" in f or "m10" in f:
            continue
        d = json.loads(Path(f).read_text())
        if d.get("n_band") != 13 or "curve" not in d:
            continue
        allf.setdefault(Path(f).stem, (f, d))
    held = {r["lib"]: r for r in rs}
    series = {}
    for r in rs:
        series.setdefault((r["mat"], r["sub"], r["mech"], round(r["H"], 2)), []).append(r)
    for k, s in sorted(series.items()):
        Pset = sorted({r["P"] for r in s})
        if len(Pset) < 3:
            continue
        s = sorted(s, key=lambda r: r["P"])
        x = np.array([r["P"] for r in s]) / 100
        yy = np.array([r["ratio"] for r in s])
        sl = np.polyfit(x, yy, 1)[0]
        print(f"  {k[0]}/{k[1]} {k[2]} H {k[3]:.2f}: " +
              "  ".join(f"P{r['P']} {r['ratio']:.3f}{'*' if r['res'] else ''}" for r in s) +
              f"   slope {sl:+.3f} per +100 nm   (* = resonant)")
    print("  (held-out rows only; series with >= 3 distinct periods)")
    print()

    print("(3) Q2 pooled: held-out resonant PB libraries, raw span vs 0.45 rad cut span in [0.90, 1.10]")
    res = [r for r in rs if r["mech"] == "pb" and r["res"]]
    for r in res:
        rc = r["pred"] / r["cut"]
        print(f"  {r['id']:6s} {r['round']:4s} {r['lib']:34s} fit_max {r['fit_max']:.2f}  raw {r['ratio']:.3f} "
              f"{'PASS' if 0.9 <= r['ratio'] <= 1.1 else 'FAIL'}  cut {rc:.3f} {'PASS' if 0.9 <= rc <= 1.1 else 'FAIL'}"
              f"{'  (cut = span)' if abs(r['cut'] - r['rcwa']) < 1e-9 else ''}")
    nraw = sum(0.9 <= r["ratio"] <= 1.1 for r in res)
    ncut = sum(0.9 <= r["pred"] / r["cut"] <= 1.1 for r in res)
    ninf = sum(abs(r["cut"] - r["rcwa"]) > 1e-9 for r in res)
    print(f"  n {len(res)}: raw {nraw}/{len(res)} pass, cut {ncut}/{len(res)} pass; the cut changes the span in {ninf}/{len(res)}")
    print("  Note: the cut only removes atoms, so cut span <= span and pred/cut >= pred/span; a library under-predicted")
    print("  on the raw span can only move up toward the window.")
    print()

    print("(4) Q4 rule cut sensitivity (rule fixed 2026-12-19 at 0.45 rad)")
    pb = []
    for stem, (f, d) in allf.items():
        if d["kind"] != "pb":
            continue
        P = round(d["period_um"] * 1000)
        pr = rule(d["material"], d["substrate"], P, d["height_um"])
        if pr is None:
            continue
        pb.append(dict(stem=stem, f=f, fm=fitmax(d), pr=pr, r66=stem in {r["lib"] for r in rs if r["round"] == "#66"}))
    for c in (0.35, 0.40, 0.45, 0.50, 0.55):
        a66 = [x["pr"] == (x["fm"] > c) for x in pb if x["r66"]]
        aold = [x["pr"] == (x["fm"] > c) for x in pb if not x["r66"]]
        print(f"  cut {c:.2f}: #66 scored libraries {sum(a66)}/{len(a66)} agree;  earlier in-scope PB libraries "
              f"{sum(aold)}/{len(aold)} agree")
    print("  in-scope libraries near the cut (0.35 < fit_max < 0.55): " +
          ", ".join(f"{x['stem']} {x['fm']:.2f} (pred {'res' if x['pr'] else 'lin'})"
                    for x in sorted(pb, key=lambda x: x["fm"]) if 0.35 < x["fm"] < 0.55))
    oos = [r for r in rs if r["mech"] == "pb" and rule(r["mat"], r["sub"], r["P"], r["H"]) is None and r["res"]]
    print("  resonant held-out PB libraries OUTSIDE the rule's scope: " +
          ", ".join(f"{r['id']} {r['lib']} {r['fit_max']:.2f}" for r in oos))
    print()

    print("(5) Every registered verdict that FAILED (out/tables/table1_registered.md)")
    t1 = (OUT / "tables" / "table1_registered.md").read_text().splitlines()
    nf = 0
    for line in t1:
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) >= 8 and c[-1].startswith("FAIL"):
            nf += 1
            print(f"  {c[0]:8s} {c[1]:4s} {c[2]:52s} pred {c[3]:>5s}  meas {c[4]:>22s}  ratio {c[5]:>7s}  window {c[6]}")
    print(f"  total failed registered verdicts: {nf}")
    print()

    print("(6) Held-out RMS (fs): library bootstrap vs round-cluster bootstrap (95 %)")
    for lab, f in (("all", lambda r: True), ("PB", lambda r: r["mech"] == "pb"),
                   ("non-PB", lambda r: r["mech"] != "pb")):
        s = [r for r in rs if f(r)]
        e = np.array([r["pred"] - r["rcwa"] for r in s])
        rms = np.sqrt(np.mean(e ** 2))
        lb = [np.sqrt(np.mean(e[rng.integers(0, len(e), len(e))] ** 2)) for _ in range(NB)]
        rounds = sorted({r["round"] for r in s})
        by = {k: np.array([r["pred"] - r["rcwa"] for r in s if r["round"] == k]) for k in rounds}
        cb = []
        for _ in range(NB):
            pick = rng.choice(rounds, len(rounds))
            v = np.concatenate([by[k] for k in pick])
            cb.append(np.sqrt(np.mean(v ** 2)))
        print(f"  {lab:7s} n {len(s):2d} rounds {len(rounds)}  RMS {rms:.2f}  library CI [{np.percentile(lb, 2.5):.2f}, "
              f"{np.percentile(lb, 97.5):.2f}]  round-cluster CI [{np.percentile(cb, 2.5):.2f}, {np.percentile(cb, 97.5):.2f}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
