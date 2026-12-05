"""Score the pre-registered predictions of issue #57 against the RCWA test libraries.

Written 2026-12-05, after #57 was posted and BEFORE any test library was built. The
predicted numbers below are copied from #57 and must never be edited. Pass criterion
(#57): model/measured span in [0.85, 1.05], span at the 0.30 amplitude threshold.

Usage:  python research/r1/model/test57.py [--out research/r1/out]
Reads   <out>/pw/*.json      (test B+C, `sweep.py run --config pw`)
        <out>/shapes/*.json  (test A, `sweep.py run --config shapes`)
        <out>/full-M10/prop-tio2-on-sio2-H1.00.json (pillars-only reference, P300 w60 M10)
"""
import argparse
import json
from pathlib import Path

LO, HI = 0.85, 1.05

# Test B+C (#57): TiO2 prop on silica, H = 1.0 um, M = 10. (P nm, w nm) -> (span fs, eta_PM)
PW = {(300, 40): (6.90, 0.510), (250, 50): (6.07, 0.449),
      (300, 100): (5.93, 0.439), (200, 60): (4.48, 0.332)}
# Test A (#57): TiO2 prop, P 300, w 60, H 1.0. Family -> predicted span (fs).
SHAPES = {"holes": 1.22, "cross": 4.88}
UNION_TOL_FS = 0.3  # union span must be within this of the measured pillar-only span
THR = 0.30


def span_at(atoms: list, thr: float = THR):
    g = [a["gd_fs"] for a in atoms if a["amp"] >= thr]
    return (max(g) - min(g)) if len(g) >= 2 else None


def load_pw(out: Path) -> dict:
    got = {}
    for (P, w) in PW:
        f = out / "pw" / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json"
        if f.exists():
            d = json.loads(f.read_text())
            assert d["M"] == 10 and d["period_override"] and abs(d["period_um"] * 1000 - P) < 1e-6
            got[(P, w)] = d
    return got


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(Path(__file__).resolve().parents[1] / "out"))
    out = Path(ap.parse_args().out)

    got = load_pw(out)
    print("Test B+C (#57): period P and minimum feature w; TiO2 prop, H = 1.0 um, M = 10")
    print(f"{'P':>4s} {'w':>4s} {'pred fs':>8s} {'meas fs':>8s} {'pred/meas':>9s} "
          f"{'pred etaPM':>10s} {'meas etaPM':>10s}  result")
    n_pass = 0
    meas = {}
    for (P, w), (ps, pe) in PW.items():
        if (P, w) not in got:
            print(f"{P:4d} {w:4d} {ps:8.2f} {'—':>8s}  not built yet")
            continue
        c = got[(P, w)]["curve"][0]
        assert abs(c["threshold"] - 0.30) < 1e-9
        ms = c["span_fs"]; meas[(P, w)] = ms
        r = ps / ms
        ok = LO <= r <= HI
        n_pass += ok
        print(f"{P:4d} {w:4d} {ps:8.2f} {ms:8.2f} {r:9.3f} {pe:10.3f} {c['eta_pm']:10.3f}  "
              f"{'PASS' if ok else 'FAIL'}")
    print(f"quantitative: {n_pass}/{len(meas)} pass (of {len(PW)} pre-registered)")

    if len(meas) == len(PW):
        s200 = meas[(200, 60)]
        others = [v for k, v in meas.items() if k != (200, 60)]
        margin = min(1 - s200 / v for v in others)
        print(f"qualitative 1 (P = 200 smallest, >20 % below each other): "
              f"min margin {100 * margin:.1f} % -> {'PASS' if margin > 0.20 else 'FAIL'}")
        # #57: "Changing the period moves the span far more than changing the minimum
        # feature at P = 300 nm does." Not quantified in #57; reported as numbers, and
        # read here as a ratio >= 2 (that reading is logged in DEVIATIONS.md).
        # Period effect at FIXED w = 60 nm: the existing full-M10 TiO2 prop H1.0 library
        # is exactly (P 300, w 60, M 10). Model: 6.79 -> 4.48 fs (2.31) vs w40->w100 at
        # P300 6.90 -> 5.93 fs (0.97), ratio 2.4.
        ref = out / "full-M10" / "prop-tio2-on-sio2-H1.00.json"
        d = json.loads(ref.read_text())
        assert d["M"] == 10 and abs(d["period_um"] - 0.30) < 1e-9 and abs(d["min_feature_um"] - 0.06) < 1e-9
        s300 = d["curve"][0]["span_fs"]
        d_p = abs(s300 - meas[(200, 60)])
        d_w = abs(meas[(300, 40)] - meas[(300, 100)])
        ratio = d_p / d_w if d_w else float("inf")
        print(f"qualitative 2 (period >> min feature): P300->P200 at w60 = {d_p:.2f} fs "
              f"(P300 w60 from full-M10: {s300:.2f}); w40->w100 at P300 = {d_w:.2f} fs; "
              f"ratio {ratio:.1f} (model 2.4) -> {'PASS' if ratio >= 2 else 'FAIL'} (ratio >= 2)")

    print()
    print("Test A (#57): shape families; TiO2 prop, P = 300 nm, w = 60 nm, H = 1.0 um, M = 10")
    ref = out / "full-M10" / "prop-tio2-on-sio2-H1.00.json"
    pill = json.loads(ref.read_text())
    fam = {}
    for k, ps in SHAPES.items():
        f = out / "shapes" / f"{k}-tio2-on-sio2-H1.00-P300-w60.json"
        if not f.exists():
            print(f"  {k:6s} predicted {ps:5.2f} fs  not built yet")
            continue
        d = json.loads(f.read_text())
        assert d["M"] == 10 and d["kind"] == k
        fam[k] = d
        ms = d["curve"][0]["span_fs"]
        r = ps / ms if ms else float("nan")
        print(f"  {k:6s} predicted {ps:5.2f} fs  measured {ms:5.2f} fs  pred/meas {r:5.3f}  "
              f"{'PASS' if LO <= r <= HI else 'FAIL'}")
    if len(fam) == len(SHAPES):
        sp = span_at(pill["atoms"])
        su = span_at(pill["atoms"] + fam["holes"]["atoms"] + fam["cross"]["atoms"])
        print(f"  union  pillars-only {sp:5.2f} fs, pillars+holes+cross {su:5.2f} fs, "
              f"diff {su - sp:+5.2f} fs (model: 6.79 both) -> "
              f"{'PASS' if abs(su - sp) <= UNION_TOL_FS else 'FAIL'} (|diff| <= {UNION_TOL_FS})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
