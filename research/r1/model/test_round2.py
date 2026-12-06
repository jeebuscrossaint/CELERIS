"""Score the round-2 pre-registered predictions (predict2.txt; tag r1-prereg-v2).

Written 2026-12-06 before any round-2 library was built. The predicted spans below are
copied from predict2.txt and must never be edited. Protocol (registered in predict2.py):
13 band points, span at the 0.30 amplitude threshold; pass if model/RCWA in [0.90, 1.10];
substrate test: R2-1 and R2-2 RCWA spans within 10 % of their mean. The 25-point
convergence span and the 0.45 rad linear-phase-cut span are reported alongside (not scored).

    python research/r1/model/test_round2.py [--out research/r1/out]
"""
import argparse
import json
from pathlib import Path

LO, HI = 0.90, 1.10
RMS_CUT = 0.45
PRED = {  # id: (result dir, file stem, predicted span fs)
    "R2-1": ("round2m10-B13", "prop-tio2-on-sio2-H1.00-P250-w60", 5.89),
    "R2-2": ("round2m10-B13", "prop-tio2-on-al2o3-H1.00-P250-w60", 5.89),
    "R2-3": ("round2m6-B13", "prop-si3n4-on-sio2-H1.20-P250-w60", 3.70),
    "R2-4": ("round2m6-B13", "prop-gan-on-al2o3-H0.80-P200-w60", 3.23),
    "R2-5": ("round2m10-B13", "prop-tio2-on-sio2-H0.60-P300-w40", 4.14),
    "R2-6": ("round2m6-B13", "pb-tio2-on-sio2-H0.70-P300-w60", 3.84),
    "R2-7": ("round2m6-B13", "pb-si3n4-on-sio2-H1.30-P300-w60", 3.97),
}


def cut_span(d):
    g = [a["gd_fs"] for a in d["atoms"] if a["amp"] >= 0.30 and a["fit_rms_rad"] <= RMS_CUT]
    return (max(g) - min(g)) if len(g) >= 2 else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(Path(__file__).resolve().parents[1] / "out"))
    out = Path(ap.parse_args().out)
    print("Round 2 (pre-registered, tag r1-prereg-v2): pass if model/RCWA in [0.90, 1.10]")
    print(f"{'id':5s} {'library':36s} {'pred':>6s} {'RCWA13':>7s} {'ratio':>6s} {'result':>6s} "
          f"{'RCWA25':>7s} {'cut.45':>7s}")
    spans, n_pass, n = {}, 0, 0
    for i, (dname, stem, ps) in PRED.items():
        f = out / dname / f"{stem}.json"
        if not f.exists():
            print(f"{i:5s} {stem:36s} {ps:6.2f}  not built yet")
            continue
        d = json.loads(f.read_text())
        assert d["n_band"] == 13, f"{f}: n_band {d['n_band']} (protocol: 13)"
        c = d["curve"][0]
        assert abs(c["threshold"] - 0.30) < 1e-9
        m = c["span_fs"]; spans[i] = m
        r = ps / m; ok = LO <= r <= HI; n += 1; n_pass += ok
        conv = d.get("convergence") or {}
        s25 = (m + conv["span_change_fs"][0]) if conv.get("span_change_fs") and conv["span_change_fs"][0] is not None else None
        cs = cut_span(d)
        print(f"{i:5s} {stem:36s} {ps:6.2f} {m:7.2f} {r:6.3f} {'PASS' if ok else 'FAIL':>6s} "
              f"{'-' if s25 is None else f'{s25:7.2f}':>7s} {'-' if cs is None else f'{cs:7.2f}':>7s}")
    print(f"span predictions: {n_pass}/{n} pass (of {len(PRED)} registered)")
    if "R2-1" in spans and "R2-2" in spans:
        a, b = spans["R2-1"], spans["R2-2"]
        rel = abs(a - b) / (0.5 * (a + b))
        print(f"substrate test (same P 250 nm): silica {a:.2f} fs, sapphire {b:.2f} fs, "
              f"difference {100*rel:.1f} % of mean -> {'PASS' if rel <= 0.10 else 'FAIL'} (<= 10 %)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
