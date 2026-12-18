"""Score the round-4 pre-registered predictions (predict4.txt; tag r1-prereg-v4).

Written 2026-12-18 before any round-4 library existed. Reads the registered spans from predict4.txt (sha256
in the pre-registration issue; never edit it) and the measured libraries in out/round4-B13 (sweep.py
config round4, 13 band points), span rows at the 0.30 amplitude threshold:
  P1 span:      pass if model / span_fs in [0.90, 1.10].
  P2 cut span:  pass if model / span_rms_cut_fs (atoms with phase-fit RMS <= 0.45 rad) in [0.90, 1.10].
  P3 direction: count of model/RCWA < 1 over the measured libraries; exact two-sided sign test;
                "supported" if >= 5 of 6 are below 1.
  P4 mechanism: each library failing P1 LOW (ratio < 0.90) should pass P2; scored as agreement.

    python research/r1/model/test_round4.py [--out research/r1/out]
"""
import argparse
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
LO, HI = 0.90, 1.10
STEM = {"R4-1": "pb-tio2-on-sio2-H0.80-P250-w60",
        "R4-2": "pb-tio2-on-sio2-H1.20-P250-w60",
        "R4-3": "pb-tio2-on-sio2-H1.00-P200-w60",
        "R4-4": "pb-si3n4-on-sio2-H1.30-P250-w60",
        "R4-5": "pb-gan-on-al2o3-H1.00-P200-w60",
        "R4-6": "pb-gan-on-sio2-H1.00-P250-w60"}


def registered():
    """Parse predict4.txt: {id: model span (fs)}."""
    out = {}
    for line in (HERE / "predict4.txt").read_text().splitlines():
        p = line.split()
        if p and p[0] in STEM:
            out[p[0]] = float(p[7])
    return out


def sign_p(k, n):
    """Exact two-sided sign-test p for k of n below 1 (p = 0.5)."""
    tail = sum(comb(n, i) for i in range(0, min(k, n - k) + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(HERE.parent / "out"))
    out = Path(ap.parse_args().out)
    reg = registered()
    print("Round 4 (pre-registered, tag r1-prereg-v4): PB spans off the development periods")
    print(f"{'id':5s} {'library':34s} {'pred':>6s} {'RCWA':>6s} {'ratio':>6s} {'P1':>5s} {'cut':>6s} "
          f"{'r_cut':>6s} {'P2':>5s} {'P4':>6s}")
    n = p1 = p2 = below = n4 = p4 = 0
    for i, stem in STEM.items():
        f = out / "round4-B13" / f"{stem}.json"
        if not f.exists():
            print(f"{i:5s} {stem:34s} not built")
            continue
        d = json.loads(f.read_text())
        assert d["n_band"] == 13 and abs(d["curve"][0]["threshold"] - 0.30) < 1e-9
        m, mc = d["curve"][0]["span_fs"], d["curve"][0]["span_rms_cut_fs"]
        r = reg[i] / m
        rc = reg[i] / mc if mc else None
        ok1, ok2 = LO <= r <= HI, rc is not None and LO <= rc <= HI
        n += 1; p1 += ok1; p2 += ok2; below += r < 1
        t4 = None
        if r < LO:
            t4 = ok2
            n4 += 1; p4 += t4
        print(f"{i:5s} {stem:34s} {reg[i]:6.2f} {m:6.2f} {r:6.3f} {'PASS' if ok1 else 'FAIL':>5s} "
              f"{'-' if mc is None else f'{mc:6.2f}':>6s} {'-' if rc is None else f'{rc:6.3f}':>6s} "
              f"{'PASS' if ok2 else 'FAIL':>5s} {'-' if t4 is None else ('AGREE' if t4 else 'NO'):>6s}")
    if n:
        print(f"P1 span: {p1}/{n} pass   P2 cut span: {p2}/{n} pass   P3 direction: {below}/{n} below 1 "
              f"(sign test p {sign_p(below, n):.3f}; {'SUPPORTED' if n == 6 and below >= 5 else 'not supported'})"
              f"   P4 mechanism: {p4}/{n4} agree")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
