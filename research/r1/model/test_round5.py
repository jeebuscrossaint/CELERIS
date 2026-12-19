"""Score the round-5 pre-registered predictions (predict5.txt; tag r1-prereg-v5).

Written 2026-12-18 (registered 2026-12-19) before any round-5 library existed. Reads the registered spans from predict5.txt (sha256
in the pre-registration issue; never edit it) and the measured libraries in out/round5-B13 (sweep.py
config round5, 13 band points), span rows at the 0.30 amplitude threshold. Resonant = some atom with
amp >= 0.30 has fit_rms_rad > 0.45.
  Q1 span:      per library, pass if model / span_fs in [0.90, 1.10]; no aggregate rule.
  Q2 mechanism: over resonant libraries, pass if model / span_rms_cut_fs in [0.90, 1.10]; SUCCESS if >= 75 %
                pass; INCONCLUSIVE if fewer than 3 resonant libraries.
  Q3 direction: model/RCWA of R5-5 > R5-6 and of R5-7 > R5-8; SUCCESS only if both.
  Q4 resonance: predicted resonant R5-1..R5-4, linear R5-7/R5-8 (R5-5/R5-6 unscored); SUCCESS if 6/6 agree.

    python research/r1/model/test_round5.py [--out research/r1/out]
"""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LO, HI = 0.90, 1.10
CUT = 0.45
STEM = {"R5-1": "pb-tio2-on-sio2-H1.30-P300-w60",
        "R5-2": "pb-tio2-on-sio2-H1.40-P300-w60",
        "R5-3": "pb-gan-on-sio2-H1.00-P300-w60",
        "R5-4": "pb-gan-on-sio2-H1.20-P300-w60",
        "R5-5": "pb-tio2-on-sio2-H1.00-P220-w60",
        "R5-6": "pb-tio2-on-sio2-H1.00-P280-w60",
        "R5-7": "pb-si3n4-on-sio2-H1.30-P220-w60",
        "R5-8": "pb-si3n4-on-sio2-H1.30-P280-w60"}
Q4 = {"R5-1": True, "R5-2": True, "R5-3": True, "R5-4": True, "R5-7": False, "R5-8": False}
PAIRS = (("R5-5", "R5-6", "TiO2"), ("R5-7", "R5-8", "Si3N4"))


def registered():
    """Parse predict5.txt: {id: model span (fs)}."""
    out = {}
    for line in (HERE / "predict5.txt").read_text().splitlines():
        p = line.split()
        if p and p[0] in STEM:
            out[p[0]] = float(p[7])
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(HERE.parent / "out"))
    out = Path(ap.parse_args().out)
    reg = registered()
    assert set(reg) == set(STEM), reg
    print("Round 5 (pre-registered, tag r1-prereg-v5): PB resonance-prone libraries + period ladder")
    print(f"{'id':5s} {'library':34s} {'pred':>6s} {'RCWA':>6s} {'ratio':>7s} {'Q1':>5s} {'fit_max':>7s} "
          f"{'reson':>5s} {'cut':>6s} {'r_cut':>7s} {'Q2':>5s} {'Q4':>9s}")
    ratio, n1, p1, n2, p2, n4, a4 = {}, 0, 0, 0, 0, 0, 0
    for i, stem in STEM.items():
        f = out / "round5-B13" / f"{stem}.json"
        if not f.exists():
            print(f"{i:5s} {stem:34s} not built")
            continue
        d = json.loads(f.read_text())
        assert d["n_band"] == 13 and abs(d["curve"][0]["threshold"] - 0.30) < 1e-9
        m, mc = d["curve"][0]["span_fs"], d["curve"][0]["span_rms_cut_fs"]
        fm = max(a["fit_rms_rad"] for a in d["atoms"] if a["amp"] >= 0.30)
        res = fm > CUT
        r = reg[i] / m
        ratio[i] = r
        ok1 = LO <= r <= HI
        n1 += 1; p1 += ok1
        q2 = "-"
        rc = reg[i] / mc if mc else None
        if res:
            ok2 = rc is not None and LO <= rc <= HI
            n2 += 1; p2 += ok2
            q2 = "PASS" if ok2 else "FAIL"
        q4 = "-"
        if i in Q4:
            n4 += 1; a4 += Q4[i] == res
            q4 = "AGREE" if Q4[i] == res else "NO"
        print(f"{i:5s} {stem:34s} {reg[i]:6.2f} {m:6.2f} {r:7.4f} {'PASS' if ok1 else 'FAIL':>5s} {fm:7.2f} "
              f"{'yes' if res else 'no':>5s} {'-' if mc is None else f'{mc:6.2f}':>6s} "
              f"{'-' if rc is None else f'{rc:7.4f}':>7s} {q2:>5s} {q4:>9s}")
    if n1:
        print(f"Q1 span: {p1}/{n1} pass")
        v2 = ("INCONCLUSIVE (fewer than 3 resonant libraries)" if n2 < 3 else
              ("SUCCESS" if p2 >= 0.75 * n2 else "FAIL"))
        print(f"Q2 mechanism: {p2}/{n2} resonant libraries pass the cut span -> {v2}")
        q3 = [(a, b, lab, ratio[a] > ratio[b]) for a, b, lab in PAIRS if a in ratio and b in ratio]
        for a, b, lab, ok in q3:
            print(f"Q3 {lab}: ratio {a} {ratio[a]:.4f} vs {b} {ratio[b]:.4f} -> {'holds' if ok else 'does not hold'}")
        v3 = "SUCCESS" if len(q3) == 2 and all(x[3] for x in q3) else ("FAIL" if len(q3) == 2 else "pending")
        print(f"Q3 direction: {sum(x[3] for x in q3)}/{len(q3)} pairs -> {v3}")
        v4 = "SUCCESS" if n4 == 6 and a4 == 6 else ("FAIL" if n4 == 6 else "pending")
        print(f"Q4 resonance rule: {a4}/{n4} agree -> {v4}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
