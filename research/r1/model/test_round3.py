"""Score the round-3 pre-registered predictions (predict3.txt; tag r1-prereg-v3).

Written 2026-12-17 before any round-3 library or f/2 coverage result existed. Reads the registered
numbers from predict3.txt (whose sha256 is in the pre-registration issue; never edit it) and the
measured results:
  T1  out/round3m6-B13, out/round3m10-B13: span at the 0.30 amplitude threshold, 13 band points;
      pass if model/RCWA in [0.90, 1.10].
  T2  out/coverage-round3m6-B13: PB achromat d_s_contig_um at f; pass if |D_S - D_pred| <= 4 um.
  T3  FLAG libraries should fail T1 or (PB) T2; clear ones pass T1 and (PB) T2; scored as agreement.
  T4  out/coverage-{full,control,round2m6}-B13-f0.5: PB achromat d_s_contig_um at f/2;
      pass if |D_S - D_pred| <= 4 um; success if >= 80 % of the libraries not flagged pass.

    python research/r1/model/test_round3.py [--out research/r1/out]
"""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LO, HI, DWIN = 0.90, 1.10, 4.0
STEM = {"R3-1": ("round3m6", "prop-gan-on-sio2-H1.20-P300-w60"),
        "R3-2": ("round3m6", "prop-si3n4-on-sio2-H1.00-P200-w60"),
        "R3-3": ("round3m6", "pb-gan-on-sio2-H0.80-P300-w60"),
        "R3-4": ("round3m6", "pb-tio2-on-sio2-H1.00-P250-w60"),
        "R3-5": ("round3m6", "pb-tio2-on-sio2-H0.90-P300-w60"),
        "R3-6": ("round3m6", "pb-tio2-on-sio2-H1.10-P300-w60"),
        "R3-7": ("round3m10", "prop-tio2-on-sio2-H1.20-P250-w60")}
T4DIR = {"f": "full", "c": "control", "r": "round2m6"}


def registered():
    """Parse predict3.txt: round-3 rows and T4 rows."""
    r3, t4, part = {}, [], 1
    for line in (HERE / "predict3.txt").read_text().splitlines():
        p = line.split()
        if line.startswith("T4:"):
            part = 4
        if part == 1 and p and p[0] in STEM:
            r3[p[0]] = dict(kind=p[2], span=float(p[7]), flag=p[10] == "FLAG",
                            d_pred=float(p[11]) if p[2] == "pb" else None)
        elif part == 4 and p and p[0][:2] in ("f:", "c:", "r:"):
            t4.append(dict(set=T4DIR[p[0][0]], stem=p[0][2:], d_pred=float(p[4]), flag=p[-1] == "FLAG"))
    return r3, t4


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(HERE.parent / "out"))
    out = Path(ap.parse_args().out)
    r3, t4 = registered()
    print("Round 3 (pre-registered, tag r1-prereg-v3)")
    print(f"{'id':5s} {'library':36s} {'pred':>6s} {'RCWA':>6s} {'ratio':>6s} {'T1':>5s} {'D_pred':>6s} "
          f"{'D_S':>5s} {'T2':>5s} {'T3 flag':>8s} {'T3':>6s}")
    n1 = p1 = n2 = p2 = n3 = p3 = 0
    for i, (cfg, stem) in STEM.items():
        reg = r3[i]
        f = out / f"{cfg}-B13" / f"{stem}.json"
        if not f.exists():
            print(f"{i:5s} {stem:36s} not built")
            continue
        d = json.loads(f.read_text())
        assert d["n_band"] == 13 and abs(d["curve"][0]["threshold"] - 0.30) < 1e-9
        m = d["curve"][0]["span_fs"]
        r = reg["span"] / m
        ok1 = LO <= r <= HI
        n1 += 1; p1 += ok1
        ok2, ds_s = None, "-"
        if reg["kind"] == "pb":
            cf = out / f"coverage-{cfg}-B13" / f"{stem}.json"
            if cf.exists():
                ds_ = json.loads(cf.read_text())["designs"]["achromat"]["d_s_contig_um"]
                ok2 = abs(ds_ - reg["d_pred"]) <= DWIN
                n2 += 1; p2 += ok2; ds_s = f"{ds_:5.1f}"
        both = ok1 and (ok2 is not False)
        t3 = None
        if reg["kind"] == "prop" or ok2 is not None:
            t3 = (not both) if reg["flag"] else both
            n3 += 1; p3 += t3
        dp_s = "-" if reg["d_pred"] is None else f"{reg['d_pred']:6.0f}"
        print(f"{i:5s} {stem:36s} {reg['span']:6.2f} {m:6.2f} {r:6.3f} {'PASS' if ok1 else 'FAIL':>5s} "
              f"{dp_s:>6s} "
              f"{ds_s:>5s} {'-' if ok2 is None else ('PASS' if ok2 else 'FAIL'):>5s} "
              f"{'FLAG' if reg['flag'] else 'clear':>8s} {'-' if t3 is None else ('AGREE' if t3 else 'NO'):>6s}")
    print(f"T1 span: {p1}/{n1} pass   T2 PB aperture at f: {p2}/{n2} pass   T3 resonance rule: {p3}/{n3} agree")

    print("\nT4: PB D_S at f/2 (development libraries)")
    nc = pc = na = pa = nn = npass = 0
    for row in t4:
        f = out / f"coverage-{row['set']}-B13-f0.5" / f"{row['stem']}.json"
        if not f.exists():
            print(f"  {row['set']}:{row['stem']:42s} not run")
            continue
        ds_ = json.loads(f.read_text())["designs"]["achromat"]["d_s_contig_um"]
        ok = ds_ is not None and abs(ds_ - row["d_pred"]) <= DWIN
        na += 1; pa += ok
        if not row["flag"]:
            nc += 1; pc += ok
        # Not scored: the naive transfer D_S,ach(f) / sqrt(2) (floored to the grid), for comparison.
        ff = out / f"coverage-{row['set']}-B13" / f"{row['stem']}.json"
        nv = 2 * int(json.loads(ff.read_text())["designs"]["achromat"]["d_s_contig_um"] / 2 ** 0.5 / 2)
        nok = ds_ is not None and abs(ds_ - nv) <= DWIN
        nn += 1; npass += nok
        print(f"  {row['set']}:{row['stem']:42s} D_pred {row['d_pred']:4.0f}  D_S {ds_}  "
              f"{'PASS' if ok else 'FAIL'}{'  (flagged)' if row['flag'] else ''}   naive D_S(f)/sqrt2 {nv} "
              f"{'pass' if nok else 'fail'}")
    if nc:
        print(f"T4: {pc}/{nc} of the not-flagged pass ({100*pc/nc:.0f} %; success >= 80 %) -> "
              f"{'SUCCESS' if pc >= 0.8 * nc else 'FAIL'};  all: {pa}/{na};  naive baseline (not scored): {npass}/{nn}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
