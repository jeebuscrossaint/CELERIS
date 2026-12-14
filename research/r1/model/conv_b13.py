"""Band-sampling convergence of the night-2a libraries, and the #57 tests rescored at 13 points.

Written 2026-12-07 AFTER night 2a (exploratory; #57 verdicts stay the 7-point ones it registered).
For every library rebuilt at 13 band points (pw, shapes, control), prints the 7-, 13- and 25-point
spans (threshold 0.30), then runs the unchanged #57 scorer (`test57.py`) on a temporary view of the
results directory whose `pw` and `shapes` point at the 13-point builds. The pillars-only reference
(`full-M10`) was the 7-point build until night 2b; since 2026-12-14 (mock review #2) the 13-point
`full-M10-B13` is used when it exists.

    python research/r1/model/conv_b13.py [--out research/r1/out]
"""
import argparse
import json
import statistics as st
import subprocess
import sys
import tempfile
from pathlib import Path

PAIRS = [("pw", "pw-B13"), ("shapes", "shapes-B13"), ("control", "control-B13")]


def span(d):
    return d["curve"][0]["span_fs"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(Path(__file__).resolve().parents[1] / "out"))
    out = Path(ap.parse_args().out).resolve()
    print("Band-sampling convergence (span at amplitude threshold 0.30, fs)")
    print(f"{'set':12s} {'library':44s} {'7pt':>6s} {'13pt':>6s} {'7vs13':>7s} {'25pt':>6s} {'13vs25':>7s} {'13pt cut.45':>11s}")
    d713, d1325 = [], []
    for a, b in PAIRS:
        for f in sorted((out / b).glob("*.json")):
            g = out / a / f.name
            d13 = json.loads(f.read_text())
            assert d13["n_band"] == 13 and abs(d13["curve"][0]["threshold"] - 0.30) < 1e-9
            s13 = span(d13)
            s7 = span(json.loads(g.read_text())) if g.exists() else None
            ch = (d13.get("convergence") or {}).get("span_change_fs") or [None]
            s25 = None if ch[0] is None else s13 + ch[0]
            cut = d13["curve"][0].get("span_rms_cut_fs")
            if s7 is not None:
                d713.append(abs(s13 - s7) / s13)
            if s25 is not None and f.stem.split("-")[0] != "holes":
                d1325.append(abs(s25 - s13) / s13)
            fmt = lambda x: "-" if x is None else f"{x:6.2f}"
            pct = lambda x, y: "-" if x is None or y is None else f"{100*(x-y)/y:+6.1f}%"
            print(f"{b:12s} {f.stem:44s} {fmt(s7):>6s} {fmt(s13):>6s} {pct(s7, s13):>7s} {fmt(s25):>6s} "
                  f"{pct(s25, s13):>7s} {fmt(cut):>11s}")
    print(f"|7pt - 13pt| / 13pt: median {100*st.median(d713):.1f} %, max {100*max(d713):.1f} % ({len(d713)} libraries)")
    print(f"|25pt - 13pt| / 13pt, holes excluded: median {100*st.median(d1325):.1f} %, max {100*max(d1325):.1f} % "
          f"({len(d1325)} libraries)")
    print("holes: no stable span (its extreme atoms have phase-fit RMS 0.4-0.6 rad and move ~1 fs with sampling)")
    print()
    print("#57 tests rescored with the 13-point pw and shapes builds (unchanged scorer test57.py):")
    sys.stdout.flush()
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        (t / "pw").symlink_to(out / "pw-B13")
        (t / "shapes").symlink_to(out / "shapes-B13")
        ref = out / "full-M10-B13"
        (t / "full-M10").symlink_to(ref if ref.exists() else out / "full-M10")
        r = subprocess.run([sys.executable, str(Path(__file__).with_name("test57.py")), "--out", str(t)])
    return r.returncode


if __name__ == "__main__":
    raise SystemExit(main())
