"""Headline statistics (stats_r1.py, unchanged) on the 13-band-point builds (DEVIATIONS 2026-12-07 rule).

Runs stats_r1.py with analyze.OUT pointed at a temporary view where full, full-M10, control, pw and shapes
are the *-B13 directories. Written 2026-12-08 after night 2b.

    python research/r1/model/stats_b13.py > research/r1/model/stats_b13.txt
"""
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402

with tempfile.TemporaryDirectory() as t:
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    exec(compile((HERE / "stats_r1.py").read_text(), "stats_r1.py", "exec"), {"__name__": "__main__"})
