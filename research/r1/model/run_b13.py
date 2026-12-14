"""Run an unchanged R1 analysis script on the 13-band-point builds (DEVIATIONS 2026-12-07 rule).

Generalises stats_b13.py: builds a temporary view where full, full-M10, control, pw and shapes are the
*-B13 directories, points analyze.OUT at it, and runs the script with its own `OUT = ...` line
redirected to the view. The script file itself is not edited. Written 2026-12-14 (G3).

    python research/r1/model/run_b13.py ceiling.py  > research/r1/model/ceiling_b13.txt
    python research/r1/model/run_b13.py per_atom.py > research/r1/model/per_atom_b13.txt
"""
import re
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402

script = HERE / sys.argv[1]
src = script.read_text()
with tempfile.TemporaryDirectory() as t:
    for a in ("full", "full-M10", "control", "pw", "shapes"):
        (Path(t) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(t)
    src, n = re.subn(r"^OUT = .*$", f"OUT = Path({t!r})", src, count=1, flags=re.M)
    if n != 1 and not re.search(r"^import (analyze|g1_baselines)", src, flags=re.M):
        sys.exit(f"{script.name}: no `OUT = ...` line to redirect")
    sys.argv = [str(script)]
    exec(compile(src, script.name, "exec"), {"__name__": "__main__", "__file__": str(script)})
