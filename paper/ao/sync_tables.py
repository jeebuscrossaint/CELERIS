#!/usr/bin/env python3
"""Paste the generated tables (research/r1/out/tables/*.tex) into the paper's .tex files.

Optica wants one self-contained .tex file (no \\input/\\include), so each table lives in the
manuscript between marker lines and this script replaces the block from the current
tables.py output:

    % >>> generated: table1_registered (research/r1/tables.py; `make tables` refreshes it)
    ...
    % <<< generated: table1_registered

Text outside the markers is never touched. Run: python sync_tables.py [file.tex ...]
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAB = HERE.parents[1] / "research" / "r1" / "out" / "tables"
BLOCK = re.compile(r"(% >>> generated: (\w+)[^\n]*\n)(.*?)(% <<< generated: \2)", re.S)


def sync(path: Path) -> int:
    s = path.read_text()
    n = 0

    def repl(m):
        nonlocal n
        src = TAB / f"{m.group(2)}.tex"
        if not src.exists():
            sys.exit(f"{path.name}: no generated table {src}")
        n += 1
        return m.group(1) + src.read_text() + m.group(4)

    new = BLOCK.sub(repl, s)
    if new != s:
        path.write_text(new)
    print(f"{path.name}: {n} table block(s) synced")
    return n


if __name__ == "__main__":
    files = [Path(a) for a in sys.argv[1:]] or [HERE / "r1-ao.tex", HERE / "r1-supp.tex"]
    for f in files:
        if f.exists():
            sync(f)
