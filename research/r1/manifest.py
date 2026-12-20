#!/usr/bin/env python3
"""Write research/r1/RESULTS_MANIFEST.json: every output the R1 paper may quote.

For each file: path, sha256, size, modification time and, for sweep/coverage JSON,
the settings that define it (material, substrate, kind, height, period, M, band
points, fill range). The outputs themselves are gitignored (they go to Zenodo with the
paper); the manifest is committed, so every number in the paper can be traced to a
file and a hash. The git commit each overnight batch ran at is read from
out/STATUS-<batch> (written by overnight.sh) and recorded per batch.

    python research/r1/manifest.py            # write the manifest
    python research/r1/manifest.py --check    # verify current files against it
"""
import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "out"
MANIFEST = HERE / "RESULTS_MANIFEST.json"

# What the paper may quote. Globs relative to research/r1/.
PATTERNS = [
    "out/full/*.json", "out/full-M10/*.json", "out/control/*.json",
    "out/mcheck-M8/*.json", "out/mcheck-M10/*.json",
    "out/pw/*.json", "out/shapes/*.json",
    "out/coverage-full/*.json", "out/coverage-full-M10/*.json", "out/coverage-control/*.json",
    "out/coverage-pw/*.json", "out/coverage-shapes/*.json",
    "out/*-B13/*.json", "out/coverage-*-B13/*.json", "out/figs/*",
    "out/rerun-2026-12/**/*.json",
    "out/lpa-*.json",
    "out/lens1d-*.json",
    "out/prop-limit*.json",
    "out/resonance-flag.json", "out/pb-rotation.json", "out/oblique.json", "out/oblique-extra.json",
    "out/tables/*",
    "out/mcheck2-M10/*.json", "out/coverage-*-B13-f0.5/*.json",
    "out/STATUS*", "out/logs-*/*.log",
    "model/*.txt", "model/*.json",
]
KEYS = ("material", "substrate", "kind", "height_um", "period_um", "M", "n_band", "n_fill",
        "fill_range", "min_feature_um", "min_gap_um", "period_override", "band_um",
        "n_atoms", "n_atoms_kept")


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def settings(p: Path) -> dict:
    if p.suffix != ".json" or p.parent.name == "model":
        return {}
    try:
        d = json.loads(p.read_text())
    except (ValueError, UnicodeDecodeError):
        return {}
    return {k: d[k] for k in KEYS if isinstance(d, dict) and k in d}


def batches() -> dict:
    """overnight batch -> the 'START ... HEAD <sha> dirty=<n>' line of its STATUS file."""
    out = {}
    for s in sorted(OUT.glob("STATUS*")):
        lines = s.read_text().splitlines()
        if lines:
            out[s.name] = dict(start=lines[0], done=next((l for l in lines if l.startswith("DONE")), None),
                               failed_steps=[l.strip() for l in lines if "exit=" in l and not l.rstrip().endswith("exit=0")])
    return out


def collect() -> list:
    files = sorted({p for pat in PATTERNS for p in HERE.glob(pat) if p.is_file()})
    rows = []
    for p in files:
        st = p.stat()
        rows.append(dict(path=str(p.relative_to(ROOT)), sha256=sha256(p), bytes=st.st_size,
                         mtime=dt.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds"),
                         **settings(p)))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="verify files against the manifest")
    a = ap.parse_args()
    if a.check:
        m = json.loads(MANIFEST.read_text())
        bad = 0
        for r in m["files"]:
            p = ROOT / r["path"]
            if not p.exists():
                print("MISSING ", r["path"]); bad += 1
            elif sha256(p) != r["sha256"]:
                print("CHANGED ", r["path"]); bad += 1
        print(f"{len(m['files']) - bad}/{len(m['files'])} files match the manifest")
        return 1 if bad else 0
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                          text=True).stdout.strip()
    rows = collect()
    MANIFEST.write_text(json.dumps(dict(
        written=dt.datetime.now().isoformat(timespec="seconds"), git_head_at_write=head,
        note="Outputs are gitignored and archived on Zenodo with the paper; this file "
             "is the index. Overnight batch commits are in 'batches'.",
        batches=batches(), n_files=len(rows), files=rows), indent=1) + "\n")
    print(f"wrote {MANIFEST.relative_to(ROOT)}: {len(rows)} files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
