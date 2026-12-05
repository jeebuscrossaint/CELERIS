#!/usr/bin/env python3
"""Pack the R1 data archive for Zenodo (the paper's Data Availability Statement).

Builds research/r1/out/celeris-r1-data-<date>.tar.gz containing:
  - every file listed in research/r1/RESULTS_MANIFEST.json (verified against its sha256
    first; the pack refuses to build if any file changed or is missing),
  - the manifest itself, DEVIATIONS.md, and the scripts that produced and analyze the data
    (research/r1/*.py, *.sh, research/r1/model/*),
  - a README stating the CELERIS commit and how to regenerate everything.

It only builds the archive locally. Uploading it to Zenodo is the author's step.

    python research/r1/pack_data.py
"""
import datetime as dt
import hashlib
import io
import json
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    man = json.loads((HERE / "RESULTS_MANIFEST.json").read_text())
    bad = [r["path"] for r in man["files"]
           if not (ROOT / r["path"]).exists() or sha256(ROOT / r["path"]) != r["sha256"]]
    if bad:
        print("refusing to pack: files missing or changed since the manifest was written:")
        print("\n".join("  " + b for b in bad[:20]))
        print("rerun research/r1/manifest.py if the change is intended")
        return 1
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                          text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", "research/r1", "src"],
                           cwd=ROOT, capture_output=True, text=True).stdout.strip()
    code = sorted(set(HERE.glob("*.py")) | set(HERE.glob("*.sh")) | set(HERE.glob("*.md"))
                  | set((HERE / "model").glob("*")))
    extra = [ROOT / "DEVIATIONS.md", HERE / "RESULTS_MANIFEST.json"]
    readme = f"""CELERIS R1 data archive: single-etch metasurface delay span and the Bloch-mode model.

CELERIS commit: {head}{' (working tree had uncommitted changes in research/r1 or src)' if dirty else ''}
Packed: {dt.datetime.now().isoformat(timespec='seconds')}
Source: https://github.com/jeebuscrossaint/CELERIS (Apache-2.0)

RESULTS_MANIFEST.json lists every data file with its sha256 and the settings that define
it. DEVIATIONS.md lists every change made after the pre-registration (GitHub issue #57);
research/r1/model/ holds the pre-registered scripts (git tag r1-prereg-v1).

Regenerate: build CELERIS with the Python bindings, then run research/r1/overnight.sh
night1 and night2 (or the individual sweep.py / coverage.py / lpa_check.py commands in it).
"""
    out = HERE / "out" / f"celeris-r1-data-{dt.date.today().isoformat()}.tar.gz"
    with tarfile.open(out, "w:gz") as tar:
        for r in man["files"]:
            tar.add(ROOT / r["path"], arcname=r["path"])
        for p in code + extra:
            if p.is_file():
                tar.add(p, arcname=str(p.relative_to(ROOT)))
        info = tarfile.TarInfo("README.txt")
        data = readme.encode()
        info.size = len(data)
        tar.addfile(info, io.BytesIO(data))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size / 1e6:.1f} MB, "
          f"{len(man['files'])} data files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
