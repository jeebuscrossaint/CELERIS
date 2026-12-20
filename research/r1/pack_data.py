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
    extra = [ROOT / "DEVIATIONS.md", HERE / "RESULTS_MANIFEST.json", ROOT / "memory" / "r1-g3-freeze.md"]
    readme = f"""CELERIS R1 data archive: single-etch metasurface delay span and the Bloch-mode model.

CELERIS commit: {head}{' (working tree had uncommitted changes in research/r1 or src)' if dirty else ''}
Packed: {dt.datetime.now().isoformat(timespec='seconds')}
Source: https://github.com/jeebuscrossaint/CELERIS (Apache-2.0)

RESULTS_MANIFEST.json lists every data file with its sha256 and the settings that define
it. DEVIATIONS.md lists every change made after each pre-registration; research/r1/model/ holds
the pre-registered scripts.

Pre-registrations (GitHub issue, git tag): #57 r1-prereg-v1, #62 r1-prereg-v2, #63 r1-prereg-v3,
#65 r1-prereg-v4, #66 r1-prereg-v5. Each registered file's sha256 is in its issue; the scored
verdicts are posted as issue comments and collected in out/tables/table1_registered.md. memory/r1-g3-freeze.md maps every quoted number to
the file that produces it.

Environment used: Linux x86-64, 22-thread Intel Core Ultra 9 185H; Python 3.14.10; numpy 2.5.4;
CELERIS Python module built with -DCELERIS_USE_MKL=ON against pip mkl-devel 2026.2.2
(engine sha256 prefix in each out/STATUS-<batch> file, 266ad930 for nights 3-5). The MKL build
needs:  export LD_LIBRARY_PATH=$VENV/lib  (pip MKL has no RPATH). The default Eigen build was
not compared on these data (an MKL-vs-Eigen check on single atoms agreed to <= 3e-9 fs).

Regenerate the data (order matters; each batch resumes, existing JSON is skipped):
  research/r1/overnight.sh night1 | night2a | night2b | night3 | night4 | night5 | night6 | night8 | night9
then  bash research/r1/mcheck2.sh  (PB Fourier-order check at M = 10, about 10 h). Night 7 was an
ad hoc rerun of the oblique-incidence step (out/STATUS-night7). About 30 h wall time for the nine
batches on the machine above; per-batch times in out/STATUS-<batch>.
Tables and figures (seconds): python research/r1/tables.py; python research/r1/figures.py.
Then the model outputs (seconds to minutes each, numpy only):
  python research/r1/model/<script>.py > research/r1/model/<script>.txt
  python research/r1/model/run_b13.py <script>.py > research/r1/model/<script>_b13.txt
(run_b13.py re-points a 7-point script at the 13-point libraries; which .txt each quoted number
comes from is listed in memory/r1-g3-freeze.md). The pre-registered model/analyze.py holds an
absolute path (OUT = /home/amarnath/Projects/CELERIS/research/r1/out); it is registered and may not
be edited. tables.py, figures.py and the *_b13/stats/baseline scripts re-point it (A.OUT = ...);
the others (g1_baselines, predict2-5, robust_span, fp_model, pb_delay_def, per_atom_all,
plateau) read the absolute path: run from a checkout at that path or symlink it.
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
