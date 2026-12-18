"""Round-4 pre-registered predictions (written 2026-12-18, BEFORE any round-4 library exists).

Why: mock review #4 (memory/r1-referee-review-4.md, M1/M2) found that the PB span estimator, the best
subset on the development set (0.28 fs), is weak out of sample (6 held-out PB libraries: RMS ~0.78 fs,
3/6 pass) and that the period lever is validated for propagation phase only: both PB libraries at a
period outside the development set failed low (#63 R3-3 GaN/SiO2 P300 ratio 0.818, R3-4 TiO2 P250
0.805). Development PB periods are tied to material/substrate: TiO2 and Si3N4 at P 300 on SiO2, GaN at
P 250 on Al2O3. Round 4 measures six PB libraries at periods (or, R4-6, a material-substrate pair)
outside that set, with the estimator UNCHANGED (predict3.pb_free: 12 x 12 rectangle grid, analyze.py
free-set rule, tau = (tau_x + tau_y)/2; model scripts unchanged since r1-prereg-v1).

Tests (CELERIS libraries via sweep.py config round4, M 6, 13 band points, 0.30 amplitude threshold):
  P1 span: pass if model/RCWA span in [0.90, 1.10] (as T1 of #62/#63).
  P2 cut span (secondary): pass if model/RCWA span of the atoms with phase-fit RMS <= 0.45 rad
     (sweep.py span_rms_cut_fs at the 0.30 threshold) in [0.90, 1.10].
  P3 direction: the model under-predicts PB spans off the development periods; scored as the number of
     libraries with model/RCWA < 1 (exact two-sided sign test reported; "supported" if >= 5/6).
  P4 mechanism: every library that fails P1 low passes P2 (the shortfall is set by non-linear-phase atoms
     the model has no handle on); scored as agreement over the P1-low fails.
R4-6 (GaN on SiO2 at the GaN development period 250 nm) separates substrate from period for R3-3.

    python research/r1/model/predict4.py > research/r1/model/predict4.txt
"""
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import json  # noqa: E402

import analyze as A  # noqa: E402
from predict3 import pb_free  # noqa: E402

# Bloch modes for the periods the registered cache lacks (round4_modes.py: run_modes.job unchanged, separate
# file). Merged without overwriting: every registered-cache entry keeps its value.
_EXTRA = json.loads((HERE / "neff_cache_round4_M6.json").read_text())
for _k, _v in _EXTRA.items():
    A.cache.setdefault(_k, _v)

WIN = (0.90, 1.10)
LIBS = [  # id, material, substrate, H (um), P (um), w (um), M
    ("R4-1", "tio2", "sio2", 0.8, 0.25, 0.06, 6),
    ("R4-2", "tio2", "sio2", 1.2, 0.25, 0.06, 6),
    ("R4-3", "tio2", "sio2", 1.0, 0.20, 0.06, 6),
    ("R4-4", "si3n4", "sio2", 1.3, 0.25, 0.06, 6),
    ("R4-5", "gan", "al2o3", 1.0, 0.20, 0.06, 6),
    ("R4-6", "gan", "sio2", 1.0, 0.25, 0.06, 6),
]


def main():
    print("ROUND 4 (pre-registered 2026-12-18): PB spans off the development periods. P1/P2 pass: "
          "model/RCWA in [0.90, 1.10]")
    print(f"{'id':5s} {'material/sub':12s} {'H':>4s} {'P':>4s} {'w':>3s} {'M':>3s} {'n_free':>6s} {'span':>6s} "
          f"{'RCWA range':>13s}")
    for i, mat, sub, H, P, w, M in LIBS:
        t = [x[2] for x in pb_free(mat, P, H)]
        sp = max(t) - min(t)
        print(f"{i:5s} {mat + '/' + sub:12s} {H:4.2f} {P*1000:4.0f} {w*1000:3.0f} {M:3d} {len(t):6d} {sp:6.2f} "
              f"{sp/WIN[1]:6.2f}-{sp/WIN[0]:<6.2f}")


if __name__ == "__main__":
    main()
