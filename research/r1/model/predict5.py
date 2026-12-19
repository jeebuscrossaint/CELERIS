"""Round-5 pre-registered predictions (written 2026-12-18, registered 2026-12-19, BEFORE any round-5 library exists).

Why: mock review #5 (memory/r1-referee-review-5.md) found (1) round 4 (#65, 5/6) never tested the failure
mode it was built for: none of its six PB libraries had an atom with linear-phase-fit RMS > 0.45 rad, so its
P2/P4 were vacuous; the post-hoc split of the 12 held-out PB libraries (model/heldout_r4.txt: linear-phase
0.21 fs 7/8, resonant 0.95 fs 1/4) has no confirmatory test; (2) the held-out ratio model/RCWA falls with
the period (model/period_bias.txt: -0.12 per +100 nm, p 0.004). Round 5 measures eight PB libraries with the
estimator UNCHANGED (predict3.pb_free, model scripts unchanged since r1-prereg-v1): four chosen to be
resonance-prone from the development pattern, and a two-material period ladder at P 220 / 280 nm.

Tests (CELERIS libraries via sweep.py config round5, M 6, 13 band points, 0.30 amplitude threshold):
  Q1 span: per library, pass if model/RCWA span in [0.90, 1.10] (as #62-#65). No aggregate rule.
  Q2 mechanism: over the libraries that contain an atom (amp >= 0.30) with phase-fit RMS > 0.45 rad, pass
     if model / span_rms_cut_fs (atoms with fit RMS <= 0.45 rad) is in [0.90, 1.10]; SUCCESS if >= 75 % pass;
     INCONCLUSIVE if fewer than 3 libraries qualify.
  Q3 period direction: model/RCWA at P 220 > at P 280, for TiO2 (R5-5 vs R5-6) and for Si3N4 (R5-7 vs
     R5-8); SUCCESS only if both hold. (Direction only: no slope is fitted or applied to the model.)
  Q4 resonance rule (library level, from material/substrate/period, fixed on the development + earlier
     held-out libraries before registration; DEVIATIONS 2026-12-18): TiO2 PB on SiO2 at P 300 with
     H >= 0.6 um and GaN PB on SiO2 at P 300 contain an atom with fit RMS > 0.45 rad; Si3N4 PB never does.
     On the existing libraries the rule fits TiO2 7/8 (exception R3-5, H 0.9, largest fit RMS 0.40 rad),
     GaN/SiO2 1/1 (R3-3), Si3N4 8/8 (6 development + R2-7 + R4-4).
     Predicted: R5-1..R5-4 resonant, R5-7/R5-8 not; R5-5/R5-6 not scored. SUCCESS if 6/6 agree.

    python research/r1/model/predict5.py > research/r1/model/predict5.txt
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import analyze as A  # noqa: E402
from predict3 import pb_free  # noqa: E402

# Bloch modes for periods the registered cache lacks (round4_modes.py / round5_modes.py: run_modes.job
# unchanged, separate files). Merged without overwriting: every registered-cache entry keeps its value.
for _f in ("neff_cache_round4_M6.json", "neff_cache_round5_M6.json"):
    for _k, _v in json.loads((HERE / _f).read_text()).items():
        A.cache.setdefault(_k, _v)

WIN = (0.90, 1.10)
LIBS = [  # id, material, substrate, H (um), P (um), w (um), M, Q4 prediction (True resonant / False / None)
    ("R5-1", "tio2", "sio2", 1.3, 0.30, 0.06, 6, True),
    ("R5-2", "tio2", "sio2", 1.4, 0.30, 0.06, 6, True),
    ("R5-3", "gan", "sio2", 1.0, 0.30, 0.06, 6, True),
    ("R5-4", "gan", "sio2", 1.2, 0.30, 0.06, 6, True),
    ("R5-5", "tio2", "sio2", 1.0, 0.22, 0.06, 6, None),
    ("R5-6", "tio2", "sio2", 1.0, 0.28, 0.06, 6, None),
    ("R5-7", "si3n4", "sio2", 1.3, 0.22, 0.06, 6, False),
    ("R5-8", "si3n4", "sio2", 1.3, 0.28, 0.06, 6, False),
]


def main():
    print("ROUND 5 (pre-registered 2026-12-19): PB resonance-prone libraries + period ladder. Q1/Q2 pass: "
          "model/RCWA in [0.90, 1.10]")
    print(f"{'id':5s} {'material/sub':12s} {'H':>4s} {'P':>4s} {'w':>3s} {'M':>3s} {'n_free':>6s} {'span':>6s} "
          f"{'RCWA range':>13s} {'Q4':>9s}")
    for i, mat, sub, H, P, w, M, q4 in LIBS:
        t = [x[2] for x in pb_free(mat, P, H)]
        sp = max(t) - min(t)
        q = {True: "resonant", False: "linear", None: "-"}[q4]
        print(f"{i:5s} {mat + '/' + sub:12s} {H:4.2f} {P*1000:4.0f} {w*1000:3.0f} {M:3d} {len(t):6d} {sp:6.2f} "
              f"{sp/WIN[1]:6.2f}-{sp/WIN[0]:<6.2f} {q:>9s}")
    print("Q3 pairs (model/RCWA at P220 > at P280): R5-5 > R5-6 (TiO2), R5-7 > R5-8 (Si3N4)")


if __name__ == "__main__":
    main()
