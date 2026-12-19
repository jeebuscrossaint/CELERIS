#!/usr/bin/env bash
# R1 overnight compute (sprint, from 2026-12-05). Start it ONLY when the author says go.
#
#   research/r1/overnight.sh night1   # G2: #57 tests + power-efficiency rerun   (done 12-06)
#   research/r1/overnight.sh night2a  # round-2 tests (#62) + test libraries at 13 band points (~3.5 h)
#   research/r1/overnight.sh night2b  # the 42 published libraries at 13 band points (~6 h)
#   research/r1/overnight.sh night3   # D_S (2 um grid) on the 13-point libraries + LPA cut   (done 12-14)
#   research/r1/overnight.sh night4   # after G3 (mock review #2 items 5, 6): oracle picker / coverage /
#                                     # 2nd focal length (~0.5-1 h) + full-wave 1D lens vs LPA (~1 h)
#   research/r1/overnight.sh night5   # mock review #3: round 3 (#prereg-v3: spans, a-priori PB D_S,
#                                     # resonance rule), PB D_S at f/2 on the 22 dev PB libraries,
#                                     # PB rotation + oblique-incidence checks (~5-6 h)
#   research/r1/overnight.sh night6   # after night 5: oracle coverage on all 32 prop libraries (~2 h);
#                                     # audit reruns of r19_external.py and mconv.py (diff vs committed .txt)
#   research/r1/overnight.sh night8   # mock review #4: round 4 (#prereg-v4: PB spans off the dev periods,
#                                     # ~1 h) + oblique incidence on PB TiO2, PB Si3N4, prop Si3N4 (~2 h)
#   research/r1/overnight.sh night9   # mock review #5: round 5 (#prereg-v5: PB resonance-prone + period ladder,
#                                     # 8 libraries, ~5 h) -> score -> tables/figures -> manifest
#
# Each step runs even if an earlier one fails; research/r1/out/STATUS-<batch> records
# start/end/exit of every step. Results resume on rerun (existing JSON is skipped).
# Times are estimates from the 2026-11-22 run divided by the MKL speedup (2.1-2.6x).
set -u
cd /home/amarnath/Projects/CELERIS || exit 1
export LD_LIBRARY_PATH=$HOME/.venvs/celeris/lib  # pip MKL (until R1.8 adds an RPATH)
P=$HOME/.venvs/celeris/bin/python
B=${1:-}
case "$B" in night1|night2a|night2b|night3|night4|night5|night6|night8|night9) ;; *) echo "usage: $0 night1|night2a|night2b|night3|night4|night5|night6|night8|night9" >&2; exit 2 ;; esac
ST=research/r1/out/STATUS-$B
LOG=research/r1/out/logs-$B
mkdir -p "$LOG"
echo "START $(date '+%F %T')  HEAD $(git rev-parse --short HEAD)  dirty=$(git status --porcelain | wc -l)" > "$ST"
SO=$("$P" -c "import celeris,glob,os;print(glob.glob(os.path.dirname(celeris.__file__)+'/_celeris*.so')[0])")
echo "ENGINE $(basename "$SO") sha256 $(sha256sum "$SO" | cut -c1-16) installed $(date -r "$SO" '+%F %T')" >> "$ST"

step() {  # step <name> <args...>
  local name=$1; shift
  echo "  $name: begin $(date '+%T')" >> "$ST"
  "$P" -u "$@" > "$LOG/$name.log" 2>&1
  local rc=$?
  echo "  $name: end   $(date '+%T')  exit=$rc" >> "$ST"
}

RERUN=research/r1/out/rerun-2026-12  # fresh copies with power efficiency; never overwrite out/full

if [ "$B" = night1 ]; then
  # Pre-registered tests first (gate G2), then their D_S.
  step sweep-pw          research/r1/sweep.py run --config pw                       # ~40 min
  step sweep-shapes      research/r1/sweep.py run --config shapes                   # ~60 min
  step score57           research/r1/model/test57.py
  step cov-pw            research/r1/coverage.py run --config pw                    # ~40 min
  step cov-shapes        research/r1/coverage.py run --config shapes                # ~30 min
  # Rerun of the published libraries to store per-band power (|t|^2, |a_x|^2). Same
  # settings; spans must reproduce out/full and out/full-M10 (checked by `compare`).
  step rerun-full        research/r1/sweep.py run --config full --out "$RERUN"      # ~2 h
  step rerun-fullM10     research/r1/sweep.py run --config full --M 10 --only "^prop-tio2" --out "$RERUN"  # ~1 h
  # R1.6 local-periodic-approximation check (1D supercells; needs PR #61), M convergence.
  step lpa-M12           research/r1/lpa_check.py --M 12 --json research/r1/out/lpa-M12.json   # ~1 min
  step lpa-M16           research/r1/lpa_check.py --M 16 --json research/r1/out/lpa-M16.json   # ~3 min
fi

if [ "$B" = night2a ]; then
  # Part A (~3.5 h): round-2 pre-registered tests (#62) + the test libraries at 13 band points.
  step round2-m10        research/r1/sweep.py run --config round2m10 --n-band 13   # ~50 min (#62)
  step round2-m6         research/r1/sweep.py run --config round2m6 --n-band 13    # ~30 min (#62)
  step score-round2      research/r1/model/test_round2.py
  step pw-B13            research/r1/sweep.py run --config pw --n-band 13          # ~70 min
  step shapes-B13        research/r1/sweep.py run --config shapes --n-band 13      # ~30 min
  step control-B13       research/r1/sweep.py run --config control --n-band 13     # ~30 min
fi

if [ "$B" = night2b ]; then
  # Part B (~6 h): the published libraries at 13 band points.
  step fullM10-B13       research/r1/sweep.py run --config full --M 10 --only "^prop-tio2" --n-band 13  # ~2 h
  step full-B13          research/r1/sweep.py run --config full --n-band 13        # ~4 h
fi

if [ "$B" = night3 ]; then
  # Strehl-limited aperture on the converged (13-point) libraries, 2 um grid.
  step cov-pw-B13        research/r1/coverage.py run --config pw --n-band 13
  step cov-shapes-B13    research/r1/coverage.py run --config shapes --n-band 13
  step cov-round2m10-B13 research/r1/coverage.py run --config round2m10 --n-band 13
  step cov-round2m6-B13  research/r1/coverage.py run --config round2m6 --n-band 13
  step cov-control-B13   research/r1/coverage.py run --config control --n-band 13
  step cov-fullM10-B13   research/r1/coverage.py run --config full --M 10 --only "^prop-tio2" --n-band 13
  step cov-full-B13      research/r1/coverage.py run --config full --n-band 13
  # LPA check with the 0.45 rad linear-phase cut reported
  step lpa-M12-cut       research/r1/lpa_check.py --M 12 --json research/r1/out/lpa-M12-cut.json  # ~1 min
fi
if [ "$B" = night9 ]; then
  # Round 5 (pre-registered: model/predict5.txt, tag r1-prereg-v5). Never edit predict5.*.
  step round5            research/r1/sweep.py run --config round5 --n-band 13      # ~5 h
  step score-round5      research/r1/model/test_round5.py
  step tables            research/r1/tables.py   # figures + manifest run for every batch below
fi

if [ "$B" = night8 ]; then
  # Round 4 (pre-registered: model/predict4.txt, tag r1-prereg-v4). Never edit predict4.*.
  step round4            research/r1/sweep.py run --config round4 --n-band 13      # ~1 h
  step score-round4      research/r1/model/test_round4.py
  # Exploratory (mock review #4 M5): oblique incidence on the other H 1.0 libraries.
  MKL_NUM_THREADS=1 step oblique-extra research/r1/oblique_check.py --libs extra --procs 15 --json research/r1/out/oblique-extra.json  # ~2 h
fi
if [ "$B" = night6 ]; then
  step prop-limit-all    research/r1/prop_limit.py --all-prop --json research/r1/out/prop-limit-all.json   # ~2 h
  step r19-rerun         research/r1/model/r19_external.py   # audit: diff log vs model/r19_external.txt
  step mconv-rerun       research/r1/model/mconv.py          # audit: diff log vs model/mconv.txt
fi
if [ "$B" = night5 ]; then
  # Round 3 (pre-registered: model/predict3.txt, tag r1-prereg-v3). Never edit predict3.*.
  step round3-m6         research/r1/sweep.py run --config round3m6 --n-band 13      # ~45 min
  step round3-m10        research/r1/sweep.py run --config round3m10 --n-band 13     # ~15 min
  step cov-round3m6      research/r1/coverage.py run --config round3m6 --n-band 13   # ~45 min (T2)
  step cov-round3m10     research/r1/coverage.py run --config round3m10 --n-band 13
  step cov-full-f0.5     research/r1/coverage.py run --config full --n-band 13 --focal-scale 0.5 --only "^pb-"   # T4 ~2 h
  step cov-control-f0.5  research/r1/coverage.py run --config control --n-band 13 --focal-scale 0.5 --only "^pb-"
  step cov-round2-f0.5   research/r1/coverage.py run --config round2m6 --n-band 13 --focal-scale 0.5 --only "^pb-"
  step score-round3      research/r1/model/test_round3.py
  # Exploratory physics checks (mock review #3 physics referee), not registered.
  step pb-rotation       research/r1/pb_rotation.py --procs 5 --json research/r1/out/pb-rotation.json   # ~25 min
  MKL_NUM_THREADS=1 step oblique research/r1/oblique_check.py --procs 15 --json research/r1/out/oblique.json  # ~1.5 h
fi
if [ "$B" = night4 ]; then
  # Post-freeze checks (exploratory, DEVIATIONS): is the prop aperture limit the picker or the library?
  step prop-limit        research/r1/prop_limit.py --json research/r1/out/prop-limit.json          # ~0.5-1 h
  # Full-wave 1D cylindrical lens vs the LPA (TiO2 ridges, TE/TM), then the harmonic-count check.
  step lens1d-M8         research/r1/lens1d_check.py --apertures 12 18 24 --M 8 --json research/r1/out/lens1d-M8.json  # ~50 min
  step lens1d-M6         research/r1/lens1d_check.py --apertures 12 --M 6 --json research/r1/out/lens1d-M6.json         # ~5 min
fi
step figures             research/r1/figures.py    # regenerate every figure that has data
step manifest            research/r1/manifest.py   # index every output (sha256 + settings)
echo "DONE $(date '+%F %T')" >> "$ST"
