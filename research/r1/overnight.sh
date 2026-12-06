#!/usr/bin/env bash
# R1 overnight compute (sprint, from 2026-12-05). Start it ONLY when the author says go.
#
#   research/r1/overnight.sh night1   # G2: #57 tests + power-efficiency rerun   (~5-6 h)
#   research/r1/overnight.sh night2   # finer D_S grid coverage reruns          (~5 h)
#
# Each step runs even if an earlier one fails; research/r1/out/STATUS-<batch> records
# start/end/exit of every step. Results resume on rerun (existing JSON is skipped).
# Times are estimates from the 2026-11-22 run divided by the MKL speedup (2.1-2.6x).
set -u
cd /home/amarnath/Projects/CELERIS || exit 1
export LD_LIBRARY_PATH=$HOME/.venvs/celeris/lib  # pip MKL (until R1.8 adds an RPATH)
P=$HOME/.venvs/celeris/bin/python
B=${1:-}
case "$B" in night1|night2) ;; *) echo "usage: $0 night1|night2" >&2; exit 2 ;; esac
ST=research/r1/out/STATUS-$B
LOG=research/r1/out/logs-$B
mkdir -p "$LOG"
echo "START $(date '+%F %T')  HEAD $(git rev-parse --short HEAD)  dirty=$(git status --porcelain | wc -l)" > "$ST"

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

if [ "$B" = night2 ]; then
  # Finer D_S grid (2 um steps). New directories; the coarse-grid results stay.
  step cov-full          research/r1/coverage.py run --config full --out "$RERUN"            # ~3 h
  step cov-fullM10       research/r1/coverage.py run --config full --M 10 --only "^prop-tio2" --out "$RERUN"  # ~1.5 h
  step cov-control       research/r1/coverage.py run --config control --out "$RERUN"         # ~20 min
  # LPA check again with the 0.45 rad linear-phase cut reported (night1 run predates it)
  step lpa-M12-cut       research/r1/lpa_check.py --M 12 --json research/r1/out/lpa-M12-cut.json  # ~1 min
fi
step figures             research/r1/figures.py    # regenerate every figure that has data
step manifest            research/r1/manifest.py   # index every output (sha256 + settings)
echo "DONE $(date '+%F %T')" >> "$ST"
