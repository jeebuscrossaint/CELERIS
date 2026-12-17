#!/usr/bin/env bash
# M-convergence of the worst PB libraries (mock review #3 physics referee, exploratory). Serial:
# the engine already runs one thread per core (MKL 1 thread each, eig.cpp), so parallel runs only oversubscribe.
cd /home/amarnath/Projects/CELERIS || exit 1
export LD_LIBRARY_PATH=$HOME/.venvs/celeris/lib
P=$HOME/.venvs/celeris/bin/python
ST=research/r1/out/STATUS-mcheck2
mkdir -p research/r1/out/logs-mcheck2
echo "START $(date '+%F %T') HEAD $(git rev-parse --short HEAD)" > $ST
for n in pb-tio2-on-sio2-H1.20 pb-gan-on-al2o3-H1.50 pb-tio2-on-sio2-H1.50; do
  echo "  $n begin $(date +%T)" >> $ST
  $P -u research/r1/sweep.py run --config mcheck2 --M 10 --only "${n//./\\.}" > research/r1/out/logs-mcheck2/$n.log 2>&1
  echo "  $n end $(date +%T) exit=$?" >> $ST
done
echo "DONE $(date '+%F %T')" >> $ST
