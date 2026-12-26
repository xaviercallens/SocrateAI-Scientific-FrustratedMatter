#!/bin/sh
# Track H, round 2: r = 0.002 near the frontier. Written with AI assistance.
cd "$(dirname "$0")" || exit 1
B=../B_bohr_frontier/rust/target/release/bohr
for sg in 1.80 1.85 1.88 1.90 1.92; do
  for seed in 1 2 3; do core=$((2 + seed)); BOHR_MAXLEVEL=400 taskset -c $core nice -n 19 $B dens 10000 $sg 2000 5 0.002 $seed > out2/dens_${sg}_seed${seed}.txt 2>&1 & done
  wait
done
echo DONE > out2/GRID_DONE
