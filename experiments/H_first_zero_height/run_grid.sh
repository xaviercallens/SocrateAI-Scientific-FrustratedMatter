#!/bin/sh
# Track H: the frozen grid, three seeds in parallel (one core each), sigma in sequence. Written with AI assistance.
cd "$(dirname "$0")" || exit 1
B=../B_bohr_frontier/rust/target/release/bohr
for seed in 1 2 3; do core=$((2 + seed)); BOHR_MAXLEVEL=40 taskset -c $core nice -n 19 $B dens 10000 2.00 2000 5 -0.02 $seed > out/dens_2.00_seed${seed}.txt 2>&1 & done; wait
for sg in 1.60 1.55 1.65 1.70 1.75 1.80 1.85 1.88 1.90 1.92; do
  for seed in 1 2 3; do core=$((2 + seed)); taskset -c $core nice -n 19 $B dens 10000 $sg 2000 5 -0.02 $seed > out/dens_${sg}_seed${seed}.txt 2>&1 & done
  wait
done
taskset -c 4 nice -n 19 $B dens 30000 1.85 2000 5 -0.02 1 > out/dens_1.85_N3e4_seed1.txt 2>&1 &
taskset -c 5 nice -n 19 $B mc 10000 1.60 2000000 0.1402 7 > out/k2_mc_1.60.txt 2>&1 &
wait; echo DONE > out/GRID_DONE
