#!/bin/sh
# Track B, B1: refine the best phases of the N = 1e4 search at larger N (warm start, bisection in a bracket). Written with AI assistance.
cd "$(dirname "$0")/rust" || exit 1
B=./target/release/bohr
taskset -c 4 nice -n 19 $B refine 100000  ../out/opt_1e4_best_phases.txt ../out/ref_1e5 10 1.930 1.970 >  ../out/refine.txt 2>&1
taskset -c 4 nice -n 19 $B refine 1000000 ../out/ref_1e5_best_phases.txt ../out/ref_1e6 9 1.938 1.962 >> ../out/refine.txt 2>&1
taskset -c 4 nice -n 19 $B refine 10000000 ../out/ref_1e6_best_phases.txt ../out/ref_1e7 6 1.944 1.956 >> ../out/refine.txt 2>&1
echo DONE >> ../out/refine.txt
