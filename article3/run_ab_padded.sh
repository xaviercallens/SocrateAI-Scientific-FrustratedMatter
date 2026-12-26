#!/bin/bash
# Article 3, A+B: padded rescan after the verifier found a zero missed on the edge row of the grid (the scanner keeps
# interior minima only). Same scanner, same steps; the grid starts 0.05 lower in sigma, ends 0.05 higher, and 2 higher in t.
# The frozen analysis script filters back to the frozen windows. Run from article3/.
Z=zeroscan/target/release/zetascan; O=scans_padded
run() { f=$O/$1.txt; [ -s $f ] && grep -q "^done" $f && return; { echo "== $*"; taskset -c 4,5 nice -n 19 $Z $1 $2 scan $3 $4 0.025 $5 0.02; echo done; } > $f 2>&1; }
run zns 100000 1.50 2.25 362
run cscl 100000 1.50 2.36 502
run cuprite 100000 1.50 2.15 302
run perova 100000 1.50 2.30 302
run perovb 100000 1.50 2.02 302
run perovo 100000 1.50 2.01 302
run wurtzite 450000 1.50 2.20 302
echo ALLDONE
