#!/bin/bash
# Article 3, PREREG A+B, stage X. Sequential, cores 4,5 (the scanner uses two threads). Run from article3/.
Z=zeroscan/target/release/zetascan; O=scans
run() { f=$O/$1.txt; [ -s $f ] && grep -q "^done" $f && return; { echo "== $*"; taskset -c 4,5 nice -n 19 $Z $1 $2 scan $3 $4 0.025 $5 0.02; echo done; } > $f 2>&1; }
run zns 100000 1.55 2.20 360
run cscl 100000 1.55 2.31 500
run cuprite 100000 1.55 2.10 300
run perova 100000 1.55 2.25 300
run perovb 100000 1.55 1.97 300
run perovo 100000 1.55 1.96 300
run wurtzite 450000 1.55 2.15 300
echo ALLDONE
