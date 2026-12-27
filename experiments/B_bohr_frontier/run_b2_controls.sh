#!/bin/sh
# Track B, controls of the Rouché checker (version 2). Each line says what must happen. Written with AI assistance.
cd "$(dirname "$0")" || exit 1
PY=${PY:-python3}; C=out/coeffs_1e5.txt; P=out/ref_1e5_best_phases.txt; ok=0
$PY -I rouche_check.py $C $P 100000 1.9414 0 0.015 512 > out/b2c_good.txt 2>&1; [ $? -eq 0 ] && echo "PASS good disc certified" || { echo "FAIL good disc"; ok=1; }
$PY -I rouche_check.py $C $P 100000 1.9414 0 0.015 8 > out/b2c_m8.txt 2>&1; [ $? -eq 1 ] && echo "PASS planted: 8 samples are refused (arc term active)" || { echo "FAIL planted M = 8"; ok=1; }
$PY -I rouche_check.py $C $P 100000 1.9414 0 0.03 96 shift > out/b2c_shift.txt 2>&1; [ $? -eq 3 ] && echo "PASS shifted disc has winding number 0" || { echo "FAIL shift"; ok=1; }
$PY -I rouche_check.py $C $P 100000 1.9414 0 0.03 96 notail > out/b2c_notail.txt 2>&1; [ $? -eq 1 ] && echo "PASS mutant without tail refused" || { echo "FAIL notail"; ok=1; }
exit $ok
