#!/bin/sh
# Track B, controls of the strip certificate added after the cross-family review. Written with AI assistance.
# (1) planted negative: a strip that contains the certified zero of B2 must NOT be certified;
# (2) the reviewer's mutant (second child of a split box dropped) must be refused: built in scratch/ from the current source;
# (3) the coverage script must refuse a log whose strip has partial coverage, and an interval with a gap.
cd "$(dirname "$0")" || exit 1
PY=${PY:-python3}; ok=0; mkdir -p scratch
$PY -I g3_prepare.py out/coeffs_1e5.txt 100000 2000 1.920000 1.945000 12 scratch/planted.txt > /dev/null || exit 1
./rust/target/release/bohr g3cert scratch/planted.txt 12 > out/b3c_planted.txt 2>/dev/null; [ $? -ne 0 ] && grep -q "NOT CERTIFIED" out/b3c_planted.txt && echo "PASS planted strip across the zero is refused" || { echo "FAIL planted strip"; ok=1; }
mkdir -p scratch/mut_rust/src && cp rust/Cargo.toml scratch/mut_rust/ && sed 's/stack.push((i1, d1)); i1\[j\] = 2 \* ix\[j\] + 1; stack.push((i1, d1)); }/stack.push((i1, d1)); }/' rust/src/main.rs > scratch/mut_rust/src/main.rs
if cmp -s rust/src/main.rs scratch/mut_rust/src/main.rs; then echo "FAIL mutant not applied"; ok=1; else
  (cd scratch/mut_rust && cargo build --release > /dev/null 2>&1) || { echo "FAIL mutant build"; ok=1; }
  ./scratch/mut_rust/target/release/bohr g3cert scratch/planted.txt 12 > out/b3c_mutant_onechild.txt 2>/dev/null; [ $? -ne 0 ] && grep -q "NOT CERTIFIED" out/b3c_mutant_onechild.txt && echo "PASS one-child mutant is refused (volume not full)" || { echo "FAIL one-child mutant accepted"; ok=1; }
fi
printf 'strip [1.920000, 1.945000] N = 100000 K0 = 2000: leaves 9, covered fraction of the torus 0.000015258789, undecided 0, least lower bound 1.0e-3, slack C+E+T+delta = 0.5 -> CERTIFIED\n' > scratch/fake_log.txt
$PY -I strips_cover.py 1.92 1.945 scratch/fake_log.txt > out/b3c_cover_partial.txt; [ $? -eq 1 ] && echo "PASS coverage script refuses a partially covered strip" || { echo "FAIL partial coverage accepted"; ok=1; }
$PY -I strips_cover.py 1.90 2.30 out/strips_1e5.txt > out/b3c_cover_gap.txt; [ $? -eq 1 ] && echo "PASS coverage script refuses an interval with a gap" || { echo "FAIL gap accepted"; ok=1; }
$PY -I strips_cover.py 1.97625 2.30 out/strips_1e5.txt > out/b3c_cover_good.txt; [ $? -eq 0 ] && echo "PASS coverage of [1.97625, 2.30]" || { echo "FAIL good coverage"; ok=1; }
exit $ok
