#!/bin/bash
# P2 it12: planted controls (must NOT certify) + strain Hessian + cluster constant. One process at a time.
set -u
PY=/mnt/data/xdev-cache/venv-arb/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 4000000
run() { timeout "$1" taskset -c 2,3 nice -n 19 "$PY" -I "${@:2}"; echo "[exit $?]"; }
echo "== control 1: narrow-part sign flip (Phi_n -> -Phi_n), region B inner"; run 120 cert_bz.py mcc 16 0.15 0.275 0.025 B -1
echo "== control 2: inner ball radius too large (rho = 0.3, float Psi_min < 0)"; run 120 cert_bz.py mcc 16 0.3 0.3 0.025 B
echo "== control 3a: simple cubic, region A (cap 150 s)"; P2_TLIM=150 run 200 cert_bz.py sc 16 0.15 0.275 0.025 A
echo "== control 3b: simple cubic, region B (cap 150 s)"; run 150 cert_bz.py sc 16 0.15 0.275 0.025 B
echo "== strain Hessian, finite-difference check, cluster constants"; run 200 strain_cluster.py
