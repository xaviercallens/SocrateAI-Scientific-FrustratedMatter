#!/usr/bin/env bash
# One-command independent V2 verification harness for experiments/EPR_born_chsh/
# Usage:
#   CARGO_TARGET_DIR=/tmp/arb_v2_target bash experiments/EPR_born_chsh/tools/verify_all.sh
# Optional:
#   LEAN_WORK_DIR=/path/to/pre_cached_lake_dir (if Mathlib cache is pre-populated elsewhere)

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
EXP_DIR="$ROOT_DIR/experiments/EPR_born_chsh"
CPU_PIN="${CPU_PIN:-taskset -c 2,3 nice -n 10}"

echo "=== [1/6] Preregistration SHA-256 verification ==="
(cd "$ROOT_DIR/prereg" && \
  awk '{print $1 "  EPR_CYCLE.md"}' EPR_CYCLE.md.sha256 | sha256sum -c - && \
  sha256sum -c P_BORN_DFT_BRIDGE.md.sha256 P_BORN_PHI_P1_P2.md.sha256 P_BORN_2N_CYCLES_P4.md.sha256 P_BORN_GENERAL_IFF_REPRO.md.sha256 P_BORN_TLM_ASYMMETRIC.md.sha256 P_BORN_RIGIDITY_COMPLEMENTARITY.md.sha256 P_BORN_UNIVERSAL_SYMPLECTIC_LIFT.md.sha256 P_BORN_QUANTUM_PHYSICS_BRIDGE.md.sha256 P_BORN_TILTED_CHSH.md.sha256)

echo "=== [2/6] Comment-stripped Lean 4 corpus hygiene gate (--self-test + --strict) ==="
$CPU_PIN python3 "$EXP_DIR/tools/lean_corpus_gate.py" --self-test --strict "$EXP_DIR/lean/"

echo "=== [3/6] ASH Goal-Loop, pytest suite, and Python cross-validation + 4x4 quantum physics demos ==="
$CPU_PIN pytest -q "$ROOT_DIR/tests/"
$CPU_PIN python3 "$EXP_DIR/tools/ash_goal_loop.py" --self-test
$CPU_PIN python3 "$EXP_DIR/tools/born_tlm_rigidity_check.py"
PYTHONPATH="$EXP_DIR/tools" $CPU_PIN python3 "$EXP_DIR/tools/born_universal_lift_check.py"
$CPU_PIN python3 "$EXP_DIR/tools/born_physics_demo.py"
$CPU_PIN python3 "$EXP_DIR/tools/born_tilted_chsh_demo.py"

echo "=== [4/6] Lean 4.26.0 + Mathlib kernel build (all 16 modular targets) ==="
if [ -n "${LEAN_WORK_DIR:-}" ]; then
  cp "$EXP_DIR/lean/"*.lean "$LEAN_WORK_DIR/"
  cp "$EXP_DIR/lean/lakefile.toml" "$LEAN_WORK_DIR/lakefile.toml"
  cp "$EXP_DIR/lean/lake-manifest.json" "$LEAN_WORK_DIR/lake-manifest.json"
  (cd "$LEAN_WORK_DIR" && $CPU_PIN lake build)
  MUTANT_LEAN_DIR="$LEAN_WORK_DIR"
else
  (cd "$EXP_DIR/lean" && $CPU_PIN lake exe cache get && $CPU_PIN lake build)
  MUTANT_LEAN_DIR="$EXP_DIR/lean"
fi

echo "=== [5/6] Replayable fail-closed Lean 4 mutation suite (12/12 core theorem families) ==="
$CPU_PIN python3 "$EXP_DIR/tools/run_lean_mutants.py" --lean-dir "$MUTANT_LEAN_DIR" --jobs 2

echo "=== [6/6] Veridials 256-bit Arb Tier [B] checker (cargo test + run) ==="
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-/tmp/epr_born_chsh_arb_target}"
(cd "$EXP_DIR/arb_checker" && $CPU_PIN cargo test --release && $CPU_PIN cargo run --release)

echo "=== ALL_INDEPENDENT_V2_REPLAY_CHECKS_PASSED ==="

