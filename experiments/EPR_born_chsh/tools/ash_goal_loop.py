#!/usr/bin/env python3
"""Automated AgoraSwarmHermes (ASH) Goal-Loop Verifier & Coach Driver.

Integrates local deterministic verification oracles with AgoraSwarmHermes
(AMCP over GCS, Elenchus gate, EGM dry-run, coach routing, GitHub PR status)
without ever violating H-TIER (no self-promotion, no auto-merge) or H-GCP
(no automatic `agora:t4` labeling or T4 GPU invocation).

Zero external dependencies (Python 3 stdlib only).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


def run_cmd(cmd: List[str], cwd: Optional[Path] = None, env: Optional[Dict[str, str]] = None,
            timeout: int = 120) -> Tuple[int, str, str]:
    """Run a subprocess safely with explicit timeout and return (rc, stdout, stderr)."""
    proc = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd else None,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=timeout,
    )
    return proc.returncode, proc.stdout, proc.stderr


def parse_amcp_inbox_lines(raw_stdout: str, target_keywords: List[str]) -> Dict[str, Any]:
    """Parse JSONL lines emitted by `agora-share-remote inbox` and filter relevant feedback."""
    events: List[Dict[str, Any]] = []
    matched_verdicts: List[Dict[str, Any]] = []
    matched_peer_events: List[Dict[str, Any]] = []

    for line in raw_stdout.splitlines():
        line = line.strip()
        if not line.startswith("{"):
            continue
        try:
            obj = json.loads(line)
        except json.JSONDecodeError:
            continue
        events.append(obj)
        summary = str(obj.get("summary", "")).lower()
        sender = str(obj.get("from", "")).lower()
        kind = str(obj.get("kind", "")).lower()
        hits = any(kw.lower() in summary for kw in target_keywords)
        if hits:
            if kind == "review_verdict" or ("claude" in sender or "hermes" in sender):
                matched_verdicts.append(obj)
            else:
                matched_peer_events.append(obj)

    return {
        "total_events_seen": len(events),
        "verdict_or_coach_count": len(matched_verdicts),
        "verdicts_and_coaching": matched_verdicts[-5:],
        "own_or_peer_events_count": len(matched_peer_events),
    }


def compute_receipt_sha256(payload: Dict[str, Any]) -> str:
    """Deterministic SHA-256 over canonicalized JSON payload (excluding receipt_sha256)."""
    clean = {k: v for k, v in payload.items() if k != "receipt_sha256"}
    blob = json.dumps(clean, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def run_self_test() -> Tuple[bool, List[str]]:
    """Verify AMCP parser, coach-feedback detection, and deterministic receipt hashing."""
    failures: List[str] = []
    sample_jsonl = "\n".join([
        json.dumps({"id": "amcp-1", "from": "agy-frustratedmatter", "kind": "review_request",
                    "summary": "PR #14 BornDFTBridge awaiting review"}),
        json.dumps({"id": "amcp-2", "from": "claude-code-t4", "kind": "review_verdict",
                    "summary": "PR #14 BornDFTBridge VERIFY accept_with_notes"}),
        json.dumps({"id": "amcp-3", "from": "other-agent", "kind": "result",
                    "summary": "unrelated repo task"}),
    ])
    parsed = parse_amcp_inbox_lines(sample_jsonl, ["PR #14", "BornDFTBridge", "BornCHSH"])
    if parsed["total_events_seen"] != 3:
        failures.append(f"expected 3 events, got {parsed['total_events_seen']}")
    if parsed["verdict_or_coach_count"] != 1:
        failures.append(f"expected 1 verdict/coach event, got {parsed['verdict_or_coach_count']}")
    if parsed["verdicts_and_coaching"][0]["id"] != "amcp-2":
        failures.append("failed to extract amcp-2 verdict")

    h1 = compute_receipt_sha256({"a": 1, "b": 2})
    h2 = compute_receipt_sha256({"b": 2, "a": 1, "receipt_sha256": "ignored"})
    if h1 != h2 or len(h1) != 64:
        failures.append("receipt SHA-256 non-deterministic")

    return len(failures) == 0, failures


def main() -> int:
    parser = argparse.ArgumentParser(description="ASH Goal-Loop Verifier & Coach Driver")
    parser.add_argument("--repo", type=Path, default=Path.cwd(),
                        help="Path to SocrateAI-Scientific-FrustratedMatter checkout")
    parser.add_argument("--ash-dir", type=Path,
                        help="Path to AgoraSwarmHermes checkout (enables AMCP + Elenchus + route)")
    parser.add_argument("--arb-target-dir", type=Path,
                        help="Optional CARGO_TARGET_DIR for arb_checker tests")
    parser.add_argument("--out-json", type=Path, help="Optional path to write JSON receipt")
    parser.add_argument("--self-test", action="store_true", help="Run built-in unit self-tests")
    args = parser.parse_args()

    if args.self_test:
        ok, failures = run_self_test()
        print(json.dumps({"self_test": "PASS" if ok else "FAIL", "failures": failures}, indent=2))
        return 0 if ok else 1

    repo = args.repo.resolve()
    checks: Dict[str, Any] = {}
    all_local_ok = True

    # 1. Lean 4 Corpus Hygiene Gate (comment-stripped strict)
    gate_script = repo / "experiments" / "EPR_born_chsh" / "tools" / "lean_corpus_gate.py"
    lean_dir = repo / "experiments" / "EPR_born_chsh" / "lean"
    rc, out, err = run_cmd([sys.executable, str(gate_script), "--strict", str(lean_dir)], cwd=repo)
    try:
        gate_json = json.loads(out)
    except json.JSONDecodeError:
        gate_json = {"raw_stdout": out[:400], "stderr": err[:400]}
    checks["lean_corpus_gate"] = {
        "exit_code": rc,
        "clean_files": gate_json.get("clean_files"),
        "clean_theorems": gate_json.get("clean_theorems"),
        "quarantine_files": gate_json.get("quarantine_files"),
        "gate_status": gate_json.get("gate_status"),
    }
    if rc != 0:
        all_local_ok = False

    # 2. Optional 256-bit Arb Tier [B] checker tests
    arb_dir = repo / "experiments" / "EPR_born_chsh" / "arb_checker"
    if args.arb_target_dir and arb_dir.is_dir():
        env = os.environ.copy()
        env["CARGO_TARGET_DIR"] = str(args.arb_target_dir)
        rc, out, err = run_cmd(["cargo", "test", "--release"], cwd=arb_dir, env=env, timeout=180)
        summary_line = next((ln for ln in out.splitlines() if "test result:" in ln), "")
        checks["arb_checker_tests"] = {"exit_code": rc, "summary": summary_line}
        if rc != 0:
            all_local_ok = False

    # 3. AgoraSwarmHermes Verifier & Coach Integration (AMCP inbox + Elenchus + route)
    if args.ash_dir and args.ash_dir.is_dir():
        ash = args.ash_dir.resolve()
        agora_ctl = ash / ".venv" / "bin" / "agora-ctl"
        share_remote = ash / "bin" / "agora-share-remote"

        if agora_ctl.is_file():
            rc_r, out_r, _ = run_cmd(
                [str(agora_ctl), "route",
                 "Verify Born-CHSH Lean 4 modules (BornCHSH, BornDFTBridge, BornCHSH_Phi, BornCyclesP4) and Arb checker",
                 "--risk", "medium"],
                cwd=ash,
            )
            try:
                checks["ash_coach_route"] = json.loads(out_r)
            except json.JSONDecodeError:
                checks["ash_coach_route"] = {"exit_code": rc_r}

        key_file = Path.home() / ".agora" / "share.key"
        if share_remote.is_file() and key_file.is_file():
            env = os.environ.copy()
            env["AGORA_SHARE_TRANSPORT"] = "gcs"
            env["AGORA_SHARE_KEY_FILE"] = str(key_file)
            rc_i, out_i, err_i = run_cmd([str(share_remote), "inbox"], cwd=ash, env=env, timeout=60)
            if rc_i == 0:
                checks["amcp_feedback"] = parse_amcp_inbox_lines(
                    out_i,
                    [
                        "BornCHSH",
                        "BornDFTBridge",
                        "BornCyclesP4",
                        "FrustratedMatter PR #12",
                        "FrustratedMatter PR #14",
                        "FrustratedMatter PR #16",
                        "rusty-SUNDIALS PR #137",
                        "epr-born",
                    ],
                )
            else:
                checks["amcp_feedback"] = {"exit_code": rc_i, "error": err_i[:300]}

    receipt: Dict[str, Any] = {
        "schema": "socrateai.ash_goal_loop_receipt/1.0",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "repo": str(repo),
        "local_oracles_ok": all_local_ok,
        "human_gates_preserved": ["H-TIER", "H-GCP", "H-EXT", "H-PUB"],
        "next_action": (
            "INCORPORATE_ASH_FEEDBACK"
            if checks.get("amcp_feedback", {}).get("verdict_or_coach_count", 0) > 0
            else "AWAITING_CROSS_MODEL_V2_VERDICT"
        ),
        "checks": checks,
    }
    receipt["receipt_sha256"] = compute_receipt_sha256(receipt)

    payload = json.dumps(receipt, indent=2)
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(payload + "\n", encoding="utf-8")
    else:
        print(payload)

    return 0 if all_local_ok else 1


if __name__ == "__main__":
    sys.exit(main())
