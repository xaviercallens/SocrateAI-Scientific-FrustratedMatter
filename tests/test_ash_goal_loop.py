"""Unit tests for the AgoraSwarmHermes Goal-Loop verifier/coach driver."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "experiments"
    / "EPR_born_chsh"
    / "tools"
    / "ash_goal_loop.py"
)
SPEC = importlib.util.spec_from_file_location("ash_goal_loop", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
driver = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(driver)


def test_builtin_self_test_passes() -> None:
    ok, failures = driver.run_self_test()
    assert ok, f"ash_goal_loop self-test failed: {failures}"


def test_amcp_parser_filters_unrelated_dsw_events() -> None:
    lines = "\n".join(
        [
            json.dumps(
                {
                    "id": "amcp-dsw-12",
                    "from": "claude-code-xavkal-svr2",
                    "kind": "result",
                    "summary": "DSW PR #12 unrelated task",
                }
            ),
            json.dumps(
                {
                    "id": "amcp-born-14",
                    "from": "claude-code-t4",
                    "kind": "review_verdict",
                    "summary": "FrustratedMatter PR #14 BornDFTBridge VERIFY accept_with_notes",
                }
            ),
        ]
    )
    parsed = driver.parse_amcp_inbox_lines(
        lines, ["BornCHSH", "BornDFTBridge", "FrustratedMatter PR #14"]
    )
    assert parsed["total_events_seen"] == 2
    assert parsed["verdict_or_coach_count"] == 1
    assert parsed["verdicts_and_coaching"][0]["id"] == "amcp-born-14"


def test_receipt_sha256_is_canonical_and_ignores_self_key() -> None:
    h1 = driver.compute_receipt_sha256({"z": 1, "a": [2, 3]})
    h2 = driver.compute_receipt_sha256({"a": [2, 3], "z": 1, "receipt_sha256": "deadbeef"})
    assert h1 == h2
    assert len(h1) == 64
