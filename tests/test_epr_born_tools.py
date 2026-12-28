"""Unit tests for the Phase 5 comment-stripped Lean 4 corpus hygiene gate."""

from __future__ import annotations

import importlib.util
from pathlib import Path

MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "experiments"
    / "EPR_born_chsh"
    / "tools"
    / "lean_corpus_gate.py"
)
SPEC = importlib.util.spec_from_file_location("lean_corpus_gate", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
gate = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(gate)


def test_builtin_self_test_passes() -> None:
    ok, failures = gate.run_self_test()
    assert ok, f"lean_corpus_gate self-test failed: {failures}"


def test_strip_lean_comments_handles_nested_and_strings() -> None:
    src = (
        '/- outer /- sorry admit -/ still comment axiom foo : False -/\n'
        '-- line comment with native_decide and sorry\n'
        'def msg : String := "not a comment: -- sorry"\n'
        'theorem clean_one : True := trivial\n'
    )
    stripped = gate.strip_lean_comments(src)
    assert "sorry" not in stripped
    assert "admit" not in stripped
    assert "native_decide" not in stripped
    assert gate.AXIOM_RE.search(stripped) is None
    assert len(gate.THM_RE.findall(stripped)) == 1


def test_audit_lean_file_clean_and_quarantine(tmp_path: Path) -> None:
    clean_file = tmp_path / "Clean.lean"
    clean_file.write_text("/-! No sorry here. -/\ntheorem ok : True := trivial\n", encoding="utf-8")
    rec_clean = gate.audit_lean_file(clean_file)
    assert rec_clean["status"] == "CLEAN"
    assert rec_clean["theorems"] == 1
    assert rec_clean["counts"] == {"sorry": 0, "admit": 0, "native_decide": 0, "axiom": 0}

    dirty_file = tmp_path / "Dirty.lean"
    dirty_file.write_text("theorem bad : False := by sorry\n", encoding="utf-8")
    rec_dirty = gate.audit_lean_file(dirty_file)
    assert rec_dirty["status"] == "QUARANTINE"
    assert rec_dirty["counts"]["sorry"] == 1
