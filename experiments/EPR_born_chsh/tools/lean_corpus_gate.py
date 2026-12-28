#!/usr/bin/env python3
"""Lean 4 Corpus Hygiene Gate & Manifest Builder (Phase 5 — Track II).

Performs comment-stripped static auditing (nested `/- ... -/` and line `-- ...`
comments removed before regex matching) so docstrings mentioning "no sorry" do
not trigger false positives, while any real `sorry`, `admit`, `native_decide`,
or `axiom` declaration in code quarantines the file (fail-closed).

Zero external dependencies (Python 3 stdlib only).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

SORRY_RE = re.compile(r"\bsorry\b")
ADMIT_RE = re.compile(r"\badmit\b")
NATIVE_DECIDE_RE = re.compile(r"\bnative_decide\b")
AXIOM_RE = re.compile(r"^\s*axiom\b", re.MULTILINE)
THM_RE = re.compile(r"^\s*(?:private\s+|protected\s+)?(?:theorem|lemma)\b", re.MULTILINE)


def strip_lean_comments(src: str) -> str:
    """Remove nested `/- ... -/` block comments and `-- ...` line comments.

    Preserves string literals so `--` or `/-` inside quotes does not corrupt
    scanning, and replaces comment characters with spaces/newlines to keep
    line structure intact.
    """
    out: List[str] = []
    i = 0
    n = len(src)
    block_depth = 0
    in_line_comment = False
    in_string = False

    while i < n:
        ch = src[i]
        nxt = src[i + 1] if i + 1 < n else ""

        if in_line_comment:
            if ch == "\n":
                in_line_comment = False
                out.append("\n")
            else:
                out.append(" ")
            i += 1
            continue

        if block_depth > 0:
            if ch == "/" and nxt == "-":
                block_depth += 1
                out.append("  ")
                i += 2
            elif ch == "-" and nxt == "/":
                block_depth -= 1
                out.append("  ")
                i += 2
            elif ch == "\n":
                out.append("\n")
                i += 1
            else:
                out.append(" ")
                i += 1
            continue

        if in_string:
            if ch == "\\" and i + 1 < n:
                out.append("  ")
                i += 2
            elif ch == '"':
                in_string = False
                out.append('"')
                i += 1
            else:
                out.append(ch if ch == "\n" else " ")
                i += 1
            continue

        if ch == '"':
            in_string = True
            out.append('"')
            i += 1
        elif ch == "/" and nxt == "-":
            block_depth = 1
            out.append("  ")
            i += 2
        elif ch == "-" and nxt == "-":
            in_line_comment = True
            out.append("  ")
            i += 2
        else:
            out.append(ch)
            i += 1

    return "".join(out)


def audit_lean_file(path: Path) -> Dict[str, object]:
    """Audit a single `.lean` file and return structured hygiene metrics."""
    raw_bytes = path.read_bytes()
    sha256 = hashlib.sha256(raw_bytes).hexdigest()
    text = raw_bytes.decode("utf-8", errors="replace")
    stripped = strip_lean_comments(text)

    counts = {
        "sorry": len(SORRY_RE.findall(stripped)),
        "admit": len(ADMIT_RE.findall(stripped)),
        "native_decide": len(NATIVE_DECIDE_RE.findall(stripped)),
        "axiom": len(AXIOM_RE.findall(stripped)),
    }
    theorems = len(THM_RE.findall(stripped))
    clean = all(v == 0 for v in counts.values())

    return {
        "path": str(path),
        "sha256": sha256,
        "bytes": len(raw_bytes),
        "theorems": theorems,
        "counts": counts,
        "status": "CLEAN" if clean else "QUARANTINE",
    }


def discover_lean_files(targets: List[Path]) -> List[Path]:
    """Collect `.lean` files from file or directory targets, skipping build caches."""
    skip_dirs = {".lake", ".git", "target", "build", "__pycache__", ".venv", "node_modules"}
    found: List[Path] = []
    for target in targets:
        if target.is_file() and target.suffix == ".lean":
            found.append(target)
        elif target.is_dir():
            for root, dirs, files in os.walk(target):
                dirs[:] = sorted(d for d in dirs if d not in skip_dirs)
                for fn in sorted(files):
                    if fn.endswith(".lean"):
                        found.append(Path(root) / fn)
    return sorted(set(found))


def run_self_test() -> Tuple[bool, List[str]]:
    """Verify comment stripping and fail-closed detection on positive/negative fixtures."""
    failures: List[str] = []

    clean_fixture = """
/-!
Nested comment test: /- mentions sorry and admit and native_decide -/
and axiom foo : False
-/
-- line comment: sorry admit native_decide axiom
theorem t_clean : True := trivial
"""
    stripped_clean = strip_lean_comments(clean_fixture)
    if SORRY_RE.search(stripped_clean) or ADMIT_RE.search(stripped_clean) or \
       NATIVE_DECIDE_RE.search(stripped_clean) or AXIOM_RE.search(stripped_clean):
        failures.append("clean_fixture produced false positive")
    if len(THM_RE.findall(stripped_clean)) != 1:
        failures.append("clean_fixture theorem count != 1")

    dirty_fixtures = [
        ("sorry", "theorem bad : False := by sorry\n", SORRY_RE),
        ("admit", "theorem bad : False := by admit\n", ADMIT_RE),
        ("native_decide", "theorem bad : 1 = 1 := by native_decide\n", NATIVE_DECIDE_RE),
        ("axiom", "axiom bad_ax : False\n", AXIOM_RE),
    ]
    for label, src, regex in dirty_fixtures:
        if not regex.search(strip_lean_comments(src)):
            failures.append(f"dirty_fixture missed {label}")

    return len(failures) == 0, failures


def main() -> int:
    parser = argparse.ArgumentParser(description="Lean 4 Corpus Hygiene Gate (comment-stripped)")
    parser.add_argument("paths", nargs="*", help="Lean files or directories to audit")
    parser.add_argument("--strict", action="store_true", help="Exit non-zero if any file is QUARANTINE")
    parser.add_argument("--out-json", type=Path, help="Optional path to write JSON manifest")
    parser.add_argument("--self-test", action="store_true", help="Run built-in unit self-tests")
    args = parser.parse_args()

    if args.self_test:
        ok, failures = run_self_test()
        if not ok:
            print(json.dumps({"self_test": "FAIL", "failures": failures}, indent=2))
            return 1
        print(json.dumps({"self_test": "PASS", "checks": 5}, indent=2))
        if not args.paths:
            return 0

    targets = [Path(p).resolve() for p in args.paths]
    files = discover_lean_files(targets)
    if not files:
        print(json.dumps({"error": "no .lean files found", "targets": [str(t) for t in targets]}))
        return 2

    records = [audit_lean_file(f) for f in files]
    clean_files = [r for r in records if r["status"] == "CLEAN"]
    quarantine_files = [r for r in records if r["status"] == "QUARANTINE"]

    summary = {
        "schema": "socrateai.lean_corpus_gate/1.0",
        "files_scanned": len(records),
        "clean_files": len(clean_files),
        "quarantine_files": len(quarantine_files),
        "clean_theorems": sum(int(r["theorems"]) for r in clean_files),
        "total_sorry": sum(int(r["counts"]["sorry"]) for r in records),
        "total_admit": sum(int(r["counts"]["admit"]) for r in records),
        "total_native_decide": sum(int(r["counts"]["native_decide"]) for r in records),
        "total_axiom": sum(int(r["counts"]["axiom"]) for r in records),
        "gate_status": "PASS" if len(quarantine_files) == 0 else "QUARANTINE_DETECTED",
        "records": records,
    }

    payload = json.dumps(summary, indent=2)
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(payload + "\n", encoding="utf-8")
    else:
        print(payload)

    if args.strict and quarantine_files:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
