"""Lean 4.36.0 certificate verification tests for W46-EIKONAL-BRIDGE."""
from __future__ import annotations

import sys
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import lean_verify as LEAN  # noqa: E402


def test_lean_status_clean_and_all_mutations_killed() -> None:
    st = C.read_json(C.RESULTS / "lean_status.json")
    assert st["lean_clean"] is True
    assert st["lean_mutations_killed"] is True
    assert st["pure_init_zero_imports"] is True
    assert st["sorry_count"] == 0
    assert st["warnings_count"] == 0
    assert st["forbidden_tokens_found"] == []
    assert st["standard_axioms_only"] is True
    assert st["theorem_count"] >= 20
    assert st["mutations_total"] == 20
    assert st["mutations_killed"] == 20
    assert st["lean_file_sha256"] == C.sha256_file(LANE / "lean" / "W46EikonalBridge.lean")


def test_lean_live_compile_clean() -> None:
    src = (LANE / "lean" / "W46EikonalBridge.lean").read_text(encoding="utf-8")
    res = LEAN._run_lean_stdin(src)
    assert res.returncode == 0
    assert "warning:" not in (res.stdout + res.stderr).lower()
