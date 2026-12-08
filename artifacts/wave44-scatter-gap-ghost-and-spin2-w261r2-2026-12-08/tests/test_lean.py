"""Pure-Init Lean 4.36.0 certificate and mutation-kill tests for W44-SCATTER."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import lean_verify as LV  # noqa: E402


def test_lean_status_json_clean_and_all_mutations_killed() -> None:
    st = C.read_json(C.RESULTS / "lean_status.json")
    assert st["lean_version_4_36_0_ok"] is True
    assert st["exit_code"] == 0
    assert st["errors"] == 0
    assert st["warnings"] == 0
    assert st["sorry_count"] == 0
    assert st["axiom_declarations"] == 0
    assert st["native_decide_count"] == 0
    assert st["imports_count"] == 0
    assert st["axioms_clean"] is True
    assert set(st["axioms_used"]) <= LV.ALLOWED_AXIOMS
    assert st["theorem_count"] >= 25
    assert st["mutations_total"] >= 24
    assert st["mutations_killed"] == st["mutations_total"]
    assert st["all_mutations_killed"] is True
    assert st["lean_clean"] is True
    assert st["pass"] is True
    assert st["file_sha256"] == C.sha256_file(LV.LEAN_FILE)


def test_lean_live_single_thread_compile_zero_warnings() -> None:
    lean_bin = LV.resolve_lean_bin()
    proc = subprocess.run(
        [str(lean_bin), "-j1", str(LV.LEAN_FILE)],
        cwd=str(LANE),
        env=LV.lean_env(),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    combined = (proc.stdout + proc.stderr).strip()
    assert combined == "", f"Unexpected Lean output/warnings: {combined}"
