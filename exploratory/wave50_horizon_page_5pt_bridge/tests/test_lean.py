"""Verify Pure-Init Lean 4.36.0 certificate, standard-only axioms, and 100% live mutation kill."""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import lean_check  # noqa: E402


def test_lean_certificate_and_100pct_mutations():
    res = lean_check.check()
    assert res["version"] == "4.36.0"
    assert res["warnings"] == 0
    assert res["imports"] == 0
    assert res["sorry"] == 0
    assert res["all_axioms_standard"] is True
    assert res["theorem_count"] == 15
    assert res["mutations_killed_count"] == res["theorem_count"]
    assert res["mutation_kill_rate"] == 1.0

    saved = HERE / "results" / "lean.json"
    if saved.is_file():
        assert json.loads(saved.read_text(encoding="utf-8")) == res
