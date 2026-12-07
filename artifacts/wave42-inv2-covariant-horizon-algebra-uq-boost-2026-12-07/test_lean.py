"""Lean tests: stored verification record plus a live compile of the pure-Init core."""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common as C  # noqa: E402
import lean_verify  # noqa: E402

LEAN_FILE = HERE / "lean" / "Wave42Inv2.lean"
KEY_THEOREMS = ("trace_identity", "theorem_A", "cauchy_schwarz", "floor_of_identity", "shell_gap_two", "ir_floor",
                "mirror_floor", "mirror_floor_ratio", "cheb", "qgn_structure", "su11_relation", "register_comm",
                "qn_classical", "baseline_norm_split", "baseline_wall_above_floor", "truncation_equiv")


def test_lean_status_record():
    st = C.read_json(HERE / "results" / "lean_status.json")
    assert st["pass"] is True
    assert st["exit_code"] == 0 and st["errors"] == 0 and st["warnings"] == 0
    assert st["sorry_count"] == 0 and st["axiom_declarations"] == 0 and st["native_decide_count"] == 0
    assert st["imports"] == 0 and st["axioms_clean"] is True
    assert st["theorem_count"] == 39 and set(KEY_THEOREMS) <= set(st["theorems"])
    assert st["mutations_total"] == 16 == st["mutations_killed"]
    assert all(m["applied"] and m["killed"] for m in st["mutations"])
    for axioms in st["axioms"].values():
        assert set(axioms) <= {"propext", "Classical.choice", "Quot.sound"}


def test_lean_live_compile():
    proc = subprocess.run([str(lean_verify.LEAN_BIN), "-j1", str(LEAN_FILE)], capture_output=True, text=True,
                          env=lean_verify.lean_env())
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    assert "warning" not in out and "error" not in out


def test_lean_static_no_sorry_no_import():
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        body = lean_verify.strip_comments(handle.read())
    assert not re.search(r"\bsorry\b", body)
    assert not re.search(r"^\s*import\s", body, flags=re.M)
    assert not re.search(r"^\s*axiom\s", body, flags=re.M)
    assert "native_decide" not in body


def test_lean_mutations_are_live():
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        source = handle.read()
    for idx in (0, 1, 6):
        name, old, new = lean_verify.MUTATIONS[idx]
        assert source.count(old) == 1, name
        code, out = lean_verify.run_lean(source.replace(old, new))
        assert code != 0 and "error" in out, name
