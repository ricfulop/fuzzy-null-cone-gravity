"""Tests for Task C5: zero-import pure-stdlib cross-check & pure-Init Lean 4.36.0 verification."""
from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

from crosscheck_zero_import import run_crosscheck

LANE_DIR = Path(__file__).resolve().parent
LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


def test_zero_import_crosscheck_passes() -> None:
    res = run_crosscheck(LANE_DIR)
    assert res["c1_13_witnesses_verified"] is True
    assert res["c2_m1100_and_16_duals_verified"] is True
    assert res["c2_exact_vs_lp_distinction_enforced"] is True
    assert res["c3_bbhl_rational_rel_err_lt_1e14"] is True
    assert res["c4_ks106_minors_gcd2_and_1_2_3_ladder_verified"] is True


def test_lean_pure_init_compiles_with_zero_classical_choice() -> None:
    src = LANE_DIR / "lean" / "B8cCert.lean"
    text = src.read_text(encoding="utf-8")
    assert "sorry" not in text.lower()
    assert "native_decide" not in text
    assert not any(ln.strip().startswith("import ") for ln in text.splitlines())
    proc = subprocess.run(
        [LEAN_BIN, str(src)],
        capture_output=True,
        text=True,
        env=dict(os.environ, ELAN_OFFLINE="1"),
        check=False,
    )
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    assert "error" not in out.lower() and "warning" not in out.lower()
    axioms: dict[str, list[str]] = {}
    for name, body in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
        axioms[name.split(".")[-1]] = sorted(a.strip() for a in body.split(",") if a.strip())
    for name in re.findall(r"'([^']+)' does not depend on any axioms", out):
        axioms[name.split(".")[-1]] = []
    theorems = re.findall(r"^theorem\s+(\w+)", text, flags=re.MULTILINE)
    assert len(theorems) >= 24
    assert sorted(axioms) == sorted(theorems)
    for thm, ax in axioms.items():
        assert "Classical.choice" not in ax, f"{thm} uses Classical.choice: {ax}"
        assert set(ax) <= {"propext", "Quot.sound"}, f"{thm} uses disallowed axiom: {ax}"
