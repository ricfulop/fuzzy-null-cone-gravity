"""Tests for the Track 10 Lean certificate checker and its mutation bookkeeping."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import tempfile

LANE = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("lean_check_under_test", LANE / "lean_check.py")
lc = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(lc)
SOURCE = (LANE / "lean" / "Audit.lean").read_text()


def test_mutation_targets_unique_and_change_text():
    assert len(lc.MUTATIONS) >= 12
    ids = [m[0] for m in lc.MUTATIONS]
    assert len(ids) == len(set(ids))
    for _, _, before, after in lc.MUTATIONS:
        mutant, count = lc.apply_mutation(SOURCE, before, after)
        assert count == 1, before
        assert mutant is not None and mutant != SOURCE


def test_mutations_target_declared_theorems():
    names = lc.theorem_names(SOURCE)
    assert len(names) >= 12 and len(names) == len(set(names))
    for _, thm, _, _ in lc.MUTATIONS:
        assert thm in names, thm


def test_apply_mutation_rejects_ambiguous_or_noop():
    text = "a < b ∧ a < b"
    assert lc.apply_mutation(text, "a < b", "a > b") == (None, 2)
    assert lc.apply_mutation(text, "zz", "yy") == (None, 0)
    assert lc.apply_mutation("x = 1", "x = 1", "x = 1") == (None, 1)


def test_comment_stripping_counts():
    text = "/- No sorry here /- nested sorry -/ -/\n-- import Foo and sorry\ntheorem t : True := sorry\n"
    assert lc.count_sorry(text) == 1
    assert lc.count_imports(text) == 0
    assert lc.theorem_names(text) == ["t"]
    assert lc.count_sorry(SOURCE) == 0
    assert lc.count_imports(SOURCE) == 0


def test_every_theorem_has_axiom_report_line():
    printed = [ln.split()[-1] for ln in SOURCE.splitlines() if ln.startswith("#print axioms ")]
    assert sorted(printed) == sorted(lc.theorem_names(SOURCE))


def test_parse_axioms_flags_nonstandard_and_missing():
    out = ("'a' does not depend on any axioms\n"
           "'b' depends on axioms: [propext, Quot.sound]\n"
           "'c' depends on axioms: [Lean.ofReduceBool, propext]\n")
    report, bad = lc.parse_axioms(out, ["a", "b", "c", "d"])
    assert report["a"] == [] and report["b"] == ["Quot.sound", "propext"]
    assert report["d"] is None
    assert bad == 2


def test_live_compile_and_harness_detects_survivor():
    lean = lc.find_lean()
    assert lean is not None, "Lean 4.36.0 not found via LEAN, PATH or the elan toolchain directory"
    code, output = lc.compile_file(lean, LANE / "lean" / "Audit.lean")
    assert code == 0 and "error:" not in output and "warning:" not in output
    _, bad = lc.parse_axioms(output, lc.theorem_names(SOURCE))
    assert bad == 0
    with tempfile.TemporaryDirectory(prefix="w51-track10-lean-test-") as tmp:
        # A semantics-preserving edit must survive: the harness can tell survivors from kills.
        benign = lc.run_mutation(lean, SOURCE, "theorem cleanVerifies :", "theorem  cleanVerifies :",
                                 Path(tmp), "benign")
        assert benign["applied"] and benign["compiled"] and not benign["killed"]
        mid, _, before, after = lc.MUTATIONS[0]
        killed = lc.run_mutation(lean, SOURCE, before, after, Path(tmp), mid)
        assert killed["applied"] and killed["killed"]
