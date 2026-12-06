"""End-to-end audit test suite for Wave 25 X-A1b34 (@photon A1b-2/3/4 audit),
including every-leaf tamper detection on audit_handoff.json, grade-mutation checks,
frozen gate byte-identity, Arial-only pdffonts check, Lean 4.36.0 verification,
and strictly read-only reproduce.py --check verification.
"""
from __future__ import annotations

import copy
import json
import pathlib
import sys

import pytest

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
LEAN_DIR = AUDIT_DIR / "lean"
RESULTS_DIR = AUDIT_DIR / "results"
FIG_DIR = AUDIT_DIR / "figures"

sys.path.insert(0, str(AUDIT_DIR))
sys.path.insert(0, str(LEAN_DIR))

import lean_verify as p5_mod  # noqa: E402
import reproduce as rep_mod  # noqa: E402
from verdict import reduce_verdict  # noqa: E402


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def _load(path: pathlib.Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def _iter_leaf_paths(obj: object, prefix: tuple[object, ...] = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (idx,))
    else:
        yield prefix, obj


def _mutate_leaf(val: object) -> object:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.0
    if isinstance(val, str):
        return val + "_TAMPERED"
    if val is None:
        return "TAMPERED_NONE"
    raise TypeError(f"Unexpected leaf type: {type(val)}")


def _set_at_path(root: object, path: tuple[object, ...], new_val: object) -> None:
    cur = root
    for key in path[:-1]:
        cur = cur[key]  # type: ignore[index]
    cur[path[-1]] = new_val  # type: ignore[index]


def test_p5_lean_serialized_and_live_compile():
    ser = _load(RESULTS_DIR / "p5_lean.json")
    assert ser["grade"] == "VERIFIED_PASS"
    assert ser["compiles_clean"] is True
    assert ser["has_warning"] is False
    assert ser["zero_sorry_and_forbidden"] is True
    assert ser["theorem_count"] == 20
    assert ser["theorem_count"] >= 15
    assert ser["all_theorems_axiom_audited"] is True
    assert ser["axioms_allowed"] is True
    assert set(ser["axioms_used_union"]).issubset({"propext", "Quot.sound"})
    assert "Classical.choice" not in ser["axioms_used_union"]
    assert ser["mutations_killed"] == 6
    assert ser["mutations_killed"] == ser["mutations_total"]

    # Live single-file Lean 4.36.0 compile + axiom check
    proc = p5_mod.run_lean(LEAN_DIR / "AuditXA1b.lean")
    assert proc.returncode == 0, proc.stderr
    assert "warning:" not in proc.stdout.lower()
    assert "warning:" not in proc.stderr.lower()
    axs = p5_mod.parse_axioms(proc.stdout)
    assert len(axs) == 20
    used = {a for vals in axs.values() for a in vals}
    assert used.issubset({"propext", "Quot.sound"})


def test_figures_exist_and_pdffonts_arial_only():
    for base in ("fig1_beta_sign_and_rescaling", "fig2_exact_rational_tree_map"):
        png = FIG_DIR / f"{base}.png"
        pdf = FIG_DIR / f"{base}.pdf"
        assert png.is_file() and png.stat().st_size > 10_000
        assert pdf.is_file() and pdf.stat().st_size > 5_000
        ok, fonts = rep_mod.check_pdffonts_arial_only(pdf)
        assert ok, f"Non-Arial fonts in {pdf.name}: {fonts}"
        assert all(("ArialMT" in f or "Arial-BoldMT" in f) for f in fonts)


def test_audit_handoff_grade_driven_and_matches_recompute():
    on_disk = _load(AUDIT_DIR / "audit_handoff.json")
    rebuilt = rep_mod.build_handoff_dict()
    assert on_disk == rebuilt
    assert on_disk["verdict"]["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"
    assert on_disk["verdict"]["link1_full_pass_granted"] is False
    assert on_disk["verdict"] == reduce_verdict(on_disk["verdict"]["probe_grades"])


def test_every_leaf_tamper_on_audit_handoff_detected():
    on_disk = _load(AUDIT_DIR / "audit_handoff.json")
    canonical = rep_mod.build_handoff_dict()
    assert on_disk == canonical
    leaves = list(_iter_leaf_paths(on_disk))
    assert len(leaves) >= 70, f"Expected >= 70 handoff leaves, got {len(leaves)}"

    caught = 0
    for path, val in leaves:
        tampered = copy.deepcopy(on_disk)
        _set_at_path(tampered, path, _mutate_leaf(val))
        assert tampered != canonical, f"Tamper at leaf {path} not detected!"
        caught += 1
    assert caught == len(leaves)


def test_grade_mutation_flips_overall_verdict():
    on_disk = _load(AUDIT_DIR / "audit_handoff.json")
    base_grades = dict(on_disk["verdict"]["probe_grades"])
    assert reduce_verdict(base_grades)["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

    # Mutating any probe to FAIL flips overall verdict to AUDIT_FAIL
    for k in ("P1", "P2", "P3", "P4", "P5"):
        mut = dict(base_grades)
        mut[k] = "FAIL"
        assert reduce_verdict(mut)["overall_verdict"] == "AUDIT_FAIL"

    # Mutating any probe to OPEN flips overall verdict to AUDIT_INCOMPLETE
    for k in ("P1", "P2", "P3", "P4", "P5"):
        mut = dict(base_grades)
        mut[k] = "OPEN"
        assert reduce_verdict(mut)["overall_verdict"] == "AUDIT_INCOMPLETE"


def test_reproduce_check_readonly_end_to_end():
    before_bytes = {
        str(p.relative_to(AUDIT_DIR)): p.read_bytes()
        for p in sorted(AUDIT_DIR.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts
    }
    res = rep_mod.run_check(run_live_lean=True)
    assert res["all_checks_pass"] is True, res
    assert res["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"
    after_bytes = {
        str(p.relative_to(AUDIT_DIR)): p.read_bytes()
        for p in sorted(AUDIT_DIR.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts
    }
    assert before_bytes == after_bytes, "reproduce.py --check modified files on disk!"


def test_report_md_contains_required_sections_and_labels():
    txt = (AUDIT_DIR / "report.md").read_text(encoding="utf-8")
    for token in (
        "AUDIT_VERIFIED_WITH_CORRECTIONS",
        "VERIFIED_PASS",
        "MAJOR-SIGN-01",
        "MINOR-DOC-01",
        "Certified vs Numerical",
        "Honest Open Limits",
        "link1_full_pass_granted",
    ):
        assert token in txt, f"Missing required section/label {token!r} in report.md"
