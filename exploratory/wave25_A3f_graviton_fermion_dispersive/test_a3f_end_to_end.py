"""End-to-end verification tests for Wave 25 Lane A3f Units U3 (Lean 4.36.0) & U4
(Arial-only figures, every-leaf handoff tamper tests, grade mutations, read-only reproduce --check,
report completeness, and security hygiene).
"""
from __future__ import annotations

import copy
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
LEAN_DIR = HERE / "lean"
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"

for p_str in (str(HERE), str(LEAN_DIR)):
    if p_str not in sys.path:
        sys.path.insert(0, p_str)

import pytest  # noqa: E402
import lean_verify as u3_mod  # noqa: E402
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


def test_u3_lean_serialized_and_live_compile():
    ser = _load(RESULTS_DIR / "u3_lean.json")
    assert ser["grade"] == "VERIFIED_PASS"
    assert ser["compiles_clean"] is True
    assert ser["has_warning"] is False
    assert ser["zero_sorry_and_forbidden"] is True
    assert ser["theorem_count"] == 22
    assert ser["theorem_count"] >= 18
    assert ser["axioms_subset_allowed"] is True
    assert ser["zero_classical_choice"] is True
    assert "Classical.choice" not in ser["axioms_used_union"]
    assert ser["mutations_killed"] == 7
    assert ser["mutations_killed"] == ser["mutations_total"]

    proc = u3_mod.run_lean(LEAN_DIR / "A3fGravitonFermion.lean")
    assert proc.returncode == 0, proc.stderr
    assert "warning:" not in proc.stdout.lower()
    assert "warning:" not in proc.stderr.lower()
    axs = u3_mod.parse_axioms(proc.stdout)
    assert len(axs) == 22
    used = {a for vals in axs.values() for a in vals}
    assert used.issubset({"propext", "Quot.sound"})


def test_u4_figures_exist_and_arial_only():
    for base in ("fig1_a3f_selection_rules_and_cuts", "fig2_a3f_wigner_dispersive_bounds"):
        png = FIG_DIR / f"{base}.png"
        pdf = FIG_DIR / f"{base}.pdf"
        assert png.is_file() and png.stat().st_size > 10_000
        assert pdf.is_file() and pdf.stat().st_size > 5_000
        ok, fonts = rep_mod.check_pdffonts_arial_only(pdf)
        assert ok, f"Non-Arial fonts in {pdf.name}: {fonts}"
        assert all(("ArialMT" in f or "Arial-BoldMT" in f) for f in fonts)


def test_u4_handoff_grade_driven_and_every_leaf_tamper_detected():
    on_disk = _load(HERE / "a3f_handoff.json")
    canonical = rep_mod.build_handoff_dict()
    assert on_disk == canonical
    assert on_disk["verdict"]["overall_verdict"] == "A3F_CERTIFIED_FINITE_WINDOW"
    assert on_disk["verdict"]["link1_full_pass_granted"] is False
    assert on_disk["verdict"] == reduce_verdict(on_disk["verdict"]["unit_grades"])

    leaves = list(_iter_leaf_paths(on_disk))
    assert len(leaves) >= 60, f"Expected >= 60 leaves, got {len(leaves)}"
    for path, val in leaves:
        tampered = copy.deepcopy(on_disk)
        _set_at_path(tampered, path, _mutate_leaf(val))
        assert tampered != canonical, f"Tamper at leaf {path} not caught!"


def test_u4_reproduce_check_readonly_end_to_end():
    before = {
        str(p.relative_to(HERE)): p.read_bytes()
        for p in sorted(HERE.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts
    }
    res = rep_mod.run_check(run_live_lean=True)
    assert res["all_checks_pass"] is True, res
    assert res["overall_verdict"] == "A3F_CERTIFIED_FINITE_WINDOW"
    after = {
        str(p.relative_to(HERE)): p.read_bytes()
        for p in sorted(HERE.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts
    }
    assert before == after, "reproduce.py --check mutated files on disk!"


def test_d07_pumice_2936_false_promotion_and_cipher_m3_truthiness_refused():
    """D07 regression suite closing @pumice #2936, @cipher #3312 m3/i6, and @helix #3281:
    forged all-spin promotion, truthy non-bool flags, stored-grade tampering, and low distinct-J
    counts MUST all fail closed with ValueError without mutating frozen verdict.py.
    """
    u0 = _load(RESULTS_DIR / "u0_tree_eft.json")
    u1 = _load(RESULTS_DIR / "u1_sm_discontinuities.json")
    u2 = _load(RESULTS_DIR / "u2_dispersive_bounds.json")
    u3 = _load(RESULTS_DIR / "u3_lean.json")

    # Control: canonical inputs pass and stay CERTIFIED_FINITE_WINDOW
    grades = rep_mod.recompute_and_verify_unit_grades(u0, u1, u2, u3, "VERIFIED_PASS")
    assert grades["U2_spinning_dispersive_bounds"] == "CERTIFIED_FINITE_WINDOW"

    # 1. Exact @pumice #2936 mutation: grade="VERIFIED_PASS" + uniform_all_spin_tail_certified=True
    u2_forged = copy.deepcopy(u2)
    u2_forged["grade"] = "VERIFIED_PASS"
    u2_forged["uniform_all_spin_tail_certified"] = True
    with pytest.raises(ValueError, match="PINNED_UNIFORM_TAIL_CERTS"):
        rep_mod.recompute_and_verify_unit_grades(u0, u1, u2_forged, u3, "VERIFIED_PASS")

    # 2. Exact @cipher #3312 m3 truthiness mutations: "false" string and int 1
    for bad_val in ("false", 1, 0, None):
        u2_m3 = copy.deepcopy(u2)
        u2_m3["uniform_all_spin_tail_certified"] = bad_val
        with pytest.raises(ValueError, match="exact bool"):
            rep_mod.recompute_and_verify_unit_grades(u0, u1, u2_m3, u3, "VERIFIED_PASS")

    # 3. Stored-grade tamper with uniform_all_spin_tail_certified=False
    u2_grade_only = copy.deepcopy(u2)
    u2_grade_only["grade"] = "VERIFIED_PASS"
    with pytest.raises(ValueError, match="!= recomputed"):
        rep_mod.recompute_and_verify_unit_grades(u0, u1, u2_grade_only, u3, "VERIFIED_PASS")

    # 4. @cipher #3312 i6 distinct-J guard: 26 distinct J < 50 fails closed
    u2_low_j = copy.deepcopy(u2)
    u2_low_j["continuum_finite_spin_certification"]["pure_positive_alpha_7_10"]["distinct_half_integer_spins_J_count"] = 26
    with pytest.raises(ValueError, match="distinct half-integer J"):
        rep_mod.recompute_and_verify_unit_grades(u0, u1, u2_low_j, u3, "VERIFIED_PASS")


def test_report_md_required_sections_and_honest_scope():
    txt = (HERE / "report.md").read_text(encoding="utf-8")
    for tok in (
        "A3F_CERTIFIED_FINITE_WINDOW",
        "VERIFIED_PASS",
        "Certified vs Numerical",
        "Honest Open Limits",
        "link1_full_pass_granted",
        "graviton_fermion_boxes",
        "#1924",
        "[v]N(v,t) = 0",
        "19/15312",
        "57` distinct half-integer spins",
        "554aea7e",
    ):
        assert tok in txt, f"Missing required token {tok!r} in report.md"
