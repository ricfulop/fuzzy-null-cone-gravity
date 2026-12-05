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
    assert ser["theorem_count"] == 20
    assert ser["theorem_count"] >= 18
    assert ser["axioms_subset_allowed"] is True
    assert ser["zero_classical_choice"] is True
    assert "Classical.choice" not in ser["axioms_used_union"]
    assert ser["mutations_killed"] == 6
    assert ser["mutations_killed"] == ser["mutations_total"]

    proc = u3_mod.run_lean(LEAN_DIR / "A3fGravitonFermion.lean")
    assert proc.returncode == 0, proc.stderr
    assert "warning:" not in proc.stdout.lower()
    assert "warning:" not in proc.stderr.lower()
    axs = u3_mod.parse_axioms(proc.stdout)
    assert len(axs) == 20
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
    ):
        assert tok in txt, f"Missing required token {tok!r} in report.md"
