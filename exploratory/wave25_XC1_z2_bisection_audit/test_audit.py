"""Full verification, input-mutation, PDF-font, Lean, and every-handoff-leaf tamper suite."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import pytest
import sympy as sp

import audit_p1_p2
import audit_p3
import reproduce
from verdict import compute_verdict

HERE = Path(__file__).resolve().parent


def _strict_load(path: Path) -> object:
    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant: {val}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _iter_leaf_paths(obj: object, prefix: tuple[object, ...] = ()) -> list[tuple[tuple[object, ...], object]]:
    leaves: list[tuple[tuple[object, ...], object]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        if len(obj) == 0:
            leaves.append((prefix, obj))
        else:
            for idx, v in enumerate(obj):
                leaves.extend(_iter_leaf_paths(v, prefix + (idx,)))
    else:
        leaves.append((prefix, obj))
    return leaves


def _set_at_path(root: object, path: tuple[object, ...], new_val: object) -> None:
    cur = root
    for key in path[:-1]:
        cur = cur[key]  # type: ignore[index]
    cur[path[-1]] = new_val  # type: ignore[index]


def _mutate_value(val: object) -> object:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.0
    if isinstance(val, str):
        return val + "_TAMPERED"
    if isinstance(val, list) and len(val) == 0:
        return ["TAMPERED"]
    return "TAMPERED"


@pytest.fixture(scope="module")
def fresh_outputs():
    return reproduce.compute_all(draw=False)


def test_committed_artifacts_strict_json_and_exact_replay(fresh_outputs):
    for fname, fresh in fresh_outputs.items():
        committed = _strict_load(HERE / fname)
        assert committed == fresh, f"Committed {fname} differs from live recomputation"


def test_headline_audit_numbers(fresh_outputs):
    h = fresh_outputs["wave25_handoff.json"]
    assert h["verdict"] == "CONFIRMED_WITH_CORRECTIONS"
    assert h["grades"] == {
        "A1_p1_algebra": "VERIFIED_PASS",
        "A2a_node_fibre_smoothness": "PASS_WITH_CORRECTION",
        "A2b_koszul_realizability": "PASS_WITH_CORRECTION",
        "A2c_yukawa_incidence_filter": "PASS_WITH_CORRECTION",
        "A3_p3_dp_enumeration": "PASS_WITH_CORRECTION",
        "A4_lean_formalization": "VERIFIED_PASS",
        "A6_hygiene": "VERIFIED_PASS",
    }
    assert h["p1_summary"]["ord_Delta"] == 5
    assert h["p1_summary"]["class_sum_KLS"] == [12, 0, -5]
    assert h["p1_summary"]["upstream_all_match"] is True
    assert h["p2_node_summary"]["resolved_kodaira_type_generic_node"] == "I_6"
    assert h["p2_node_summary"]["D6_at_node_is_zero"] is False
    assert h["p2_node_summary"]["control_CH_cap_M5bar_kodaira_type"] == "I_7"
    assert h["p2_node_summary"]["fourfold_smooth_generically"] is True
    assert h["p2_node_summary"]["helix_I7_label_accurate"] is False
    assert h["p3_summary"]["weyl_minus_one_counts"] == [3, 6, 10, 16, 27, 56, 240]
    assert h["p3_summary"]["upstream_count_mismatches"] == 0
    assert h["p3_summary"]["optionA_pass_total"] == 66
    assert h["p3_summary"]["optionA_koszul_h1_nonzero"] == 0
    assert h["p3_summary"]["optionA_best_split_zero_yukawa"] == 55
    assert h["p3_summary"]["optionA_joint_clean"] == 62
    assert h["p3_summary"]["optionB_pass_total"] == 345
    assert h["p3_summary"]["optionB_koszul_h1_nonzero"] == 153
    assert h["p3_summary"]["optionB_zero_yukawa_all_splits"] == 21
    assert h["p3_summary"]["optionB_best_split_zero_yukawa"] == 201
    assert h["p3_summary"]["optionB_joint_clean"] == 177
    assert h["p3_summary"]["optionB_extended_extra_hits_ab7to12"] == 24
    assert h["p4_dp2_local_witness"]["C1_dot_T10"] == 1
    assert h["p4_dp2_local_witness"]["g_C2"] == 41
    assert h["p4_dp2_local_witness"]["h1_koszul"] == 0


def test_lean_pure_init_zero_sorry_and_five_mutations(fresh_outputs):
    lean = fresh_outputs["lean_status.json"]
    assert lean["pass"] is True
    assert lean["pure_init"] is True
    assert lean["compile_ok"] is True
    assert lean["warnings"] == 0
    assert lean["has_sorry"] is False
    assert lean["has_native_decide"] is False
    assert lean["axioms_subset_allowed"] is True
    assert lean["theorem_count"] == 24
    assert lean["mutations_tested"] == 5
    assert lean["mutations_rejected"] == 5


def test_pdf_figure_exists_and_arial_only():
    png_path = HERE / "figures" / "xc1_dp_audit_summary.png"
    pdf_path = HERE / "figures" / "xc1_dp_audit_summary.pdf"
    assert png_path.is_file() and png_path.stat().st_size > 10_000
    assert pdf_path.is_file() and pdf_path.stat().st_size > 5_000
    fc = reproduce.check_pdf_fonts(pdf_path)
    assert fc["arial_only_ok"] is True
    assert fc["disallowed_fonts"] == []


def test_input_mutation_p1_vanishing_order_detected():
    """Mutation 1: altering b0 vanishing order in Eq. (4.3) from e0^1 to e0^0 destroys I_5 (ord_Delta != 5)."""
    z = sp.Symbol("z")
    u, v, w = sp.symbols("u v w")
    b0, b1, b2 = sp.symbols("beta0 b1 b2")
    g0, g1, g2, g3, g4 = sp.symbols("gamma0 gamma1 gamma2 gamma3 gamma4")
    B_mut = b0 * u**2 + b1 * u * v + b2 * v**2  # mutated: dropped z factor on b0
    C_orig = z**3 * g0 * u**4 + z**2 * (g1 * u**3 * v + g2 * u**2 * v**2 + g3 * u * v**3 + g4 * v**4)
    Q_mut = sp.Poly(sp.expand(B_mut**2 - 4 * C_orig), u, v)
    a, b, c, d, e = [Q_mut.coeff_monomial(u**(4 - i) * v**i) for i in range(5)]
    g2_m = a * e - sp.Rational(1, 4) * b * d + sp.Rational(1, 12) * c**2
    g3_m = (
        sp.Rational(1, 6) * a * c * e
        + sp.Rational(1, 48) * b * c * d
        - sp.Rational(1, 16) * a * d**2
        - sp.Rational(1, 16) * e * b**2
        - sp.Rational(1, 216) * c**3
    )
    Delta_mut = sp.expand(-sp.Rational(1, 16) * (g2_m**3 - 27 * g3_m**2))
    ord_mut, _ = audit_p1_p2._z_valuation(Delta_mut, z)
    assert ord_mut != 5


def test_input_mutation_p3_upstream_count_detected(tmp_path):
    """Mutation 2: altering a single A_pass_count in upstream p3_results.json trips upstream_count_mismatches."""
    gate = _strict_load(HERE / "design_gate.json")
    mirror = Path(gate["audited_inputs"]["mirror_dir"])
    p3_raw = json.loads((mirror / "p3_results.json").read_text(encoding="utf-8"))
    p3_raw[0]["roots"][0]["A_pass_count"] += 1
    (tmp_path / "p3_results.json").write_text(json.dumps(p3_raw, allow_nan=False), encoding="utf-8")
    mut_res = audit_p3.run(tmp_path)
    assert mut_res["totals"]["upstream_count_mismatches"] > 0


def test_input_mutation_verdict_grade_flip(fresh_outputs):
    """Mutation 3 (Erratum 51): flipping a single per-gate grade changes the computed verdict."""
    grades = dict(fresh_outputs["wave25_handoff.json"]["grades"])
    assert compute_verdict(grades)["verdict"] == "CONFIRMED_WITH_CORRECTIONS"
    assert compute_verdict({**grades, "A2a_node_fibre_smoothness": "FAIL"})["verdict"] == "OBSTRUCTED_SCOPED"
    assert compute_verdict({**grades, "A1_p1_algebra": "FAIL"})["verdict"] == "AUDIT_FAIL"
    assert compute_verdict({k: "VERIFIED_PASS" for k in grades})["verdict"] == "CONFIRMED"


def test_every_handoff_leaf_tamper_detected(fresh_outputs):
    """Mutate every single leaf in wave25_handoff.json one by one; 0 mutations may escape."""
    canonical = fresh_outputs["wave25_handoff.json"]
    committed = _strict_load(HERE / "wave25_handoff.json")
    assert committed == canonical

    leaves = _iter_leaf_paths(canonical)
    assert len(leaves) >= 60, f"Expected rich handoff leaf coverage, got {len(leaves)}"

    escaped = []
    for path, val in leaves:
        tampered = copy.deepcopy(committed)
        _set_at_path(tampered, path, _mutate_value(val))
        if tampered == canonical:
            escaped.append(path)
    assert escaped == [], f"Tampered handoff leaves escaped detection: {escaped}"
