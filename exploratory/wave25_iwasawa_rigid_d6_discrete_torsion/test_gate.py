"""Task 0 design-gate and verdict unit tests for Track D9(b)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import verdict

HERE = Path(__file__).resolve().parent


def strict_load_json(path: Path) -> dict:
    def _no_dups(pairs: list[tuple[str, object]]) -> dict:
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    def _reject_const(tok: str) -> object:
        raise ValueError(f"Non-RFC8259 constant in JSON: {tok}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dups,
        parse_constant=_reject_const,
    )


def _passing_obstructed_sample() -> dict:
    return {
        "R0": {
            "iwasawa_rigidity_unique_tau_one": True,
            "su3_bianchi_kf1_positive": True,
            "x24n_m3_flip_minus24_to_plus40": True,
            "table11_k0_control": {
                "all_re_omega_zero": True,
                "all_im_omega_positive": True,
                "tadpole_matches": True,
                "all_theorem_b_satisfied_weighted": True,
                "total_weighted_ratio": "-1/17",
            },
        },
        "R1": {
            "sympy_pairwise_6of6_exact": True,
            "sympy_eighth_factorization_exact": True,
            "extremal_witness_attains_minus_eighth": True,
            "random_su3_trials": 5000,
            "random_min_pairwise": 0.0,
            "bfgs_min_q0": -0.125,
            "factorizable_scan_count": 100,
            "factorizable_violations": 0,
        },
        "R2": {
            "k_max_scanned": 8,
            "generic_points_agree": True,
            "unit_area_mod4_law_exact": True,
            "half_area_equal_density_exact": True,
            "valid_lattice_configs_count": 10,
        },
        "R3": {
            "exhaustive_configs_checked": 400,
            "all_farkas_duals_verified": True,
            "bbb_half_integer_f1_fails_threshold": True,
            "feasible_nonzero_k_count": 0,
            "universal_continuous_nogo_all_classes": True,
            "feasible_witnesses": [],
        },
        "R4": {
            "all_15_open_moduli_nontrivial_z2z2_character": True,
            "twisted_fixed_tori_counted": True,
            "escape_hatches": ["a", "b", "c"],
        },
        "R5": {
            "lean_compiled": True,
            "lean_warnings": 0,
            "lean_sorry_count": 0,
            "lean_native_decide_count": 0,
            "lean_classical_choice_count": 0,
            "lean_theorem_count": 22,
            "lean_mutations_total": 8,
            "lean_mutations_rejected": 8,
            "figure_png_exists": True,
            "figure_pdf_exists": True,
            "figure_dpi": 300,
            "figure_arial_only": True,
        },
    }


def test_design_gate_strict_json() -> None:
    gate = strict_load_json(HERE / "design_gate.json")
    assert gate["track"] == "D9(b)"
    assert gate["frozen_before_any_solver"] is True
    assert gate["compute_budget"]["remote_spend_usd"] == 0.0
    assert len(gate["gates"]) == 6


def test_verdict_obstructed_branch() -> None:
    res = verdict.evaluate(_passing_obstructed_sample())
    assert res["verdict"] == verdict.VERDICT_OBSTRUCTED
    assert all(v == verdict.PASS for v in res["gates"].values())


def test_verdict_feasible_branch() -> None:
    m = _passing_obstructed_sample()
    m["R3"]["feasible_nonzero_k_count"] = 1
    m["R3"]["universal_continuous_nogo_all_classes"] = False
    m["R3"]["feasible_witnesses"] = [{"k": 4}]
    res = verdict.evaluate(m)
    assert res["verdict"] == verdict.VERDICT_FEASIBLE


@pytest.mark.parametrize(
    "mutator",
    [
        lambda m: m.pop("R0"),
        lambda m: m["R0"].__setitem__("iwasawa_rigidity_unique_tau_one", False),
        lambda m: m["R1"].__setitem__("bfgs_min_q0", -0.126),
        lambda m: m["R1"].__setitem__("factorizable_violations", 1),
        lambda m: m["R2"].__setitem__("generic_points_agree", False),
        lambda m: m["R3"].__setitem__("universal_continuous_nogo_all_classes", False),
        lambda m: m["R5"].__setitem__("lean_sorry_count", 1),
        lambda m: m["R5"].__setitem__("lean_mutations_rejected", 7),
        lambda m: m["R1"].__setitem__("bfgs_min_q0", float("nan")),
    ],
)
def test_verdict_fail_closed(mutator) -> None:
    m = _passing_obstructed_sample()
    mutator(m)
    res = verdict.evaluate(m)
    assert res["verdict"] == verdict.VERDICT_FAIL
