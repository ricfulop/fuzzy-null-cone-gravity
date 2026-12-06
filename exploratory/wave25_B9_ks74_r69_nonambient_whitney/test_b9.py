"""Comprehensive regression & 100% exhaustive every-leaf tamper test suite for Wave 25 Lane B9.

Runs cleanly with stdlib-only isolated Python (`python3 -I -B -m pytest -p no:cacheprovider -W error`)
in both the git worktree and .git-less scratch mirrors.
"""

from __future__ import annotations

import copy
import json
import shutil
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

import reproduce
from verdict_guarded import evaluate_guarded_verdict
from verify_zero_import import audit_own_imports, run_zero_import_verification


HERE = Path(__file__).resolve().parent


def _iter_primitive_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    """Return paths to EVERY primitive leaf in a JSON-compatible nested structure."""
    leaves: list[tuple[Any, ...]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_primitive_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            leaves.extend(_iter_primitive_leaf_paths(v, prefix + (idx,)))
    else:
        leaves.append(prefix)
    return leaves


def _mutate_leaf(obj: Any, path: tuple[Any, ...]) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 0.125
    elif isinstance(val, str):
        cur[last] = val + "_TAMPERED" if val else "TAMPERED"
    elif val is None:
        cur[last] = "TAMPERED"
    else:
        raise TypeError(f"Unexpected leaf type {type(val)} at {path}")


def _copy_lane_for_tamper(tmp_path: Path) -> Path:
    """Fast copy of lane files (symlinking large read-only inputs) for isolated tamper tests."""
    dst = tmp_path / "b9_copy"
    dst.mkdir()
    for rel in [
        "design_gate.json",
        "verdict.py",
        "test_gate.py",
        "design_gate_amendment_01.json",
        "verdict_guarded.py",
        "wave25_handoff.json",
    ]:
        shutil.copy2(HERE / rel, dst / rel)
    for sub in ["inputs", "results", "lean", "figures"]:
        shutil.copytree(HERE / sub, dst / sub)
    return dst


def test_reproduce_check_passes() -> None:
    obs = reproduce.run_check(HERE, run_zero_import=True)
    v = obs["verdict_evaluation"]
    assert v["verdict"] == "WHITNEY_FORCED_FACTORIZED_NONAMBIENT_ONLY_CONDITIONAL"
    assert v["whitney_viable"] is False
    assert v["nonambient_viable"] is True
    assert v["link3_full_pass_claimed"] is False
    assert v["nonambient_net_margin_quotient"] == "27/2"
    assert v["errors"] == []


def test_w1_cox_ring_forced_factorization_and_controls() -> None:
    w1 = reproduce.load_strict_json(HERE / "results/w1_whitney_cox_ring.json")
    w4 = reproduce.load_strict_json(HERE / "results/w4_cross_geometry_controls.json")

    assert w1["r69_whitney_mode"] == "FORCED_FACTORIZED"
    assert w1["delta_q_d3_whitney_quotient"] == "0"
    assert w1["r69_d96_h0_counts"] == {"1": 2, "2": 3, "4": 5, "6": 7, "8": 9}
    assert w1["v_over_u_orientifold_parity"] == -1
    assert w1["v_monomial_exps_on_m1"] == {"2": 1, "11": 1, "62": 1, "79": 1}
    assert w1["d96_topology"]["d96_cube"] == -4
    assert w1["d96_topology"]["c2_dot_d96"] == 32
    assert w1["d96_topology"]["chi_d96"] == 28

    # Cross-geometry dichotomy: R11/R13 non-factorized (25, 15 even) vs KS_106 forced factorized (9, 5 even)
    r11 = w4["controls"]["KS_74_4_04_CASE1_R11_782c8242"]
    r13 = w4["controls"]["KS_74_4_04_CASE1_R13_7fc44ead"]
    k19 = w4["controls"]["KS_106_4_17_CASE1_P2_R19_ef94b3dd"]
    k30 = w4["controls"]["KS_106_4_17_CASE1_P2_R30_5e244fb2"]
    assert r11["h0_counts"] == {"1": 2, "2": 4, "4": 9, "6": 16, "8": 25}
    assert r13["h0_counts"] == {"1": 2, "2": 4, "4": 9, "6": 16, "8": 25}
    assert r11["rel_even_counts"]["8"] == 15
    assert k19["h0_counts"] == {"1": 2, "2": 3, "4": 5, "6": 7, "8": 9}
    assert k30["h0_counts"] == {"1": 2, "2": 3, "4": 5, "6": 7, "8": 9}
    assert k19["k3_intersecting_rigid_e3_count"] == 19
    assert k30["k3_intersecting_rigid_e3_count"] == 19
    assert k19["v_monomial_zero_on_all_19_e3"] is True


def test_w2_nikulin_automatic_primitivity_and_k3_gluing() -> None:
    w2 = reproduce.load_strict_json(HERE / "results/w2_nikulin_k3_gluing.json")
    gl = w2["gluing_and_witnesses"]
    assert w2["k3_min_det"] == -80
    assert w2["k3_min_inertia"] == [1, 11, 0]
    assert w2["k3_min_even_verified"] is True
    assert w2["k3_min_brown_invariant_mod8"] == 6
    assert gl["isotropic_elements"] == [[0, 0], [0, 20]]
    assert gl["half_f_i10_disc_coords"] == [0, 20]
    assert gl["automatic_primitivity_proved"] is True
    assert gl["g_k3_det"] == -1
    assert gl["g_k3_all_even"] is True
    assert abs(Fraction(gl["det_h22"])) == Fraction(1, 80)
    assert gl["four_orthogonal_norm_minus2_gram"] == [
        [-2, 0, 0, 0],
        [0, -2, 0, 0],
        [0, 0, -2, 0],
        [0, 0, 0, -2],
    ]


def test_w3_w2_tadpole_and_rank_restoration() -> None:
    w3 = reproduce.load_strict_json(HERE / "results/w3_gauge_instanton_tadpole.json")
    assert Fraction(w3["w2_q_pfv_quotient"]) == Fraction(19)
    assert Fraction(w3["w2_case1_l_net_quotient"]) == Fraction(73, 2)
    assert Fraction(w3["w2_case1_headroom_quotient"]) == Fraction(35, 2)
    assert Fraction(w3["min_nonambient_flux_d3_quotient"]) == Fraction(4)
    assert Fraction(w3["net_margin_post_d7_quotient"]) == Fraction(27, 2)
    assert Fraction(w3["w2_two_shell_re_tau_exact"]) == Fraction(10)
    assert Fraction(w3["w2_re_tau_exact"]) == Fraction(1, 2)
    assert w3["r69_delta_nonzero_rank"] == 73
    assert w3["r69_rigid_e3_zero_chiral_count"] == 58
    assert w3["r69_rigid_o7_zero_chiral_count"] == 15
    assert w3["visible_S_disjoint_from_d96"] is True
    assert w3["d_term_flat_entire_kahler_cone"] is True
    assert w3["diagnostic_2x2_control"]["clears_case1_tadpole"] is False


def test_w5_zero_import_and_lean_status() -> None:
    imports = audit_own_imports()
    assert "sympy" not in imports and "numpy" not in imports and "mpmath" not in imports
    zres = run_zero_import_verification()
    assert zres["zero_import_crosscheck_pass"] is True

    w5l = reproduce.load_strict_json(HERE / "results/w5_lean_status.json")
    assert w5l["pure_init_zero_imports"] is True
    assert w5l["lean_theorems_proved"] == 28
    assert w5l["zero_axiom_theorems"] >= 20
    assert w5l["lean_classical_choice_count"] == 0
    assert w5l["lean_sorry_count"] == 0
    assert w5l["lean_reduce_bool_count"] == 0
    assert w5l["lean_warnings"] == 0
    assert w5l["lean_live_mutations_total"] == 12
    assert w5l["lean_live_mutations_rejected"] == 12


def test_w6_hygiene_fonts_dpi_and_strict_json() -> None:
    cnt, hits = reproduce.count_banned_tokens(HERE)
    assert cnt == 0, f"Banned tokens found: {hits}"
    dpi = reproduce.check_png_dpi_300(HERE / "figures/b9_r69_nonambient_whitney_overview.png")
    assert dpi == 300
    fonts = reproduce.check_pdf_arial_only(HERE / "figures/b9_r69_nonambient_whitney_overview.pdf")
    assert all("Arial" in f for f in fonts)


def test_amend01_verdict_guarded_negative_guards() -> None:
    gate = reproduce.load_strict_json(HERE / "design_gate.json")
    amend = reproduce.load_strict_json(HERE / "design_gate_amendment_01.json")
    handoff = reproduce.load_strict_json(HERE / "wave25_handoff.json")
    base_summary = handoff["summary"]

    # Baseline passes
    assert (
        evaluate_guarded_verdict(base_summary, gate, amend)["verdict"]
        == "WHITNEY_FORCED_FACTORIZED_NONAMBIENT_ONLY_CONDITIONAL"
    )

    # Wrong 2-shell Re(tau) rejected (flipped from Task-0: "1/2" as seed is rejected)
    s = copy.deepcopy(base_summary)
    s["W3_gauge_instanton_tadpole"]["w2_two_shell_re_tau_exact"] = "1/2"
    assert evaluate_guarded_verdict(s, gate, amend)["verdict"] == "INCONCLUSIVE_OPEN"

    # Superseded misnamed Task-0 witness label rejected
    s = copy.deepcopy(base_summary)
    s["W3_gauge_instanton_tadpole"]["w2_canonical_witness_label"] = (
        "KS_74_4_28_w2_same_sign_Re_tau_half"
    )
    assert evaluate_guarded_verdict(s, gate, amend)["verdict"] == "INCONCLUSIVE_OPEN"

    # Wrong solved 5-shell or covariant Re(tau) rejected
    s = copy.deepcopy(base_summary)
    s["W3_gauge_instanton_tadpole"]["w2_five_shell_tau_re"] = 0.5
    assert evaluate_guarded_verdict(s, gate, amend)["verdict"] == "INCONCLUSIVE_OPEN"
    s = copy.deepcopy(base_summary)
    s["W3_gauge_instanton_tadpole"]["w2_covariant_DW_tau_re"] = 0.5
    assert evaluate_guarded_verdict(s, gate, amend)["verdict"] == "INCONCLUSIVE_OPEN"

    # Extra isotropic element breaks automatic primitivity -> rejected
    s = copy.deepcopy(base_summary)
    s["W2_nikulin_lattice"]["isotropic_elements_count"] = 4
    assert evaluate_guarded_verdict(s, gate, amend)["verdict"] == "INCONCLUSIVE_OPEN"

    # Corrupted 4-flux Gram rejected
    s = copy.deepcopy(base_summary)
    s["W2_nikulin_lattice"]["four_orthogonal_norm_minus2_gram"][0][1] = 2
    assert evaluate_guarded_verdict(s, gate, amend)["verdict"] == "INCONCLUSIVE_OPEN"


def test_exhaustive_every_leaf_handoff_tamper_rejected(tmp_path: Path) -> None:
    """100% exhaustive live tamper test: mutating ANY primitive leaf of wave25_handoff.json fails."""
    lane_copy = _copy_lane_for_tamper(tmp_path)
    # Sanity check unmodified copy passes
    reproduce.run_check(lane_copy, run_zero_import=False)

    handoff_path = lane_copy / "wave25_handoff.json"
    orig = reproduce.load_strict_json(handoff_path)
    leaves = _iter_primitive_leaf_paths(orig)
    assert len(leaves) >= 100

    for path in leaves:
        mutated = copy.deepcopy(orig)
        _mutate_leaf(mutated, path)
        handoff_path.write_text(
            json.dumps(mutated, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        with pytest.raises(ValueError):
            reproduce.run_check(lane_copy, run_zero_import=False)

    # Restore valid handoff and confirm copy passes again
    handoff_path.write_text(
        json.dumps(orig, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    reproduce.run_check(lane_copy, run_zero_import=False)


def test_all_six_pinned_inputs_and_task0_tamper_rejected(tmp_path: Path) -> None:
    """Tampering any of the 6 pinned inputs, frozen Task-0 files, or AMEND01 must fail closed."""
    lane_copy = _copy_lane_for_tamper(tmp_path)
    gate = reproduce.load_strict_json(lane_copy / "design_gate.json")

    targets = [
        lane_copy / spec["vendored_path"] for spec in gate["pinned_inputs"].values()
    ] + [
        lane_copy / "design_gate.json",
        lane_copy / "verdict.py",
        lane_copy / "test_gate.py",
        lane_copy / "design_gate_amendment_01.json",
        lane_copy / "verdict_guarded.py",
        lane_copy / "lean/B9R69Cert.lean",
    ]
    assert len(targets) == 12

    for tpath in targets:
        orig_bytes = tpath.read_bytes()
        tpath.write_bytes(orig_bytes + b" ")
        with pytest.raises(ValueError):
            reproduce.run_check(lane_copy, run_zero_import=False)
        tpath.write_bytes(orig_bytes)

    reproduce.run_check(lane_copy, run_zero_import=True)


def test_coherent_results_plus_handoff_tamper_rejected(tmp_path: Path) -> None:
    """Coherent multi-file tamper (editing BOTH results/w*.json AND wave25_handoff.json + SHAs)
    must be rejected by reproduce.run_check(..., run_zero_import=True), closing #9394-class attacks.
    """
    lane_copy = _copy_lane_for_tamper(tmp_path)
    reproduce.run_check(lane_copy, run_zero_import=True)

    def _apply_coherent(res_rel: str, mutate_res_fn: Any) -> None:
        res_path = lane_copy / res_rel
        orig_res = res_path.read_bytes()
        orig_ho = (lane_copy / "wave25_handoff.json").read_bytes()
        try:
            data = reproduce.load_strict_json(res_path)
            mutate_res_fn(data)
            res_path.write_text(
                json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n",
                encoding="utf-8",
            )
            # Reconstruct a coherent wave25_handoff.json matching the tampered result + its SHA!
            coherently_rebuilt = reproduce.build_summary_and_handoff(lane_copy)
            (lane_copy / "wave25_handoff.json").write_text(
                json.dumps(coherently_rebuilt, indent=2, sort_keys=True, allow_nan=False)
                + "\n",
                encoding="utf-8",
            )
            with pytest.raises(ValueError):
                reproduce.run_check(lane_copy, run_zero_import=True)
        finally:
            res_path.write_bytes(orig_res)
            (lane_copy / "wave25_handoff.json").write_bytes(orig_ho)

    # 1. Coherent attack on W1 R69 h0 count (9 -> 25)
    _apply_coherent(
        "results/w1_whitney_cox_ring.json",
        lambda d: d["r69_d96_h0_counts"].__setitem__("8", 25),
    )
    # 2. Coherent attack fabricating an off-polytope ray point in W1 Farkas support
    _apply_coherent(
        "results/w1_whitney_cox_ring.json",
        lambda d: d["cox_ring_r69"]["farkas_bounds"]["m0_hi"]["support"][0].__setitem__(
            2, [-1, 0, 0, 99]
        ),
    )
    # 3. Coherent attack on W2 K3 Gram entry
    _apply_coherent(
        "results/w2_nikulin_k3_gluing.json",
        lambda d: d["k3_min_gram_12x12"][0].__setitem__(0, -4),
    )
    # 4. Coherent attack on W3 pinned w[2] g_s
    _apply_coherent(
        "results/w3_gauge_instanton_tadpole.json",
        lambda d: d["flux_witness_pinned_from_xb6b"].__setitem__("five_shell_gs", 0.05),
    )
    # 5. Coherent attack on W4 KS_106 K3-E3 count (19 -> 18)
    _apply_coherent(
        "results/w4_cross_geometry_controls.json",
        lambda d: d.__setitem__("ks106_k3_e3_count", 18),
    )
    # 6. Coherent attack inflating Lean theorem count (28 -> 30) in w5_lean_status.json
    _apply_coherent(
        "results/w5_lean_status.json",
        lambda d: d.__setitem__("lean_theorems_proved", 30),
    )

    reproduce.run_check(lane_copy, run_zero_import=True)
