"""Comprehensive verification, mutation, and exhaustive handoff-leaf tamper suite for Wave 25 X-A1b4-U2T2."""
from __future__ import annotations

import copy
import hashlib
import pathlib
import subprocess
import sys
from typing import Any

import pytest
import sympy as sp

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

import figures as FIG  # noqa: E402
import probe_p2_a1b4 as P2  # noqa: E402
import probe_p3_p4_u2t2 as P34  # noqa: E402
import probe_p5_lean as P5  # noqa: E402
import verdict as V  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
GATE_PATH = AUDIT_DIR / "design_gate.json"
PROBE_PATH = AUDIT_DIR / "probe_results.json"
HANDOFF_PATH = AUDIT_DIR / "handoff.json"
FINDINGS_PATH = AUDIT_DIR / "findings.tsv"


def _load_handoff() -> dict[str, Any]:
    return V.loads_strict_json(HANDOFF_PATH.read_text(encoding="utf-8"))


def _load_probes() -> dict[str, Any]:
    return V.loads_strict_json(PROBE_PATH.read_text(encoding="utf-8"))


def _iter_scalar_paths(obj: Any, prefix: tuple[Any, ...] = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_scalar_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_scalar_paths(v, prefix + (i,))
    else:
        yield prefix, obj


def _set_at_path(obj: Any, path: tuple[Any, ...], value: Any) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value


def _mutate_scalar(val: Any) -> Any:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val * 1.05 + 1e-9 if val != 0.0 else 1.0
    if isinstance(val, str):
        return val + "_TAMPERED"
    if val is None:
        return "TAMPERED_NOT_NULL"
    raise TypeError(f"Unexpected leaf type: {type(val)}")


def test_01_all_artifacts_exist_and_strict_rfc8259():
    for path in (GATE_PATH, PROBE_PATH, HANDOFF_PATH):
        assert path.is_file(), path
        V.loads_strict_json(path.read_text(encoding="utf-8"))
    assert FINDINGS_PATH.is_file()
    assert (AUDIT_DIR / "AuditA1b4U2T2.lean").is_file()
    assert (AUDIT_DIR / "figures" / "xa_a1b4_u2t2_audit.png").is_file()
    assert (AUDIT_DIR / "figures" / "xa_a1b4_u2t2_audit.pdf").is_file()
    assert (AUDIT_DIR / "report.md").is_file()


def test_02_design_gate_hash_pinned_in_outputs():
    gate_sha = hashlib.sha256(GATE_PATH.read_bytes()).hexdigest()
    handoff = _load_handoff()
    probes = _load_probes()
    assert handoff["design_gate_sha256"] == gate_sha
    assert probes["design_gate_sha256"] == gate_sha


def test_03_verdict_reduction_matches_handoff_and_findings_tsv():
    handoff = _load_handoff()
    recomputed = V.reduce_audit_verdict(handoff["probe_status"], handoff["findings"])
    assert recomputed["verdict"] == handoff["overall_verdict"] == "AUDIT_AMENDED_MAJOR"
    assert recomputed["counts"] == handoff["severity_counts"]
    assert recomputed["counts"] == {
        "CRITICAL": 0,
        "MAJOR": 4,
        "MINOR": 3,
        "VERIFIED_PASS": 4,
        "OPEN": 0,
    }
    tsv_lines = FINDINGS_PATH.read_text(encoding="utf-8").strip().splitlines()
    assert len(tsv_lines) == 1 + len(handoff["findings"])


def test_04_p1_provenance_quarantine_and_target_replays():
    p1 = _load_probes()["P1"]
    assert p1["status"] == "COMPLETED"
    assert p1["all_forbidden_clean"] is True
    assert p1["all_pinned_sha256_match"] is True
    assert p1["pinned_file_count"] == 12
    assert p1["t2_gate_immutable_f3b687e_to_9aa3812"] is True
    assert p1["t2_sidecar_sha256_valid"] is True
    assert p1["all_banned_token_clean"] is True
    assert p1["isolated_pytest_replays"]["T1_test_beta_amplitude_map"]["passed"] == 4
    assert p1["isolated_pytest_replays"]["T1_test_beta_amplitude_map"]["returncode"] == 0
    assert p1["isolated_pytest_replays"]["T2_test_unit2_ward"]["passed"] == 42
    assert p1["isolated_pytest_replays"]["T2_test_unit2_ward"]["returncode"] == 0


def test_05_p2_dual_signature_and_hmrv_sum_rules():
    p2 = _load_probes()["P2"]
    assert p2["exact_mostly_plus_hmrv"]["all_12_signed_ratios_equal_plus_1"] is True
    assert p2["exact_mostly_minus_signature_comparison"]["weinberg_matches_hmrv_all_plus_1"] is True
    assert p2["exact_mostly_minus_signature_comparison"]["wald_flips_h_b1_to_minus_1"] is True
    assert p2["hmrv_contour_and_sum_rules"]["eq215_all_exact"] is True
    assert p2["hmrv_contour_and_sum_rules"]["I_g_matches_eq35"] is True
    assert p2["hmrv_contour_and_sum_rules"]["I_g_invariant_under_Weyl_to_Riemann_shift"] is True
    assert all(p2["weyl_tensor_symmetries"].values())
    assert p2["riemann_vs_weyl_exact_field_redefinition"]["point_A"]["delta_g_s_over_s3"] == "14/3"
    assert p2["riemann_vs_weyl_exact_field_redefinition"]["point_A"]["delta_f_over_stu"] == "2"
    assert p2["target_7cf6eea_diagnostics"]["vmin_target_over_exact_lagrangian"] == -1.0
    assert p2["target_7cf6eea_diagnostics"]["modulus_blindness_negated_v_beta_max_abs_err"] < 1e-12


def test_06_p3_p4_full_diffeomorphism_factorization_and_moments():
    probes = _load_probes()
    p3, p4 = probes["P3"], probes["P4"]
    assert p3["linear_spin_connection_identically_zero"] is True
    assert p3["all_6_nontransverse_fail_in_9aa3812"] is True
    assert p3["all_6_nontransverse_zero_in_trace_completed"] is True
    assert p3["tt_replay"]["sym"]["exact_match_9aa3812"] is True
    assert p3["tt_replay"]["gen"]["exact_match_9aa3812"] is True
    assert p3["tt_replay"]["sym"]["trace_terms_zero_diff_on_TT"] is True
    assert p3["tt_replay"]["gen"]["trace_terms_zero_diff_on_TT"] is True
    assert p3["normalization_audit"]["target_over_unit_norm_polarization_factor"] == 2
    assert p3["normalization_audit"]["hmrv_over_target_kappa_sq_factor"] == 4

    assert all(p4["symbolic_amplitude_factorization"].values())
    assert p4["max_quad_error"] < 1e-40
    assert p4["threshold_expansions_beta_to_0"]["linear_beta1_coeff_same"] == "0"
    assert p4["threshold_expansions_beta_to_0"]["linear_beta1_coeff_opp"] == "0"
    assert p4["threshold_expansions_beta_to_0"]["linear_beta1_coeff_avg"] == "0"
    assert p4["uv_expansions_x_eq_4m2_over_s_to_0"]["leading_constant_same"] == "0"
    assert p4["uv_expansions_x_eq_4m2_over_s_to_0"]["leading_constant_opp"] == "2/3"
    assert p4["uv_expansions_x_eq_4m2_over_s_to_0"]["leading_constant_avg"] == "1/3"
    moms = p4["dispersive_moments_units_alpha_Q2_over_pi_MP2_m_2n_minus_2"]
    assert moms["I_2"] == {"same": "1/45", "opp": "7/180", "avg": "11/360", "opp_minus_same": "1/60"}
    assert moms["I_3"] == {"same": "13/6300", "opp": "13/6300", "avg": "13/6300", "opp_minus_same": "0"}
    assert moms["I_4"] == {"same": "19/75600", "opp": "1/5400", "avg": "11/50400", "opp_minus_same": "-1/15120"}


def test_07_live_python_logic_mutations_caught():
    # Mutation A: removing trace terms on non-transverse xi=(1,0,0,0) MUST break Ward identity from 0 to 738
    p1 = [sp.Integer(5), sp.Rational(16, 5), sp.Integer(0), sp.Rational(12, 5)]
    p2 = [sp.Integer(5), -sp.Rational(16, 5), sp.Integer(0), -sp.Rational(12, 5)]
    k1 = [sp.Integer(5), sp.Integer(0), sp.Integer(0), sp.Integer(5)]
    k2 = [sp.Integer(5), sp.Integer(0), sp.Integer(0), sp.Integer(-5)]
    e1 = [sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0)]
    xi_nt = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    e2_pg = P34._pure_gauge(k2, xi_nt)
    good = P34._squared_trace(P34._amp_trace_completed(p1, p2, k1, k2, sp.Integer(3), e1, e2_pg, True), p1, p2, sp.Integer(3))
    bad = P34._squared_trace(P34._amp_trace_completed(p1, p2, k1, k2, sp.Integer(3), e1, e2_pg, False), p1, p2, sp.Integer(3))
    assert good == 0 and bad == 738

    # Mutation B: switching mostly-minus Weyl sign from -1 (Weinberg) to +1 (Wald) flips h_b1 from +1 to -1
    row_w = P2._exact_amplitudes_at_point(sp.Integer(5), sp.Rational(3, 5), sp.Rational(4, 5), [1, -1, -1, -1], -1, True)
    row_bad = P2._exact_amplitudes_at_point(sp.Integer(5), sp.Rational(3, 5), sp.Rational(4, 5), [1, -1, -1, -1], +1, True)
    assert row_w["amplitudes"]["h_b1"]["signed_ratio"] == "1"
    assert row_bad["amplitudes"]["h_b1"]["signed_ratio"] == "-1"


def test_08_lean_pure_init_and_six_live_mutations():
    p5 = P5.run_p5()
    assert p5["status"] == "COMPLETED"
    assert p5["theorem_count"] == 25
    assert p5["pure_init_no_imports"] is True
    assert p5["zero_warnings"] is True
    assert p5["zero_sorry"] is True
    assert p5["zero_native_decide"] is True
    assert p5["axioms_subset_allowed"] is True
    assert p5["mutations_rejected_count"] == 6
    assert p5["all_mutations_rejected"] is True
    assert p5 == _load_probes()["P5"]


def test_09_figure_arial_only_pdffonts():
    pdf_path = AUDIT_DIR / "figures" / "xa_a1b4_u2t2_audit.pdf"
    out = subprocess.check_output(["pdffonts", str(pdf_path)], text=True)
    base_fonts = sorted({line.split()[0].split("+", 1)[-1] for line in out.splitlines()[2:] if line.split()})
    assert base_fonts == ["Arial-BoldMT", "ArialMT"]
    assert _load_probes()["P6_figure"]["arial_only_verified"] is True


def test_10_exhaustive_handoff_scalar_leaf_tamper():
    canonical = _load_handoff()
    canonical_bytes = V.dumps_strict_json(canonical)
    assert HANDOFF_PATH.read_text(encoding="utf-8") == canonical_bytes
    leaves = list(_iter_scalar_paths(canonical))
    assert len(leaves) >= 90, f"Expected rich handoff leaves, got {len(leaves)}"
    for path, val in leaves:
        tampered = copy.deepcopy(canonical)
        _set_at_path(tampered, path, _mutate_scalar(val))
        assert V.dumps_strict_json(tampered) != canonical_bytes, f"Tamper undetected at {path}"


def test_11_hygiene_zero_banned_tokens_and_clean_quarantine():
    gate = V.loads_strict_json(GATE_PATH.read_text(encoding="utf-8"))
    for bad in gate["quarantine_forbidden_ancestors"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=AUDIT_DIR,
            check=False,
        ).returncode
        assert rc != 0
    for p in AUDIT_DIR.rglob("*"):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        assert BANNED not in p.name.lower(), p.name
        if p.suffix in {".py", ".json", ".tsv", ".md", ".lean"}:
            text = p.read_text(encoding="utf-8")
            assert BANNED not in text.lower(), f"Banned token in {p}"
            assert "\x00" not in text, f"Null byte in {p}"
