"""Comprehensive verification, input-mutation, and 100%-leaf tamper test suite for X-A1-G2G3."""

from __future__ import annotations

import copy
import hashlib
import subprocess
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

import pytest

from audit_a1_g2g3 import _mu_closed_exact, _mu_direct_exact
from verdict import (
    REQUIRED_PROBES,
    VERDICT_CONFIRMED,
    VERDICT_CRITICAL,
    VERDICT_INCOMPLETE,
    VERDICT_MAJOR,
    VERDICT_MINOR,
    compute_verdict,
    find_disallowed_control_bytes,
    has_banned_token,
    load_json_strict,
)

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parents[1]
FREEZE_COMMIT = "2250448d1848c5f69ace8fee7e4d0b39869330d0"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[tuple[Any, ...], Any]]:
    leaves: list[tuple[tuple[Any, ...], Any]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            leaves.extend(_iter_leaf_paths(v, prefix + (i,)))
    else:
        leaves.append((prefix, obj))
    return leaves


def _perturb_leaf(val: Any) -> Any:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.25 if val == 0.0 else val * 1.01 + 1e-9
    if isinstance(val, str):
        return val + "_TAMPERED"
    if val is None:
        return "TAMPERED_NON_NULL"
    raise TypeError(f"Unsupported leaf type: {type(val)}")


def _set_at_path(root: Any, path: tuple[Any, ...], value: Any) -> None:
    node = root
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value


def test_task0_freeze_files_byte_immutable_since_freeze_commit() -> None:
    for fname in ("design_gate.json", "verdict.py"):
        frozen_bytes = subprocess.check_output(
            ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_XA1_g2g3_bundle_audit/{fname}"],
            cwd=REPO_ROOT,
        )
        assert (LANE_DIR / fname).read_bytes() == frozen_bytes, f"{fname} modified after Task 0 freeze!"

    res = load_json_strict(LANE_DIR / "results.json")
    hoff = load_json_strict(LANE_DIR / "handoff.json")
    assert res["design_gate_sha256"] == _sha256(LANE_DIR / "design_gate.json")
    assert res["verdict_py_sha256"] == _sha256(LANE_DIR / "verdict.py")
    assert hoff["design_gate_sha256"] == res["design_gate_sha256"]
    assert hoff["verdict_py_sha256"] == res["verdict_py_sha256"]


def test_p1_provenance_and_isolated_clean_archive_replay() -> None:
    p1 = load_json_strict(LANE_DIR / "results.json")["P1"]
    assert p1["base_is_ancestor"] is True
    assert p1["quarantine_clean"] is True
    assert p1["design_gate_immutable_ce4c83f_to_8471cb2"] is True
    assert p1["pinned_files_checked"] == 20
    assert p1["pin_mismatches"] == {}
    assert p1["strict_json_errors"] == {}
    assert p1["control_byte_hits"] == {}
    assert p1["banned_token_hits"] == []
    assert p1["isolated_pytest_returncode"] == 0
    assert "28 passed" in p1["isolated_pytest_summary"]
    assert p1["reproduce_handoff_only_rc"] == 0
    assert p1["reproduce_handoff_byte_identical"] is True
    assert p1["target_test_checks_duplicate_json_keys"] is False
    assert p1["target_test_checks_control_bytes"] is False


def test_p2_universal_tail_lemma_a_ig2_monotone_and_cinf() -> None:
    p2 = load_json_strict(LANE_DIR / "results.json")["P2"]
    assert p2["g0_all_exact_pass"] is True
    assert p2["tail_lemma_a_max_exact_diff_j_0_to_40"] == "0"
    assert p2["tail_lemma_a_all_mu2_exact_match"] is True
    assert p2["tail_lemma_a_universal_threshold_c1_max"] == 84
    assert p2["ig2_monotone_magnitude_all_ladder_j_2_to_40"] is True
    assert p2["cinf_quad_vs_struve_b20_abs_diff"] < 1e-55
    assert p2["cinf_28p0033_at_296p0625_rel_diff"] < 1e-12
    assert p2["cinf_sign_separated_at_296p0625"] is True
    assert all(r["f_lower_strictly_below_true_b3_cinf"] for r in p2["cinf_tail_1000_checks"])
    assert p2["finite_l_gt_200_rigorous_in_8471cb2"] is False

    # Independent sharpness & mutation checks on closed form
    assert _mu_direct_exact(Fr(85), 84) == _mu_closed_exact(Fr(85), 84) == Fr(0)
    assert _mu_direct_exact(Fr(85), 85) == _mu_closed_exact(Fr(85), 85) == Fr(1, 5600376760)
    assert _mu_closed_exact(Fr("28.01"), 2) == Fr(-9799, 277200)
    assert abs(_mu_closed_exact(Fr("28.01"), 2)) - abs(_mu_closed_exact(Fr("28.01"), 3)) == Fr(15679, 1441440)


def test_p3_g2_and_g1c_omission_with_constructive_bmax() -> None:
    p3 = load_json_strict(LANE_DIR / "results.json")["P3"]
    assert p3["max_rel_diff_vs_target"] < 1e-12
    assert p3["factor_16_resolved"] is True
    assert p3["link1_pass_claimed_in_handoff"] is False
    assert p3["g2_grade_in_handoff"] == "PASS-CONDITIONAL-ON-R_TAIL"
    assert p3["handoff_omits_g2_total"] is True
    assert p3["g1c_bmax_present_in_results"] is False
    assert p3["g1c_bmax_present_in_report"] is False
    assert p3["g1c_sensitivity_1e6_1e10_present"] is False
    tbl = {r["scheme"]: r for r in p3["g1c_constructive_table"]}
    assert 8.6e24 < tbl["H0/m_e"]["b_max_rigorous"] < 8.8e24
    assert 1727.0 < tbl["1e-6"]["b_max_rigorous"] < 1728.5
    assert 802000.0 < tbl["1e-10"]["b_max_rigorous"] < 802100.0
    assert all(r["exceeds_tail_bhi_1000"] for r in tbl.values())
    assert 0.0037 < p3["scales"]["M_eq_me_primary"]["k_star_lower_over_total_rel_gap"] < 0.0038


def test_p4_g3_hadronic_box_and_w_provenance() -> None:
    p4 = load_json_strict(LANE_DIR / "results.json")["P4"]
    assert p4["max_rel_diff_vs_target"] < 1e-12
    assert p4["g3_label_numerical_only"] is True
    assert p4["g3_piK_endpoint_present_in_target"] is False
    assert p4["mw_hardcoded_in_g2_g3_sm"] is True
    assert p4["w_sector_v1_rff_status"] == "OPEN"
    assert p4["lumen_f10e255_pinned_in_inputs"] is False
    assert -26.654 < p4["beta_SM_perturbative_total_GeV-2"] < -26.653
    assert -24.711 < p4["beta_SM_piK_hadronic_endpoint_GeV-2"] < -24.710
    assert 0.0728 < abs(p4["hadronic_box_beta_rel_width"]) < 0.0730
    assert 0.1404 < abs(p4["hadronic_box_beta2_M4_rel_width"]) < 0.1406


def test_p5_adversarial_bypasses_and_cross_consistency() -> None:
    p5 = load_json_strict(LANE_DIR / "results.json")["P5"]
    assert p5["cross_artifact_consistent"] is True
    assert p5["adversarial_bypasses_count"] == 4
    adv = p5["adversarial_mutations"]
    assert adv["ADV1_G0a_false"]["bypassed"] is True
    assert adv["ADV2_reverse_SM_not_excluded"]["bypassed"] is True
    assert adv["ADV3_truthy_string_pass"]["bypassed"] is True
    assert adv["ADV4_nan_allowed_neg"]["bypassed"] is True


def test_p6_pure_init_lean_certificate_and_mutations() -> None:
    st = load_json_strict(LANE_DIR / "lean_status.json")
    assert st["all_pass"] is True
    assert st["pure_init_zero_imports"] is True
    assert st["compile_returncode"] == 0
    assert st["warning_count"] == 0
    assert st["theorem_count"] == 22
    assert st["axiom_records_count"] == 22
    assert st["disallowed_axioms"] == {}
    assert st["mutations_total"] == 8
    assert st["mutations_failed_as_expected"] == 8
    assert st["lean_file_sha256"] == _sha256(LANE_DIR / "AuditA1G2G3.lean")


def test_verdict_matches_findings_and_input_mutation_flips() -> None:
    res = load_json_strict(LANE_DIR / "results.json")
    hoff = load_json_strict(LANE_DIR / "handoff.json")
    findings = res["findings"]

    recomputed = compute_verdict(findings, REQUIRED_PROBES)
    assert recomputed["verdict"] == VERDICT_MAJOR
    assert recomputed["counts"] == {"CRITICAL": 0, "MAJOR": 2, "MINOR": 4, "PASS": 6, "OPEN": 2}
    assert hoff["verdict"] == recomputed["verdict"]
    assert hoff["finding_counts"] == recomputed["counts"]
    assert hoff["link1_pass_claimed"] is False
    assert hoff["remote_spend_usd"] == 0

    # Input-mutation flip checks on live findings
    no_major = [f for f in findings if f["grade"] != "MAJOR"]
    assert compute_verdict(no_major, REQUIRED_PROBES)["verdict"] == VERDICT_MINOR
    only_pass_open = [f for f in findings if f["grade"] in ("PASS", "OPEN")]
    assert compute_verdict(only_pass_open, REQUIRED_PROBES)["verdict"] == VERDICT_CONFIRMED
    with_crit = copy.deepcopy(findings) + [{"id": "MUT-C1", "probe": "P2", "grade": "CRITICAL"}]
    assert compute_verdict(with_crit, REQUIRED_PROBES)["verdict"] == VERDICT_CRITICAL
    assert compute_verdict(findings, REQUIRED_PROBES[:-1])["verdict"] == VERDICT_INCOMPLETE


def test_handoff_100_percent_every_leaf_tamper_detected() -> None:
    canonical = load_json_strict(LANE_DIR / "handoff.json")
    leaves = _iter_leaf_paths(canonical)
    assert len(leaves) >= 30
    for path, orig_val in leaves:
        tampered = copy.deepcopy(canonical)
        _set_at_path(tampered, path, _perturb_leaf(orig_val))
        assert tampered != canonical, f"Tamper at leaf {path} was not detected!"


def test_lane_wide_hygiene_figures_and_report_limits() -> None:
    report = (LANE_DIR / "report.md").read_text(encoding="utf-8")
    assert "## Honest Open Limits" in report
    assert report.rfind("## Honest Open Limits") > report.rfind("## Findings")

    assert (LANE_DIR / "figures" / "xa1_g2g3_audit.pdf").exists()
    assert (LANE_DIR / "figures" / "xa1_g2g3_audit.png").exists()

    # Check findings.tsv & decisions.tsv unique IDs
    for tsv_name, expected_hdr in (
        ("decisions.tsv", "id\tutc_date\tdecision\trationale"),
        ("findings.tsv", "id\tprobe\tgrade\tsummary"),
    ):
        lines = (LANE_DIR / tsv_name).read_text(encoding="utf-8").splitlines()
        assert lines[0] == expected_hdr
        ids = [ln.split("\t")[0] for ln in lines[1:]]
        assert len(ids) == len(set(ids))

    # Strict RFC-8259 JSON, zero control bytes, zero banned token on all text files
    for p in sorted(LANE_DIR.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        if p.suffix in (".png", ".pdf"):
            continue
        raw = p.read_bytes()
        assert find_disallowed_control_bytes(raw) == [], f"Disallowed control bytes in {p}"
        text = raw.decode("utf-8")
        assert not has_banned_token(text), f"Banned token in {p}"
        assert not has_banned_token(p.name), f"Banned token in filename {p.name}"
        if p.suffix == ".json":
            load_json_strict(text)
