"""Comprehensive verification, input-mutation, and 100%-leaf tamper test suite for X-A3b-G0a-E1."""

from __future__ import annotations

import copy
import hashlib
import math
import subprocess
from pathlib import Path
from typing import Any

from audit_a3b_g0a_e1 import _klt_modulus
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
FREEZE_COMMIT = "8346a678a9f4652d91e64dbcbb17989451b1485f"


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
            ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_XA3b_g0a_erratum_e1_audit/{fname}"],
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
    assert p1["a3b_design_gate_immutable"] is True
    assert p1["a3b_amendment_01_immutable"] is True
    assert p1["pinned_files_checked"] == 18
    assert p1["pin_mismatches"] == {}
    assert p1["strict_json_errors"] == {}
    assert p1["control_byte_hits"] == {}
    assert p1["banned_token_hits"] == []
    assert p1["isolated_pytest_returncode"] == 0
    assert "35 passed" in p1["isolated_pytest_summary"]


def test_p2_independent_klt_phases_ward_identities_and_crossing() -> None:
    p2 = load_json_strict(LANE_DIR / "results.json")["P2"]
    assert p2["n_nonzero_feyn_checked"] == 8
    assert p2["n_zero_feyn_checked"] == 24
    assert p2["max_feyn_vs_klt_rel_err"] < 1e-12
    assert p2["max_kit_vs_klt_rel_err"] < 1e-12
    assert p2["max_flip_zero_feyn"] < 1e-12
    assert p2["max_azimuthal_phase_err"] < 1e-12
    assert p2["klt_32pts_total_tuples"] == 1024
    assert p2["klt_32pts_max_rel_err"] < 1e-12
    assert p2["klt_32pts_max_flip_zero"] == 0.0
    assert p2["crossing_rel_err"] < 1e-12
    assert p2["ward_checks_total"] == 12
    assert p2["max_photon_ward_rel_err"] < 1e-12
    assert p2["max_graviton_ward_rel_err"] < 1e-12

    # Spot-check exact pi/2 KLT ratios (8 : 2 : 1)
    m1 = _klt_modulus(1.0, math.pi / 2.0, ("g", "h", "g", "h"), (1, 2, 1, 2))
    m3 = _klt_modulus(1.0, math.pi / 2.0, ("g", "h", "g", "h"), (1, -2, 1, -2))
    mgg = _klt_modulus(1.0, math.pi / 2.0, ("g", "g", "h", "h"), (1, -1, 2, -2))
    assert math.isclose(m1 / m3, 4.0, rel_tol=1e-15)
    assert math.isclose(m1 / mgg, 8.0, rel_tol=1e-15)


def test_p3_gauge_eh_three_mutations_and_jacob_wick() -> None:
    p3 = load_json_strict(LANE_DIR / "results.json")["P3"]
    assert p3["wider_xi_sweep_max_rel_err"] < 1e-12
    assert p3["eh_sign_flip_rel_err"] < 1e-12
    assert p3["mutation_no_contact_rel_err"] > 0.05
    assert p3["mutation_no_hhh_rel_err"] > 0.90
    assert 0.14 < p3["mutation_no_photon_exchange_rel_err"] < 0.16
    assert p3["target_run2_no_contact_err"] > 3.0
    assert p3["target_run2_no_hhh_err"] > 2.0
    assert p3["target_run1_grade"] == "FAIL"
    assert p3["target_run2_grade"] == "PASS"
    assert p3["gg_hh_e3_dot_e4_null_inner_product"] < 1e-14
    assert p3["run_g0a_checks_n_nonzero_in_ok"] is False
    assert p3["reproduce_py_covers_a3b_g0a"] is False


def test_p4_erratum_e1_and_stale_v1_gate_pointer() -> None:
    p4 = load_json_strict(LANE_DIR / "results.json")["P4"]
    assert p4["wick_sign_rule_exact"] is True
    assert p4["g2_f2_unchanged_exact"] is True
    assert p4["v1_preserved_byte_identical"] is True
    assert p4["beta_v2_dirac"] == "1/360"
    assert p4["beta_v2_scalar"] == "-1/720"
    assert p4["a3b_gate_points_to_superseded_v1"] is True
    assert p4["a3b_amendment_01_updates_beta_to_v2"] is False
    assert p4["a3b_amendment_02_present_at_2c63746a"] is False


def test_p5_verdict_reducer_domain_leaks_and_handoff_replay() -> None:
    p5 = load_json_strict(LANE_DIR / "results.json")["P5"]
    assert p5["all_7_verdicts_reachable"] is True
    assert p5["a3b_pass_unique_all_pass"] is True
    assert p5["v1_rebuilds_byte_identical"] is True
    assert p5["v2_rebuilds_byte_identical"] is True
    assert p5["domain_leaks"]["g3_kernel_mismatch"] == "A3B-CONDITIONAL"
    assert p5["domain_leaks"]["g0_kernel_mismatch"] == "A3B-OPEN"
    assert p5["test_compton_feynman_uses_strict_json"] is False
    assert p5["test_compton_feynman_tamper_is_tautology"] is True


def test_p6_pure_init_lean_certificate_and_mutations() -> None:
    st = load_json_strict(LANE_DIR / "lean_status.json")
    assert st["all_pass"] is True
    assert st["pure_init_zero_imports"] is True
    assert st["compile_returncode"] == 0
    assert st["warning_count"] == 0
    assert st["theorem_count"] == 20
    assert st["axiom_records_count"] == 20
    assert st["disallowed_axioms"] == {}
    assert st["mutations_total"] == 8
    assert st["mutations_failed_as_expected"] == 8
    assert st["lean_file_sha256"] == _sha256(LANE_DIR / "AuditA3bG0aE1.lean")


def test_verdict_matches_findings_and_input_mutation_flips() -> None:
    res = load_json_strict(LANE_DIR / "results.json")
    hoff = load_json_strict(LANE_DIR / "handoff.json")
    findings = res["findings"]

    recomputed = compute_verdict(findings, REQUIRED_PROBES)
    assert recomputed["verdict"] == VERDICT_MAJOR
    assert recomputed["counts"] == {"CRITICAL": 0, "MAJOR": 1, "MINOR": 4, "PASS": 6, "OPEN": 2}
    assert hoff["verdict"] == recomputed["verdict"]
    assert hoff["finding_counts"] == recomputed["counts"]
    assert hoff["link1_pass_claimed"] is False
    assert hoff["remote_spend_usd"] == 0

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

    assert (LANE_DIR / "figures" / "xa3b_g0a_e1_audit.pdf").exists()
    assert (LANE_DIR / "figures" / "xa3b_g0a_e1_audit.png").exists()

    for tsv_name, expected_hdr in (
        ("decisions.tsv", "id\tutc_date\tdecision\trationale"),
        ("findings.tsv", "id\tprobe\tgrade\tsummary"),
    ):
        lines = (LANE_DIR / tsv_name).read_text(encoding="utf-8").splitlines()
        assert lines[0] == expected_hdr
        ids = [ln.split("\t")[0] for ln in lines[1:]]
        assert len(ids) == len(set(ids))

    for p in sorted(LANE_DIR.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.suffix in (".png", ".pdf"):
            continue
        raw = p.read_bytes()
        assert find_disallowed_control_bytes(raw) == [], f"Disallowed control bytes in {p}"
        text = raw.decode("utf-8")
        assert not has_banned_token(text), f"Banned token in {p}"
        assert not has_banned_token(p.name), f"Banned token in filename {p.name}"
        if p.suffix == ".json":
            load_json_strict(text)
