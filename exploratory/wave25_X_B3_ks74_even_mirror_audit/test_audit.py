"""Comprehensive verification, mutation, tamper, and hygiene test suite for X25-B3-KS74-MIRROR."""

from __future__ import annotations

import copy
import hashlib
import math
import re
from pathlib import Path

import pytest

from audit_verify import (
    FROZEN_AUDIT_GATE_SHA256,
    GATE_PATH,
    HANDOFF_PATH,
    SUMMARY_PATH,
    classify_audit_verdict,
    load_frozen_audit_gate,
    parse_strict_json,
)
from lean_verify import verify_lean
from make_figures import PDF_PATH, PNG_PATH, verify_pdf_fonts
from reproduce import canonical_bytes

ROOT = Path(__file__).resolve().parent


def _leaf_paths(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _leaf_paths(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _leaf_paths(v, path + (i,))
    else:
        yield path


def _get(obj, path):
    for p in path:
        obj = obj[p]
    return obj


def _set(obj, path, val):
    cur = obj
    for p in path[:-1]:
        cur = cur[p]
    cur[path[-1]] = val


def _mutate_leaf(val):
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return math.nextafter(val, math.inf)
    if isinstance(val, str):
        return val + "_tampered"
    return "tampered"


def test_01_frozen_gate_and_strict_json(tmp_path: Path):
    gate, sha = load_frozen_audit_gate()
    assert sha == FROZEN_AUDIT_GATE_SHA256
    assert gate["audit_id"] == "X25-B3-KS74-MIRROR"
    assert parse_strict_json(GATE_PATH.read_bytes()) == gate
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        parse_strict_json(b'{"x": NaN}')
    with pytest.raises(ValueError, match="Duplicate JSON"):
        parse_strict_json(b'{"x": 1, "x": 2}')
    tampered = tmp_path / "design_gate.json"
    tampered.write_bytes(GATE_PATH.read_bytes().replace(b"X25-B3-KS74-MIRROR", b"X25-B3-KS74-TAMPRD"))
    assert hashlib.sha256(tampered.read_bytes()).hexdigest() != FROZEN_AUDIT_GATE_SHA256


def test_02_dynamic_four_class_verdict_reachability():
    assert classify_audit_verdict(0, 0, 0) == "CONFIRMED-EXACT"
    assert classify_audit_verdict(0, 0, 2) == "CONFIRMED-WITH-MINOR-NOTES"
    assert classify_audit_verdict(0, 1, 0) == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert classify_audit_verdict(1, 0, 0) == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    with pytest.raises(ValueError):
        classify_audit_verdict(-1, 0, 0)
    with pytest.raises(ValueError):
        classify_audit_verdict(True, 0, 0)


def test_03_provenance_pins_isolated_replay_and_live_findings():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    prov = summary["provenance"]
    assert prov["baseline_ancestor_ok"] is True
    assert prov["quarantine_all_excluded"] is True
    assert prov["pinned_sha256_count"] == 14
    assert prov["all_14_pins_match"] is True
    assert prov["strict_json_all_pinned_ok"] is True
    assert prov["security_scan_hits"] == []
    assert prov["isolated_pytest_passed"] == 197
    assert prov["isolated_pytest_197_ok"] is True
    assert prov["target_ficap_lean_ok"] is True
    assert prov["f01_reproduce_offline_misses_mirror_tamper"] is True
    assert prov["f01_handoff_omits_mirror_pins"] is True
    assert prov["f02_strict_json_underflow_to_zero_accepted"] is True
    assert prov["f02_hessian_exported_matrix_only"] is True
    for f in summary["findings"]:
        assert f["verified"] is True, f"Finding {f['id']} not verified"


def test_04_exact_ks74_mirror_geometry_minimality_A3_and_monodromy():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    geom = summary["mirror_geometry_exact"]

    fans = geom["sl4z_and_fans"]
    assert fans["det_U"] == 1
    assert fans["mapped_rays_equal_target"] is True
    assert fans["source_cone_count"] == 15
    assert fans["target_cone_count"] == 16
    assert fans["shared_cone_count"] == 13
    assert fans["source_volume"] == 34 and fans["target_volume"] == 34
    assert fans["local_flip_volume_both_sides"] == [5, 5]
    assert fans["fan_circuit_exact_ok"] is True

    dual = geom["dual_polytope_and_involution"]
    assert dual["dual_vertices_count"] == 8
    assert dual["dual_lattice_point_count"] == 100
    assert dual["TM_squared_is_I"] is True
    assert dual["TM_det"] == -1
    assert dual["TN_equals_TM_transpose"] is True
    assert dual["fixed_monomial_count"] == 18
    assert dual["exchanged_pair_count"] == 41

    orb = geom["orbits_and_84_replay"]
    assert orb["source_orbits"] == 77 and orb["target_orbits"] == 81
    assert orb["shared_orbits"] == 74 and orb["union_orbits"] == 84
    assert orb["union_singular_orbits"] == 19
    assert orb["compulsory_singular_survivors_equal_M5"] is True
    assert orb["orbit_checks_total"] == 84
    assert orb["orbit_checks_mismatches"] == 0
    assert orb["label_counts_match_export"] is True

    m15 = geom["minimality_1_of_15_proof"]
    assert m15["bad_orbit_count_under_M5"] == 3
    assert m15["bad_orbit_ranks"] == [3, 4, 4]
    assert m15["bad_orbit_saturation_indices"] == [1, 1, 1]
    assert m15["remaining_fixed_candidates_count"] == 15
    assert m15["unique_1_of_15_proven"] is True
    assert m15["passing_candidates"] == [[-1, -1, -1, 0]]

    disc = geom["discriminant_and_A3_singularity"]
    assert disc["primitive_2cone_circuit"] == [8, -7, -7, 6]
    assert disc["circuit_product_exact"] == "782757789696/678223072849"
    assert disc["circuit_product_is_square_of_884736_over_823543"] is True
    assert disc["normal_exponents_m4_m5"] == {"m4": [4, 0], "m5": [0, 2]}
    assert disc["tangent_character_index"] == 4
    assert disc["log_hessian_derived_from_exponents"] == [[168, 168], [168, -56]]
    assert disc["log_hessian_det_derived"] == -37632
    assert disc["log_hessian_matches_export"] is True
    assert disc["simultaneous_T_equivariance_ratio_t_minus2"] is True
    assert disc["u1_corank1_quartic_orders_ok"] is True
    assert disc["all_A3_singularity_and_sign_branches_proven"] is True

    odd = geom["odd_mirror_lattice_and_monodromy"]
    assert odd["residual_lattice_snf_1_1_1_proven"] is True
    assert odd["resultant_at_plus_minus_8"] == 196644962304
    assert odd["c2_wr_s7_order"] == 645120
    assert odd["monodromy_resultant_and_factorization_proven"] is True


def test_05_lean_20_theorems_and_six_live_mutations():
    res = verify_lean(run_mutations=True)
    assert res["status"] == "PASS"
    assert res["pure_init"] is True
    assert res["theorem_count"] == 20
    assert res["warnings"] == 0
    assert res["sorry_count"] == 0
    assert res["admit_count"] == 0
    assert res["native_decide_count"] == 0
    assert set(res["axioms_used"]).issubset({"propext", "Classical.choice", "Quot.sound"})
    assert res["mutations_tested"] == 6
    assert res["mutations_killed"] == 6


def test_06_every_leaf_handoff_tamper_detection():
    handoff = parse_strict_json(HANDOFF_PATH.read_bytes())
    ref_bytes = canonical_bytes(handoff)
    summary_sha = hashlib.sha256(SUMMARY_PATH.read_bytes()).hexdigest()
    assert handoff["audit_gate_sha256"] == FROZEN_AUDIT_GATE_SHA256
    assert handoff["audit_summary_sha256"] == summary_sha
    assert handoff["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert handoff["counts"] == {"critical": 0, "major": 0, "minor": 2, "open": 2, "verified_pass": 8}

    leaves = list(_leaf_paths(handoff))
    assert len(leaves) >= 35
    for path in leaves:
        mutant = copy.deepcopy(handoff)
        _set(mutant, path, _mutate_leaf(_get(mutant, path)))
        assert canonical_bytes(mutant) != ref_bytes, f"Tamper undetected at {path}"


def test_07_figures_arial_only_and_security_hygiene():
    assert PNG_PATH.exists() and PNG_PATH.stat().st_size > 20000
    assert PDF_PATH.exists() and PDF_PATH.stat().st_size > 10000
    fonts = verify_pdf_fonts(PDF_PATH)
    assert all(f.split("+")[-1].startswith("Arial") for f in fonts)

    banned = "".join(chr(c) for c in (111, 114, 120))
    sec_pat = re.compile(
        r"HF_TOKEN|TINKER_API_KEY|WANDB_API_KEY|OPENAI_API_KEY|ANTHROPIC_API_KEY|GEMINI_API_KEY|launch\.json",
        re.I,
    )
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        if "__pycache__" in path.parts or path.suffix in {".png", ".pdf", ".pyc"}:
            continue
        raw = path.read_bytes()
        assert not any(
            (b < 32 and b not in (9, 10, 13)) or b == 127 for b in raw
        ), f"Forbidden control byte in {path.name}"
        text = raw.decode("utf-8")
        assert banned not in text.lower(), f"Banned token found in {path.name}"
        if path.name not in {"audit_verify.py", "test_audit.py"}:
            assert not sec_pat.search(text), f"Security pattern hit in {path.name}"
