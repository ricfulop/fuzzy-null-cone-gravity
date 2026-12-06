"""Gate validation and reconciled multi-corridor adversarial tests (Wave 25 E-Matrix, AMD-10)."""

from __future__ import annotations

from decimal import Decimal
import hashlib
import math
import pathlib
import shutil
import sys

import pytest

TRACK_DIR = pathlib.Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import classifier as clf  # noqa: E402

BANNED_TOKEN = chr(111) + chr(114) + chr(120)
TEXT_EXTENSIONS = {".json", ".py", ".md", ".tsv", ".lean"}
DISALLOWED_CONTROL_BYTES = set(range(0x00, 0x09)) | {0x0B, 0x0C} | set(range(0x0E, 0x20)) | {0x7F}


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache() -> None:
    yield
    for pycache in TRACK_DIR.rglob("__pycache__"):
        shutil.rmtree(pycache, ignore_errors=True)
    for pyc in TRACK_DIR.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)


def _all_non_gravity_compatible_corridors() -> dict[str, dict[str, object]]:
    """All 6 non-gravity corridors COMPATIBLE + real disjoint bounded-window gravity."""
    return {
        "proton_dim6_p_epio": clf.classify_proton_dim6(5.0e35, 1.0e36),
        "proton_dim5_p_Knu": clf.classify_proton_dim5(1.0e34, 5.0e34),
        "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(0.004, 0.010, None),
        "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(
            2.173e23, 2.173e23, 2.284e16, 2.284e16, True
        ),
        "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(0.05, 0.16),
        "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum("NO", 0.06, 0.08),
        "short_range_gravity_2d_box": clf.classify_short_range_gravity(
            5.0, 5.0, 20.0, 20.0, True, clf.LEE_CONSTRUCTION_ID, True
        ),
    }


def test_design_gate_schema_amd01_and_classifier_sha() -> None:
    gate_raw = (TRACK_DIR / "design_gate.json").read_text(encoding="utf-8")
    assert "1711.00859" not in gate_raw

    gate = clf.loads_strict_json(gate_raw)
    assert gate["schema_version"] == "wave25-E-link4-inverse-filter-matrix-gate/1"
    assert gate["track_id"] == "wave25_E_link4_inverse_filter_matrix"
    assert gate["owner"] == "@swift-voxel"
    assert set(gate["reconciled_corridors"].keys()) == set(clf.CORRIDOR_IDS)
    assert gate["compute_guardrails"]["remote_spend_usd"] == 0

    bhsr_arxiv = gate["reconciled_corridors"]["axiverse_fa_and_superradiance"]["arxiv"]
    for expected_id in ("2011.11646v2", "2412.03655v3", "2103.06812v2"):
        assert expected_id in bhsr_arxiv

    amd01 = gate["amendment_history"]["AMD-01"]
    assert amd01["prior_unit1_freeze"]["commit"] == "a80d946eae693e4b02bef430866f7cdac7bf180f"
    amd02 = gate["amendment_history"]["AMD-02"]
    assert amd02["prior_amd01_freeze"]["freeze_commit"] == "0db012925f78d90505f0713755f0ad5646c0e1a9"
    amd03 = gate["amendment_history"]["AMD-03"]
    assert amd03["prior_amd02_freeze"]["freeze_commit"] == "7806f3d063a9397885e31ef57f8900d0c2837dff"
    amd04 = gate["amendment_history"]["AMD-04"]
    assert amd04["prior_amd03_freeze"]["freeze_commit"] == "f22d8b78dafb33c7f224e7af4f5c48a9b08ebc74"
    amd05 = gate["amendment_history"]["AMD-05"]
    assert amd05["prior_amd04_freeze"]["freeze_commit"] == "cfb023211fdbb54e5c2a591b12b6de99d943c60c"
    amd06 = gate["amendment_history"]["AMD-06"]
    assert amd06["prior_amd05_freeze"]["freeze_commit"] == "4c69d61eb2ae1f89de3d799c8635864d8882a646"
    amd07 = gate["amendment_history"]["AMD-07"]
    assert amd07["prior_amd06_freeze"]["freeze_commit"] == "1cc8bc7158aee678df944f153c3df0b21b542bbf"
    amd08 = gate["amendment_history"]["AMD-08"]
    assert amd08["prior_amd07_freeze"]["freeze_commit"] == "e8927e35b80629b7fb5bd86c1c13a70ace5eeb42"
    amd09 = gate["amendment_history"]["AMD-09"]
    assert amd09["prior_amd08_freeze"]["freeze_commit"] == "d84efda90e1fc72621845edd8234569cda7f75aa"
    pins = amd09["upstream_pins"]
    assert pins["e_schema_v3318"]["commit"] == "4986069a1aeb6ec422316f3a780688db919adb35"
    assert pins["e_schema_v3318"]["validate_py_sha256"] == "1e13706618dc1f4a68dec30b1d88a61da517c286f944d9f8f42284726256949f"
    assert pins["e_schema_v3318"]["test_schema_py_sha256"] == "e3688f83e03a58fd35b41e4ba69b4c217d58916d38caf267fc9e82cad6b33a63"
    assert pins["e_schema_v3318"]["schema_json_sha256"] == "5586f74cf5917dc7b2fa5b3f548096fc9e27e68c753910a5534f4eb206732cb8"
    assert pins["e_cosmo_v29"]["design_gate_v2_9_sha256"] == "b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730"
    assert pins["b8b_d12_physical_only"]["synthetic_h4_excluded"] is True
    assert "4986069a" in gate["disjoint_scope_boundaries"]["e_schema_owned_by_swift_lumen"]

    amd10 = gate["amendment_history"]["AMD-10"]
    assert amd10["prior_amd09_freeze"]["final_commit"] == "b25dba1a0b2fd5417994b7dd32c51f0b6e69d91a"
    q4_r = amd10["q4_operator_ruling"]
    assert q4_r["question_id"] == "q4"
    assert q4_r["selected_option"] == "Adopt D3-25 (Recommended)"
    assert q4_r["slot_policy"] == clf.AXIVERSE_SLOT_POLICY_AMD10
    assert q4_r["raw_7887dd4_9_of_9_parity_preserved"] is True
    assert q4_r["triples_downgraded_out_of_125"] == 6
    assert q4_r["owner_fixtures_downgraded_out_of_9"] == [
        "bhsr_self_interaction_quenched_survives",
        "qcd_gut_scale_survives_dmradio_target",
    ]
    pins10 = amd10["upstream_pins"]
    assert pins10["e_cosmo_v29_slice1_complete"]["commit"] == "f1fa58d0605afe62f882b4a1925579abc10bcc01"
    assert pins10["e_cosmo_v29_slice1_complete"]["decision"] == "D124"
    assert (
        pins10["e_cosmo_v29_slice1_complete"]["reproduce_v2_slice1_sha256"]
        == "5a27c5fdc2f69b89c56847761122e9eae7223bd9d0043fccf502f72fc4a5d681"
    )
    assert pins10["e_cosmo_v29_slice1_complete"]["mutants_as_expected"] == 48
    assert pins10["e_cosmo_v29_slice1_complete"]["tests_passed"] == 408
    assert pins10["e_cosmo_v29_slice1_complete"]["open_in_slice_1_empty"] is True
    assert pins10["e_cosmo_v29_slice1_complete"]["d123_historical_commit"] == "5689ee78fe2b06ec203b7b4aef2df8c5fd7f2929"
    assert pins10["b8b_d17_physical_only"]["commit"] == "1185cf75cc75596db7cdcb07883637d19b02273c"
    assert pins10["b8b_d17_physical_only"]["synthetic_h4_excluded"] is True
    assert pins10["b8d_d03_sealed"]["commit"] == "e38d0071b8c35d5f52eb268e54f95820b69f81d1"
    assert (
        pins10["b8d_d03_sealed"]["wave25_handoff_sha256"]
        == "eccc170d5728ed873970bb20615506b9adf705ade91bcaf9ccc7ea363d51fd0f"
    )
    assert pins10["b8e_d08_sealed"]["commit"] == "2eb32c42e6bfe458cfd4c088f0a55c2ec1a0da03"
    assert pins10["b9_d05_sealed"]["commit"] == "78c17684f64a7e6bf273f517679a33e7ea8f2785"
    assert pins10["b10_d05_sealed"]["commit"] == "82501cf11cc6093f7e51259e6b55304b94114045"
    assert pins10["b6b_amd01"]["commit"] == "6a06cac97ea5d60beb79b74f3abbde34454965b4"
    assert pins10["c1b_d09_sealed"]["commit"] == "4c4cf0f32ce33651155a0585ecb9c1aa395eab90"
    assert pins10["c2c_d04_sealed"]["commit"] == "91183672003c7e890786b2b3d2378bfd79ee0e7e"
    assert pins10["a1c_d10_sealed"]["commit"] == "7e8661d1e0dd552c23fb8e0776f721bce96ef702"
    assert pins10["a5_final_sealed"]["commit"] == "79ef657a32b8bd4e96be3877fcd3af076ea5fa86"
    assert pins10["e_bao_cpl_8f66a65b"]["commit"] == "8f66a65b46cd577b458939557fdbd2b8795a3de6"
    assert (
        pins10["e_bao_cpl_8f66a65b"]["design_gate_sha256"]
        == "181e4e62d68ed098c6c0875356c387865f3bce27f0f24ff64efdfb80d59635f4"
    )
    assert (
        pins10["e_bao_cpl_8f66a65b"]["upper_left_rays_status_sha256"]
        == "eef5584a84c09c23b999f556934875254d226c59db2638eea90c5b02d85cae59"
    )
    assert pins10["e_schema_v3318"]["commit"] == "4986069a1aeb6ec422316f3a780688db919adb35"
    assert pins10["e_axiverse_fa"]["commit"] == "036e2c034e457dfca84dd95d1fc9cbdd859c63d8"
    assert (
        pins10["e_axiverse_fa"]["e_axiverse_fa_vendored_gate_path"]
        == "inputs/e_axiverse_fa_036e2c03_design_gate.json"
    )
    assert q4_r["mixed_na_excluded_retained_out_of_61"] == 24
    assert q4_r["mixed_na_open_retained_out_of_61"] == 19
    assert q4_r["mixed_na_unresolved_total_out_of_61"] == 18
    assert q4_r["e_matrix_e_schema_category_mismatches"] == 0
    assert q4_r["q7_status"] == "ANSWERED_NARROW_TO_D3_25"
    assert q4_r["q7_selected_option"] == "Narrow to D3-25 (Recommended)"
    assert q4_r["q7_director_steer"] == "#12476"
    assert gate["planned_deliverables"]["lean_min_theorems"] == 50
    assert gate["planned_deliverables"]["lean_min_mutations_killed"] == 28
    assert "f1fa58d0" in gate["honest_open_limits"][4]
    assert (
        "1185cf75" in gate["honest_open_limits"][5]
        and "e38d0071" in gate["honest_open_limits"][5]
        and "2eb32c42" in gate["honest_open_limits"][5]
        and "78c17684" in gate["honest_open_limits"][5]
        and "8f66a65b" in gate["honest_open_limits"][5]
    )
    assert "24 mixed-N/A EXCLUDED triples stay EXCLUDED" in gate["honest_open_limits"][6]

    clf_bytes = (TRACK_DIR / "classifier.py").read_bytes()
    actual_sha = hashlib.sha256(clf_bytes).hexdigest()
    assert gate["classifier_code"]["path"] == "classifier.py"
    assert gate["classifier_code"]["sha256"] == actual_sha


def test_decisions_tsv_and_repo_hygiene() -> None:
    lines = (TRACK_DIR / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) >= 45
    assert lines[0].split("\t") == [
        "id",
        "decision",
        "alternatives_considered",
        "reason",
        "reversibility",
    ]
    ids = []
    for row in lines[1:]:
        cols = row.split("\t")
        assert len(cols) == 5 and all(c.strip() != "" for c in cols)
        ids.append(cols[0])
    assert len(ids) == len(set(ids))

    for path in sorted(TRACK_DIR.rglob("*")):
        if not path.is_file():
            continue
        assert BANNED_TOKEN not in path.name.lower(), f"Banned token in path: {path}"
        if path.suffix in TEXT_EXTENSIONS:
            raw = path.read_bytes()
            bad = sorted(b for b in raw if b in DISALLOWED_CONTROL_BYTES)
            assert not bad, f"Disallowed control bytes {bad} in {path}"
            text = raw.decode("utf-8")
            assert BANNED_TOKEN not in text.lower(), f"Banned token in {path}"


def test_strict_json_duplicate_keys_and_numeric_safety() -> None:
    for bad_const in ("NaN", "Infinity", "-Infinity"):
        with pytest.raises(ValueError, match="Non-RFC-8259"):
            clf.loads_strict_json(f'{{"v": {bad_const}}}')

    # #583, #587, #590: Reject duplicate JSON object keys in BOTH orderings and nested objects.
    dup_payloads = [
        '{"dneff_lo": 0.18, "dneff_lo": 0.10}',
        '{"dneff_lo": 0.10, "dneff_lo": 0.18}',
        '{"harmonics_complete": false, "harmonics_complete": true}',
        '{"harmonics_complete": true, "harmonics_complete": false}',
        '{"outer": {"x": 1, "x": 2}}',
    ]
    for payload in dup_payloads:
        with pytest.raises(ValueError, match="Duplicate JSON object key"):
            clf.loads_strict_json(payload)

    with pytest.raises(TypeError, match="not bool"):
        clf.classify_proton_dim6(True, 3.0e34)
    with pytest.raises(ValueError, match="finite"):
        clf.classify_proton_dim5(math.nan, 1.0e34)
    with pytest.raises(ValueError, match="exceeds"):
        clf.classify_thermal_dneff(0.2, 0.1)


def test_e1a_and_e1b_reconciled_boundaries_and_reach_flags() -> None:
    assert clf.classify_proton_dim6(2.4e34, 2.4e34)["status"] == "COMPATIBLE"
    assert clf.classify_proton_dim6(2.3e34, 2.5e34)["status"] == "UNRESOLVED"
    assert clf.classify_proton_dim6(1.0e34, 2.39e34)["status"] == "EXCLUDED"

    e1a_straddle = clf.classify_proton_dim6(2.4e34, 9.0e34)
    assert e1a_straddle["status"] == "COMPATIBLE"
    assert e1a_straddle["hk_10yr_7p8e34_within_reach"] is False
    assert e1a_straddle["hk_10yr_7p8e34_overlaps_reach"] is True
    assert e1a_straddle["hk_20yr_1e35_cl_unstated_within_reach"] is True
    assert e1a_straddle["hk_20yr_1e35_cl_unstated_overlaps_reach"] is True

    # #684: Zero or negative proton lifetimes must raise ValueError
    for bad_tau in ((0.0, 0.0), (0.0, 1.0e35), (-1.0, 1.0e35)):
        with pytest.raises(ValueError, match="strictly positive"):
            clf.classify_proton_dim6(*bad_tau)
        with pytest.raises(ValueError, match="strictly positive"):
            clf.classify_proton_dim5(*bad_tau)

    e1b_contact = clf.classify_proton_dim5(5.9e33, 5.9e33)
    assert e1b_contact["status"] == "UNRESOLVED"
    assert clf.classify_proton_dim5(1.0e33, 5.8e33)["status"] == "EXCLUDED"

    # #684: [6e33, 2e34] overlaps DUNE 1.3e34 forecast even though not fully within
    e1b_partial = clf.classify_proton_dim5(6.0e33, 2.0e34)
    assert e1b_partial["status"] == "COMPATIBLE"
    assert e1b_partial["dune_400ktyr_1p3e34_forecast"]["threshold_yr"] == 1.3e34
    assert e1b_partial["dune_400ktyr_1p3e34_forecast"]["fully_within_forecast_reach"] is False
    assert e1b_partial["dune_400ktyr_1p3e34_forecast"]["overlaps_forecast_reach"] is True


def test_axion_iso_f01_counterexample_and_guards() -> None:
    ce = {
        "F_a": 1.0e-6,
        "theta_i": 1.0e-6,
        "H_inf": 1.0e10,
        "f_I": 1.0e12,
        "D": 2.0e6,
        "n_ii": 1.0,
        "correlation": 0.0,
    }
    res = clf.classify_tensor_and_axion_cdi(0.004, 0.010, ce)
    assert res["status"] == "COMPATIBLE"
    assert res["beta_iso_linear"] > 0.99
    assert math.isclose(res["beta_iso_exact"], 0.0009514747859180248, rel_tol=1e-12)

    pq_bad = dict(ce, H_inf=1.0e13)
    res_pq = clf.classify_tensor_and_axion_cdi(0.004, 0.010, pq_bad)
    assert res_pq["status"] == "UNRESOLVED"
    assert res_pq["axion_reason"] == "pq_restoration_T_GH_ge_f_I"

    for bad_field in ("n_ii", "correlation"):
        mut = dict(ce)
        mut[bad_field] = bad_field == "n_ii"
        with pytest.raises(TypeError, match="not bool"):
            clf.classify_tensor_and_axion_cdi(0.004, 0.010, mut)


def test_bhsr_7887dd4_parity_qcd_ula_and_thermal_contacts() -> None:
    for bad_scope in (False, "true", 1, None):
        r = clf.classify_axiverse_bhsr(1.0e-12, 5.0e-12, 2.0e16, 3.0e16, bad_scope)
        assert r["status"] == "OPEN"
        assert r["raw_7887dd4_status"] == "OPEN"

    # #684 CRITICAL-1: all 4 counterexamples must match 7887dd4 evaluate_bhsr exactly
    res_a = clf.classify_axiverse_bhsr(1.0e-11, 1.0e-11, 2.0e16, 2.0e16, True)
    assert res_a["status"] == "UNRESOLVED"
    assert res_a["raw_7887dd4_status"] == "FLAGGED_SENSITIVITY"
    assert res_a["sensitivity_followup_required"] is True

    res_b = clf.classify_axiverse_bhsr(1.0e-12, 5.0e-12, 2.0e16, 3.0e16, True)
    assert res_b["status"] == "OPEN"
    assert res_b["raw_7887dd4_status"] == "OPEN"

    res_c = clf.classify_axiverse_bhsr(2.0e-13, 2.0e-13, 1.0e16, 1.0e16, True)
    assert res_c["status"] == "EXCLUDED"
    assert res_c["raw_7887dd4_status"] == "EXCLUDED_95"
    assert "Cyg_X1_Cnsrv" in res_c["excluding_bhs"]

    res_d = clf.classify_axiverse_bhsr(1.0e-12, 1.0e-12, 5.0e13, 5.0e13, True)
    assert res_d["status"] == "EXCLUDED"
    assert res_d["raw_7887dd4_status"] == "EXCLUDED_95"
    assert {"GRS_1915_105", "M33_X7"}.issubset(set(res_d["excluding_bhs"]))

    # Exact 20-decimal bracket around 2*f_CD(m=2e-13, Cyg_X1_Cnsrv): lo -> OPEN, hi -> EXCLUDED; binary64 2.0*f_cd > exact
    f_cyg_exact_lo = Decimal("1482398390891883.76907183316008400674")
    f_cyg_exact_hi = Decimal("1482398390891883.76907183316008400675")
    f_cyg_boundary = 2.0 * clf.f_cd_spindown_cutoff_GeV(2.0e-13, 19.0, 0.85, 4800000.0)
    assert float(f_cyg_exact_lo) == float(f_cyg_exact_hi) < f_cyg_boundary
    assert clf.classify_axiverse_bhsr(Decimal("2e-13"), Decimal("2e-13"), f_cyg_exact_lo, f_cyg_exact_lo, True)["status"] == "OPEN"
    assert clf.classify_axiverse_bhsr(Decimal("2e-13"), Decimal("2e-13"), f_cyg_exact_hi, f_cyg_exact_hi, True)["status"] == "EXCLUDED"
    assert clf.classify_axiverse_bhsr(2.0e-13, 2.0e-13, f_cyg_boundary, f_cyg_boundary, True)["status"] == "EXCLUDED"
    assert (
        clf.classify_axiverse_bhsr(
            2.0e-13, 2.0e-13, f_cyg_boundary * (1.0 + 1e-12), f_cyg_boundary * (1.0 + 1e-12), True
        )["status"]
        == "EXCLUDED"
    )

    # Non-positive BHSR mass/f_pert raises ValueError
    with pytest.raises(ValueError, match="strictly positive"):
        clf.classify_axiverse_bhsr(0.0, 1.0e-12, 1.0e16, 2.0e16, True)
    with pytest.raises(ValueError, match="strictly positive"):
        clf.classify_axiverse_bhsr(2.0e-13, 2.0e-13, 0.0, 1.0e16, True)

    # Geometry-only tau_a without instanton_prefactor_GeV stays OPEN
    geom_open = clf.classify_axiverse_bhsr(scope_verified=True, tau_a=(30.0, 34.0), instanton_prefactor_GeV=None)
    assert geom_open["status"] == "OPEN"

    # QCD KSVZ cooling & ULA Planck+BOSS sub-corridor checks matching 7887dd4
    qcd_excl = clf.classify_axiverse_qcd_axion(
        {"applicable": True, "f_a_GeV": [1.0e8, 2.0e8], "model_class": "KSVZ", "scope_verified": True}
    )
    assert qcd_excl["status"] == "EXCLUDED" and qcd_excl["raw_7887dd4_status"] == "EXCLUDED_95"

    ula_excl = clf.classify_axiverse_ula(
        {"applicable": True, "m_a_eV": 1.0e-28, "omega_a_h2": [0.005, 0.01], "scope_verified": True}
    )
    assert ula_excl["status"] == "EXCLUDED" and ula_excl["raw_7887dd4_status"] == "EXCLUDED_95"

    # @voxel #502 exact thermal contact probes
    for lo, hi in [(0.17, 0.17), (0.17, 0.25), (0.17, None), (0.10, 0.17)]:
        assert clf.classify_thermal_dneff(lo, hi)["status"] == "UNRESOLVED"
    assert clf.classify_thermal_dneff(0.18, None)["status"] == "EXCLUDED"
    assert clf.classify_thermal_dneff(0.05, 0.16)["status"] == "COMPATIBLE"


def test_desi_dr2_osc_priors_and_lee_2d_box_repulsive_guards() -> None:
    assert clf.classify_neutrino_sum("IO", 0.10, 0.12)["status"] == "COMPATIBLE"
    assert clf.classify_neutrino_sum("NO", 0.06, 0.08)["status"] == "COMPATIBLE"
    assert clf.classify_neutrino_sum("NO", 0.11, 0.15)["status"] == "EXCLUDED"
    assert clf.classify_neutrino_sum("IO", 0.14, 0.16)["status"] == "EXCLUDED"

    c = clf.LEE_CONSTRUCTION_ID
    assert clf.classify_short_range_gravity(5.0, 5.0, 50.0, 50.0, True, c, True)["status"] == "EXCLUDED"
    assert clf.classify_short_range_gravity(5.0, 5.0, 20.0, 20.0, True, c, True)["status"] == "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
    assert clf.classify_short_range_gravity(5.0, 5.0, 38.6, 50.0, True, c, True)["status"] == "UNRESOLVED"
    assert clf.classify_short_range_gravity(1.0, 1.0, 38.6, 38.6, True, c, True)["status"] == "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
    assert clf.classify_short_range_gravity(5.0, 5.0, 50.0, 50.0, False, c, True)["status"] == "TEMPLATE_CHECK_REQUIRED"
    assert clf.classify_short_range_gravity(5.0, 5.0, 50.0, 50.0, True, c, False)["status"] == "TEMPLATE_CHECK_REQUIRED"

    # #587 / #684: Repulsive, zero, and sign-uncertain alpha must return TEMPLATE_CHECK_REQUIRED (never OPEN_NOT_EXCLUDED)
    for bad_alpha in ((-5.0, -5.0), (0.0, 0.0), (-2.0, 0.5), (-2.0, 5.0)):
        out = clf.classify_short_range_gravity(bad_alpha[0], bad_alpha[1], 50.0, 50.0, True, c, True)
        assert out["status"] == "TEMPLATE_CHECK_REQUIRED"

    # Non-positive lambda_um raises ValueError, including half-specified intervals (#825, #830)
    for bad_lam in ((0.0, 50.0), (-1.0, 50.0), (0.0, 0.0), (None, 0.0), (None, -5.0), (0.0, None), (-1.0, None)):
        with pytest.raises(ValueError, match="strictly positive"):
            clf.classify_short_range_gravity(5.0, 5.0, bad_lam[0], bad_lam[1], True, c, True)


def test_ecosmo_v2_two_tier_neutrino_rules_and_guards() -> None:
    # FAIL_OSC below 3-sigma box floor -> EXCLUDED even under dynamical DE
    fail_no = clf.classify_neutrino_sum("NO", 0.050, 0.055)
    assert fail_no["status"] == "EXCLUDED" and fail_no["raw_ecosmo_v2_status"] == "FAIL_OSC"
    fail_io_de = clf.classify_neutrino_sum("IO", 0.090, 0.095, cosmology="DE")
    assert fail_io_de["status"] == "EXCLUDED" and fail_io_de["raw_ecosmo_v2_status"] == "FAIL_OSC"

    # MARGINAL_OSC between 3-sigma box and central floor -> UNRESOLVED (no survival credit)
    marg_no = clf.classify_neutrino_sum("NO", 0.0580, 0.0585)
    assert marg_no["status"] == "UNRESOLVED" and marg_no["raw_ecosmo_v2_status"] == "MARGINAL_OSC"
    marg_io = clf.classify_neutrino_sum("IO", 0.0980, 0.0985)
    assert marg_io["status"] == "UNRESOLVED" and marg_io["raw_ecosmo_v2_status"] == "MARGINAL_OSC"

    # SURVIVES_OSC_LCDM strictly inside physical NuFIT 6.0 oscillation-prior window
    surv_no = clf.classify_neutrino_sum("NO", 0.06, 0.08)
    assert surv_no["status"] == "COMPATIBLE" and surv_no["raw_ecosmo_v2_status"] == "SURVIVES_OSC_LCDM"
    surv_io = clf.classify_neutrino_sum("IO", 0.10, 0.12)
    assert surv_io["status"] == "COMPATIBLE" and surv_io["raw_ecosmo_v2_status"] == "SURVIVES_OSC_LCDM"

    # UNRESOLVED_CONVENTION band (0.101, 0.105] NO & (0.133, 0.135] IO: UNRESOLVED (NOT EXCLUDED!)
    conv_no = clf.classify_neutrino_sum("NO", 0.102, 0.104)
    assert conv_no["status"] == "UNRESOLVED" and conv_no["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION"
    conv_io = clf.classify_neutrino_sum("IO", 0.134, 0.1345)
    assert conv_io["status"] == "UNRESOLVED" and conv_io["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION"

    # KILLED_OSC_95 by sum (> 0.105 NO, > 0.135 IO) OR fixed lightest mass (> 0.023 NO, > 0.024 IO) inside closed box;
    # joint boxes (lightest_lo < lightest_hi) remain unclipped UNRESOLVED_INTERVAL per v2.8 OL15
    kill_no = clf.classify_neutrino_sum("NO", 0.106, 0.12)
    assert kill_no["status"] == "EXCLUDED" and kill_no["raw_ecosmo_v2_status"] == "KILLED_OSC_95"
    kill_io = clf.classify_neutrino_sum("IO", 0.136, 0.15)
    assert kill_io["status"] == "EXCLUDED" and kill_io["raw_ecosmo_v2_status"] == "KILLED_OSC_95"
    kill_no_ml = clf.classify_neutrino_sum(
        "NO", Decimal("0.1035"), Decimal("0.1040"), lightest_lo_eV=Decimal("0.0235"), lightest_hi_eV=Decimal("0.0235")
    )
    assert kill_no_ml["status"] == "EXCLUDED" and kill_no_ml["raw_ecosmo_v2_status"] == "KILLED_OSC_95"
    kill_io_ml = clf.classify_neutrino_sum(
        "IO", Decimal("0.1335"), Decimal("0.1340"), lightest_lo_eV=Decimal("0.0241"), lightest_hi_eV=Decimal("0.0241")
    )
    assert kill_io_ml["status"] == "EXCLUDED" and kill_io_ml["raw_ecosmo_v2_status"] == "KILLED_OSC_95"
    joint_no_ml = clf.classify_neutrino_sum(
        "NO", 0.103, 0.104, lightest_lo_eV=0.0235, lightest_hi_eV=0.024
    )
    assert joint_no_ml["status"] == "UNRESOLVED" and joint_no_ml["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"

    # UNRESOLVED_DE above central floor under DE cosmology
    de_no = clf.classify_neutrino_sum("NO", 0.06, 0.15, cosmology="DE")
    assert de_no["status"] == "UNRESOLVED" and de_no["raw_ecosmo_v2_status"] == "UNRESOLVED_DE"
    de_io = clf.classify_neutrino_sum("IO", 0.10, 0.15, cosmology="DE")
    assert de_io["status"] == "UNRESOLVED" and de_io["raw_ecosmo_v2_status"] == "UNRESOLVED_DE"

    # Straddles & E-Schema strict exact-edge contact remain UNRESOLVED
    assert clf.classify_neutrino_sum("NO", 0.09, 0.103)["status"] == "UNRESOLVED"
    assert clf.classify_neutrino_sum("NO", 0.102, 0.110)["status"] == "UNRESOLVED"
    assert clf.classify_neutrino_sum("NO", 0.06, 0.101)["status"] == "UNRESOLVED"

    # Exact scalar evaluate_ecosmo_v2_point per E-cosmo v2.2 UNRESOLVED_CONTACT & guards
    r06 = clf.evaluate_ecosmo_v2_point("NO", 0.101, lightest_eV=0.0222)
    assert r06["raw_ecosmo_v2_status"] == "UNRESOLVED_CONTACT" and r06["status"] == "UNRESOLVED"
    r08 = clf.evaluate_ecosmo_v2_point("NO", 0.105)
    assert r08["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION" and r08["status"] == "UNRESOLVED"
    r19 = clf.evaluate_ecosmo_v2_point("IO", 0.133, lightest_eV=0.024)
    assert r19["raw_ecosmo_v2_status"] == "UNRESOLVED_CONTACT" and r19["status"] == "UNRESOLVED"

    with pytest.raises(ValueError, match="3 \\* lightest"):
        clf.evaluate_ecosmo_v2_point("NO", 0.06, lightest_eV=0.025)
    with pytest.raises(ValueError, match="ordering"):
        clf.evaluate_ecosmo_v2_point("UNKNOWN", 0.08)
    with pytest.raises(ValueError, match="cosmology"):
        clf.evaluate_ecosmo_v2_point("NO", 0.08, cosmology="w0wa")
    with pytest.raises(TypeError, match="not bool"):
        clf.evaluate_ecosmo_v2_point("NO", True)
    with pytest.raises(ValueError, match="finite"):
        clf.evaluate_ecosmo_v2_point("NO", math.nan)


def test_calcite_916_and_photon_889_exact_decimal_precision() -> None:
    # #916 + #1193/#1194: Raw-JSON precision fixtures with explicit 3-field evidence & opt-in fixture defaults
    p1_min = '{"model": "single_yukawa", "alpha": [0.999999999999999999999, 0.999999999999999999999], "range_um": [50, 50]}'
    p1 = '{"model": "single_yukawa", "matched_single_yukawa": true, "construction": "abs_alpha+gaussian_window_2sigma", "harmonics_complete": true, "alpha": [0.999999999999999999999, 0.999999999999999999999], "range_um": [50, 50]}'
    p2 = '{"model": "single_yukawa", "matched_single_yukawa": true, "construction": "abs_alpha+gaussian_window_2sigma", "harmonics_complete": true, "alpha": [1, 1], "range_um": [50, 100.0000000000000000001]}'
    p3 = '{"model": "single_yukawa", "matched_single_yukawa": true, "construction": "abs_alpha+gaussian_window_2sigma", "harmonics_complete": true, "alpha": [1, 1], "range_um": [38.60000000000000000001, 50]}'
    p4 = '{"model": "single_yukawa", "matched_single_yukawa": true, "construction": "abs_alpha+gaussian_window_2sigma", "harmonics_complete": true, "alpha": [1, 1], "range_um": [40, 40]}'

    assert clf.classify_short_range_gravity_json(p1_min)["status"] == "TEMPLATE_CHECK_REQUIRED"
    assert clf.classify_short_range_gravity_json(p1_min, allow_prematched_fixture_defaults=True)["status"] == "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
    assert clf.classify_short_range_gravity_json(p1)["status"] == "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
    assert clf.classify_short_range_gravity_json(p2)["status"] == "UNRESOLVED"
    assert clf.classify_short_range_gravity_json(p3)["status"] == "EXCLUDED"
    assert clf.classify_short_range_gravity_json(p4)["status"] == "EXCLUDED"

    # Explicit loads_strict_json_decimal + direct classify_short_range_gravity call parity
    d1 = clf.loads_strict_json_decimal(p1)
    assert isinstance(d1["alpha"][0], Decimal)
    assert (
        clf.classify_short_range_gravity(
            d1["alpha"][0], d1["alpha"][1], d1["range_um"][0], d1["range_um"][1], True, clf.LEE_CONSTRUCTION_ID, True
        )["status"]
        == "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
    )

    # #916 strict parser checks on Decimal loader
    with pytest.raises(ValueError, match="Duplicate JSON object key"):
        clf.loads_strict_json_decimal('{"a": 1.0, "a": 2.0}')
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        clf.loads_strict_json_decimal('{"a": NaN}')

    # #889 item 3: Exact Decimal boundary checks on E-cosmo v2 and thermal corridors
    assert clf.evaluate_ecosmo_v2_point("NO", Decimal("0.10100000000000000001"))["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION"
    assert clf.evaluate_ecosmo_v2_point("NO", Decimal("0.10500000000000000001"))["raw_ecosmo_v2_status"] == "KILLED_OSC_95"
    assert clf.evaluate_ecosmo_v2_point("IO", Decimal("0.13300000000000000001"))["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION"
    assert clf.classify_thermal_dneff(Decimal("0.17000000000000000001"), None)["status"] == "EXCLUDED"
    assert clf.classify_thermal_dneff(Decimal("0.05"), Decimal("0.16999999999999999999"))["status"] == "COMPATIBLE"


def test_conjunctive_aggregator_amd01_guards() -> None:
    # Real 6-compatible + disjoint bounded gravity stays UNRESOLVED_OR_OPEN with gate_5_open=True (#591, #705)
    base = _all_non_gravity_compatible_corridors()
    res_base = clf.aggregate_candidate(base)
    assert res_base["aggregate_status"] == "UNRESOLVED_OR_OPEN"
    assert res_base["all_six_non_gravity_compatible"] is True
    assert res_base["bounded_gravity_only_blocker"] is True
    assert res_base["has_open_or_unresolved_slots"] is True
    assert res_base["gate_5_open"] is True

    # #591: Forged short_range_gravity_2d_box = COMPATIBLE or OPEN is forbidden
    for forged_grav_status in ("COMPATIBLE", "OPEN"):
        forged = dict(base)
        forged["short_range_gravity_2d_box"] = {"status": forged_grav_status}
        with pytest.raises(ValueError, match="Disallowed status"):
            clf.aggregate_candidate(forged)

    # Non-compatible slot blocks survival
    for blocking_status in ("OPEN", "UNRESOLVED", "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW", "TEMPLATE_CHECK_REQUIRED"):
        m = dict(base)
        m["short_range_gravity_2d_box"] = {
            "status": blocking_status if blocking_status != "OPEN" else "UNRESOLVED"
        }
        if blocking_status == "OPEN":
            m["axiverse_fa_and_superradiance"] = {"status": "OPEN"}
        res = clf.aggregate_candidate(m)
        assert res["aggregate_status"] == "UNRESOLVED_OR_OPEN"
        assert res["gate_5_open"] is True

    # #586: gate_5_open stays True even on EXCLUDED_DAY0 with ZERO open/unresolved slots
    m_excl = dict(base)
    m_excl["proton_dim6_p_epio"] = {"status": "EXCLUDED"}
    m_excl["short_range_gravity_2d_box"] = {"status": "EXCLUDED"}
    res_excl = clf.aggregate_candidate(m_excl)
    assert res_excl["aggregate_status"] == "EXCLUDED_DAY0"
    assert res_excl["has_open_or_unresolved_slots"] is False
    assert res_excl["gate_5_open"] is True

    # #684: Strict required is True guard rejects False, 0, 1, "false", None
    for bad_req in (False, 0, 1, "false", "true", None):
        m_req = dict(base)
        m_req["proton_dim6_p_epio"] = {"status": "COMPATIBLE", "required": bad_req}
        with pytest.raises(ValueError, match="opt out"):
            clf.aggregate_candidate(m_req)


def test_calcite_926_951_paired_splitting_box_and_ecosmo_v2_1_flags() -> None:
    # E-cosmo v2.8 (D38): wholly outside closed NuFIT 6.0 box/hull -> FAIL_OSC; straddles/joint -> unclipped UNRESOLVED_INTERVAL
    # 1. I06 [0.020, 0.022] x [0.060, 0.070]: S_min(0.020) = 0.09505578... > 0.070 -> wholly outside -> FAIL_OSC
    r1 = clf.classify_neutrino_sum("NO", Decimal("0.060"), Decimal("0.070"), lightest_lo_eV=Decimal("0.020"), lightest_hi_eV=Decimal("0.022"))
    assert r1["status"] == "EXCLUDED" and r1["raw_ecosmo_v2_status"] == "FAIL_OSC"
    assert r1["paired_box_feasible"] is False

    # 2. I01 Fixed lightest 0.0225 x [0.090, 0.099]: S_min(0.0225) = 0.10086914... > 0.099 -> wholly outside -> FAIL_OSC
    r2 = clf.classify_neutrino_sum("NO", Decimal("0.090"), Decimal("0.099"), lightest_lo_eV=Decimal("0.0225"), lightest_hi_eV=Decimal("0.0225"))
    assert r2["status"] == "EXCLUDED" and r2["raw_ecosmo_v2_status"] == "FAIL_OSC"
    assert r2["paired_box_feasible"] is False

    # 3. I07 [0.020, 0.024] x [0.100, 0.102]: joint box meets hull -> UNRESOLVED_INTERVAL
    r3 = clf.classify_neutrino_sum("NO", Decimal("0.100"), Decimal("0.102"), lightest_lo_eV=Decimal("0.020"), lightest_hi_eV=Decimal("0.024"))
    assert r3["status"] == "UNRESOLVED" and r3["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"
    assert r3["paired_box_feasible"] is True

    # 4. I09 [0.020, 0.024] x [0.100, 0.1009]: joint box stays unclipped UNRESOLVED_INTERVAL (v2.8 D38)
    r4 = clf.classify_neutrino_sum("NO", Decimal("0.100"), Decimal("0.1009"), lightest_lo_eV=Decimal("0.020"), lightest_hi_eV=Decimal("0.024"))
    assert r4["status"] == "UNRESOLVED" and r4["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"
    assert r4["paired_box_feasible"] is True

    # Upper-infeasible box NO [0.0, 0.0] x [0.080, 0.090] even under DE -> FAIL_OSC (step 2 precedes DE)
    r_upper_infeas = clf.classify_neutrino_sum("NO", Decimal("0.080"), Decimal("0.090"), cosmology="DE", lightest_lo_eV=Decimal("0.0"), lightest_hi_eV=Decimal("0.0"))
    assert r_upper_infeas["status"] == "EXCLUDED" and r_upper_infeas["raw_ecosmo_v2_status"] == "FAIL_OSC"
    assert r_upper_infeas["paired_box_feasible"] is False

    # #951 + v2.8 B01/B02 exact 24-digit square-root-free Fraction separation at NO x=0.0225
    s_below = Decimal("0.100869142089663309873046")
    s_above = Decimal("0.100869142089663309873047")
    assert clf.compare_sum_vs_splitting_corner_exact("NO", "min", s_below, Decimal("0.0225")) == -1
    assert clf.compare_sum_vs_splitting_corner_exact("NO", "min", s_above, Decimal("0.0225")) == 1
    b01 = clf.evaluate_ecosmo_v2_point("NO", s_below, lightest_eV=Decimal("0.0225"))
    b02 = clf.evaluate_ecosmo_v2_point("NO", s_above, lightest_eV=Decimal("0.0225"))
    assert b01["raw_ecosmo_v2_status"] == "FAIL_OSC" and b01["status"] == "EXCLUDED"
    assert b02["raw_ecosmo_v2_status"] == "SURVIVES_OSC_LCDM" and b02["status"] == "COMPATIBLE"
    r_951_lo = clf.classify_neutrino_sum("NO", Decimal("0.090"), s_below, lightest_lo_eV=Decimal("0.0225"), lightest_hi_eV=Decimal("0.0225"))
    r_951_hi = clf.classify_neutrino_sum("NO", Decimal("0.090"), s_above, lightest_lo_eV=Decimal("0.0225"), lightest_hi_eV=Decimal("0.0225"))
    assert r_951_lo["status"] == "EXCLUDED" and r_951_lo["raw_ecosmo_v2_status"] == "FAIL_OSC"
    assert r_951_lo["paired_box_feasible"] is False
    assert r_951_hi["status"] == "UNRESOLVED" and r_951_hi["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"

    # E-cosmo v2.8 I05/I07/I08/I04 (old T17a..d) policy alignment
    t17a = clf.classify_neutrino_sum("NO", Decimal("0.100"), Decimal("0.102"), lightest_lo_eV=Decimal("0.022"), lightest_hi_eV=Decimal("0.022"))
    t17b = clf.classify_neutrino_sum("NO", Decimal("0.100"), Decimal("0.102"), lightest_lo_eV=Decimal("0.020"), lightest_hi_eV=Decimal("0.024"))
    t17c = clf.classify_neutrino_sum("NO", Decimal("0.100"), Decimal("0.1005"), lightest_lo_eV=Decimal("0.020"), lightest_hi_eV=Decimal("0.021"))
    t17d = clf.classify_neutrino_sum("NO", Decimal("0.0990"), Decimal("0.0995"), lightest_lo_eV=Decimal("0.020"), lightest_hi_eV=Decimal("0.020"))
    assert t17a["status"] == "UNRESOLVED" and t17a["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"
    assert t17b["status"] == "UNRESOLVED" and t17b["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"
    assert t17c["status"] == "EXCLUDED" and t17c["raw_ecosmo_v2_status"] == "FAIL_OSC" and t17c["paired_box_feasible"] is False
    assert t17d["status"] == "EXCLUDED" and t17d["raw_ecosmo_v2_status"] == "FAIL_OSC" and t17d["paired_box_feasible"] is False
    assert t17c["paired_empty_box_policy"] == "fail_osc_outside_closed_nufit6_box_per_ecosmo_v2_8_d38"

    # IO fixed-lightest I10 inside box vs I11 upper-edge straddle (unclipped) & joint unclipped
    io_in = clf.classify_neutrino_sum("IO", Decimal("0.1300"), Decimal("0.1320"), lightest_lo_eV=Decimal("0.0225"), lightest_hi_eV=Decimal("0.0225"))
    assert io_in["status"] == "COMPATIBLE" and io_in["raw_ecosmo_v2_status"] == "SURVIVES_OSC_LCDM"
    io_straddle = clf.classify_neutrino_sum("IO", Decimal("0.1300"), Decimal("0.1340"), lightest_lo_eV=Decimal("0.0225"), lightest_hi_eV=Decimal("0.0225"))
    assert io_straddle["status"] == "UNRESOLVED" and io_straddle["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"
    io_joint = clf.classify_neutrino_sum("IO", Decimal("0.1320"), Decimal("0.1327"), lightest_lo_eV=Decimal("0.020"), lightest_hi_eV=Decimal("0.025"))
    assert io_joint["status"] == "UNRESOLVED" and io_joint["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"

    # E-cosmo v2.1/v2.8 R24-R27 strict FC flag boundaries (0.126 / 0.177 eV)
    r24 = clf.evaluate_ecosmo_v2_point("NO", Decimal("0.126"), cosmology="DE")
    r25 = clf.evaluate_ecosmo_v2_point("NO", Decimal("0.1261"), cosmology="DE")
    r26 = clf.evaluate_ecosmo_v2_point("IO", Decimal("0.177"), cosmology="DE")
    r27 = clf.evaluate_ecosmo_v2_point("IO", Decimal("0.1771"), cosmology="DE")
    assert r24["flags"]["flag_w0wa_desy5_fc_0p126"] is False and r25["flags"]["flag_w0wa_desy5_fc_0p126"] is True
    assert r26["flags"]["flag_w0wa_fc_0p177"] is False and r27["flags"]["flag_w0wa_fc_0p177"] is True
    assert all(r["raw_ecosmo_v2_status"] == "UNRESOLVED_DE" for r in (r24, r25, r26, r27))


def test_calcite_1007_contradictory_gravity_metadata_and_boron_probes() -> None:
    # #1007 Probe 1: conflicting range_um and lambda_um must raise ValueError
    with pytest.raises(ValueError, match="Conflicting range aliases"):
        clf.classify_short_range_gravity_json(
            '{"model": "single_yukawa", "alpha": [1, 1], "range_um": [40, 40], "lambda_um": [120, 120]}'
        )

    # #1007 Probe 2: explicit non-single_yukawa model routes fail-closed even with matched_single_yukawa=True
    p_contradict = (
        '{"model": "flat_circle_full_tower", "matched_single_yukawa": true, '
        '"construction": "abs_alpha+gaussian_window_2sigma", "harmonics_complete": true, '
        '"alpha": [1, 1], "range_um": [40, 40]}'
    )
    res_p2 = clf.classify_short_range_gravity_json(p_contradict)
    assert res_p2["status"] == "TEMPLATE_CHECK_REQUIRED"
    assert res_p2["reason"] == "non_single_yukawa_model_requires_template_check"

    # Non-positive lambda_um with non-single_yukawa model still raises ValueError
    with pytest.raises(ValueError, match="strictly positive"):
        clf.classify_short_range_gravity_json(
            '{"model": "flat_circle_full_tower", "alpha": [1, 1], "range_um": [-5, 40]}'
        )

    # @swift-boron #965 / #998 5/5 probes & E1a #978 / #1014 Decimal boundary
    boron_probes = [
        ("basalt_1", '{"model":"single_yukawa","alpha":[0.999999999999999999999,0.999999999999999999999],"range_um":[50,50]}', "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"),
        ("basalt_2", '{"model":"single_yukawa","alpha":[1,1],"range_um":[100.0000000000000000001,100.0000000000000000001]}', "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"),
        ("basalt_3", '{"model":"single_yukawa","alpha":[1,1],"range_um":[38.60000000000000000001,50]}', "EXCLUDED"),
        ("calcite_1", '{"model":"single_yukawa","alpha":[1,1],"range_um":[50,100.0000000000000000001]}', "UNRESOLVED"),
        ("calcite_2", '{"model":"single_yukawa","alpha":[0.999999999999999999999,1],"range_um":[50,50]}', "UNRESOLVED"),
    ]
    for _, raw, expected in boron_probes:
        assert clf.classify_short_range_gravity_json(raw)["status"] == "TEMPLATE_CHECK_REQUIRED"
        assert clf.classify_short_range_gravity_json(raw, allow_prematched_fixture_defaults=True)["status"] == expected

    assert clf.classify_proton_dim6(Decimal("2.39999999999999999999e34"), Decimal("2.39999999999999999999e34"))["status"] == "EXCLUDED"
    assert clf.classify_proton_dim6(Decimal("2.4e34"), Decimal("2.4e34"))["status"] == "COMPATIBLE"


def test_amd05_e1b_hk_forecast_ecosmo_v22_contact_and_gravity_key_whitelist() -> None:
    # @calcite #1026: exact Decimal E1b boundary & Hyper-K 3.2e34 yr forecast coverage
    assert (
        clf.classify_proton_dim5(Decimal("5.89999999999999999999e33"), Decimal("5.89999999999999999999e33"))["status"]
        == "EXCLUDED"
    )
    assert clf.classify_proton_dim5(Decimal("5.9e33"), Decimal("5.9e33"))["status"] == "UNRESOLVED"

    e1b_hk_in = clf.classify_proton_dim5(Decimal("2.0e34"), Decimal("2.5e34"))
    assert e1b_hk_in["status"] == "COMPATIBLE"
    assert e1b_hk_in["dune_400ktyr_1p3e34_forecast"]["overlaps_forecast_reach"] is False
    assert e1b_hk_in["hk_10yr_3p2e34_forecast"]["threshold_yr"] == 3.2e34
    assert e1b_hk_in["hk_10yr_3p2e34_forecast"]["fully_within_forecast_reach"] is True
    assert e1b_hk_in["hk_10yr_3p2e34_forecast"]["overlaps_forecast_reach"] is True

    e1b_hk_ov = clf.classify_proton_dim5(Decimal("2.5e34"), Decimal("4.0e34"))
    assert e1b_hk_ov["hk_10yr_3p2e34_forecast"]["fully_within_forecast_reach"] is False
    assert e1b_hk_ov["hk_10yr_3p2e34_forecast"]["overlaps_forecast_reach"] is True

    # @lattice #1110 / @swift-pumice #1144: E-cosmo v2.2 UNRESOLVED_CONTACT & R28/R29 + 0.103 eV buffer
    r_103_pt = clf.evaluate_ecosmo_v2_point("NO", Decimal("0.103"))
    assert r_103_pt["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION" and r_103_pt["status"] == "UNRESOLVED"
    r_103_iv = clf.classify_neutrino_sum("NO", Decimal("0.103"), Decimal("0.103"))
    assert r_103_iv["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION" and r_103_iv["status"] == "UNRESOLVED"

    for ord_s, s_val, l_val in (("NO", "0.101", "0.0222"), ("IO", "0.133", None), ("IO", "0.133", "0.024")):
        out = clf.evaluate_ecosmo_v2_point(
            ord_s, Decimal(s_val), lightest_eV=Decimal(l_val) if l_val is not None else None
        )
        assert out["raw_ecosmo_v2_status"] == "UNRESOLVED_CONTACT" and out["status"] == "UNRESOLVED"

    r28 = clf.evaluate_ecosmo_v2_point("NO", Decimal("0.058"), cosmology="DE")
    r29 = clf.evaluate_ecosmo_v2_point("IO", Decimal("0.0985"), cosmology="DE")
    assert r28["raw_ecosmo_v2_status"] == "MARGINAL_OSC" and r29["raw_ecosmo_v2_status"] == "MARGINAL_OSC"

    # @calcite #1081: strict gravity JSON key whitelist rejects flattened mark metadata
    assert clf.classify_short_range_gravity_json('{"model": "unmatched"}')["status"] == "TEMPLATE_CHECK_REQUIRED"
    for flat_payload in (
        '{"model": "unmatched", "S_type": "P2", "b2_vertex_hash_id": "ks_h74_4_20eafb283ad8"}',
        '{"model": "unmatched", "S_type": "dP1", "primal_fan_sha256": "4b788b638239"}',
        '{"model": "unmatched", "S_type": "F0", "b2_vertex_hash_id": "ks_h74_4_20eafb283ad8", "target_ray": 11}',
    ):
        with pytest.raises(ValueError, match="Unexpected keys"):
            clf.classify_short_range_gravity_json(flat_payload)


def test_calcite_1193_voxel_1194_gravity_json_requires_explicit_evidence() -> None:
    # 7/7 nonempty omitted subsets of {matched_single_yukawa, construction, harmonics_complete} must NOT exclude
    full_evidence = {
        "model": "single_yukawa",
        "alpha": [1, 1],
        "range_um": [40, 40],
        "matched_single_yukawa": True,
        "construction": clf.LEE_CONSTRUCTION_ID,
        "harmonics_complete": True,
    }
    assert clf.classify_short_range_gravity_json(clf.dumps_strict_json(full_evidence))["status"] == "EXCLUDED"

    ev_keys = ("matched_single_yukawa", "construction", "harmonics_complete")
    omitted_count = 0
    for mask in range(1, 8):
        obj = dict(full_evidence)
        for idx, k in enumerate(ev_keys):
            if mask & (1 << idx):
                obj.pop(k)
        res = clf.classify_short_range_gravity_json(clf.dumps_strict_json(obj))
        assert res["status"] == "TEMPLATE_CHECK_REQUIRED"
        agg_in = {cid: {"status": "UNRESOLVED"} for cid in clf.CORRIDOR_IDS}
        agg_in["short_range_gravity_2d_box"] = res
        assert clf.aggregate_candidate(agg_in)["aggregate_status"] == "UNRESOLVED_OR_OPEN"
        omitted_count += 1
    assert omitted_count == 7

    # 3/3 explicit-null controls return TEMPLATE_CHECK_REQUIRED even when allow_prematched_fixture_defaults=True
    for null_key in ev_keys:
        obj = dict(full_evidence)
        obj[null_key] = None
        raw = clf.dumps_strict_json(obj)
        assert clf.classify_short_range_gravity_json(raw)["status"] == "TEMPLATE_CHECK_REQUIRED"
        assert clf.classify_short_range_gravity_json(raw, allow_prematched_fixture_defaults=True)["status"] == "TEMPLATE_CHECK_REQUIRED"

    with pytest.raises(TypeError, match="must be bool"):
        clf.classify_short_range_gravity_json(clf.dumps_strict_json(full_evidence), allow_prematched_fixture_defaults=1)  # type: ignore[arg-type]


def test_amd07_ula_exact_decimal_63_checks() -> None:
    # 18/18 off-grid decimal neighbors (binary64-indistinguishable from Table 2 grid) must stay OPEN
    for m_d, lim_d in zip(clf.AXIVERSE_7887DD4_ULA_MASSES_D, clf.AXIVERSE_7887DD4_ULA_LIMITS_D):
        for factor in (Decimal("1.00000000000000001"), Decimal("0.99999999999999999")):
            res = clf.classify_axiverse_ula(
                {
                    "applicable": True,
                    "scope_verified": True,
                    "m_a_eV": m_d * factor,
                    "omega_a_h2": lim_d * Decimal("2"),
                },
                strict_decimal=True,
            )
            assert res["raw_7887dd4_status"] == "OPEN" and res["status"] == "OPEN"

    # 27/27 exact abundance edge checks around pinned Table 2 ceilings
    eps = Decimal("1e-18")
    for m_d, lim_d in zip(clf.AXIVERSE_7887DD4_ULA_MASSES_D, clf.AXIVERSE_7887DD4_ULA_LIMITS_D):
        r_below = clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": m_d, "omega_a_h2": lim_d - eps},
            strict_decimal=True,
        )
        r_exact = clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": m_d, "omega_a_h2": lim_d},
            strict_decimal=True,
        )
        r_above = clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": m_d, "omega_a_h2": lim_d + eps},
            strict_decimal=True,
        )
        assert r_below["raw_7887dd4_status"] == "WITHIN_SCREEN" and r_below["status"] == "COMPATIBLE"
        assert r_exact["raw_7887dd4_status"] == "OPEN" and r_exact["status"] == "OPEN"
        assert r_above["raw_7887dd4_status"] == "EXCLUDED_95" and r_above["status"] == "EXCLUDED"

    # 18/18 mass-interval checks: degenerate [m, m] matches grid; non-degenerate stays OPEN
    for m_d, lim_d in zip(clf.AXIVERSE_7887DD4_ULA_MASSES_D, clf.AXIVERSE_7887DD4_ULA_LIMITS_D):
        r_deg = clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": [m_d, m_d], "omega_a_h2": lim_d * Decimal("2")},
            strict_decimal=True,
        )
        r_span = clf.classify_axiverse_ula(
            {
                "applicable": True,
                "scope_verified": True,
                "m_a_eV": [m_d, m_d * Decimal("1.00000000000000001")],
                "omega_a_h2": lim_d * Decimal("2"),
            },
            strict_decimal=True,
        )
        assert r_deg["raw_7887dd4_status"] == "EXCLUDED_95" and r_deg["status"] == "EXCLUDED"
        assert r_span["raw_7887dd4_status"] == "OPEN" and r_span["status"] == "OPEN"

    with pytest.raises(TypeError, match="strict_decimal=True"):
        clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": 1e-28, "omega_a_h2": Decimal("0.01")},
            strict_decimal=True,
        )


def test_amd07_bhsr_large_tau_log_space_and_overflow_guards() -> None:
    # #1500/#1457: all 8 large-tau cases at Lambda=1e4 GeV certify WITHIN_SCREEN without OverflowError/ZeroDivisionError
    for tau_val in (80, 85, 100, 103, 104, 105, 240, 1000):
        res = clf.classify_axiverse_bhsr(
            scope_verified=True,
            tau_a=Decimal(tau_val),
            instanton_prefactor_GeV=Decimal("1e4"),
        )
        assert res["raw_7887dd4_status"] == "WITHIN_SCREEN"
        assert res["status"] == "COMPATIBLE"
        assert res.get("log_space_disjoint_certified") is True

    # @nickel #1513: 24-digit Arb contact bracket at Lambda=1e4 GeV
    r_below_tau = clf.classify_axiverse_bhsr(
        scope_verified=True,
        tau_a=Decimal("15.6419065132694225143531"),
        instanton_prefactor_GeV=Decimal("1e4"),
    )
    r_above_tau = clf.classify_axiverse_bhsr(
        scope_verified=True,
        tau_a=Decimal("15.6419065132694225143532"),
        instanton_prefactor_GeV=Decimal("1e4"),
    )
    assert r_below_tau.get("log_space_disjoint_certified") is not True
    assert r_above_tau["raw_7887dd4_status"] == "WITHIN_SCREEN"
    assert r_above_tau.get("log_space_disjoint_certified") is True

    # Wide straddling boxes where m_hi exceeds 2.6e-21 eV while m_lo underflows or overflows f_CD -> fail-closed OPEN
    r_wide = clf.classify_axiverse_bhsr(
        scope_verified=True,
        tau_a=[Decimal("1"), Decimal("240")],
        instanton_prefactor_GeV=Decimal("1e4"),
    )
    r_high_lam = clf.classify_axiverse_bhsr(
        scope_verified=True,
        tau_a=[Decimal("20"), Decimal("105")],
        instanton_prefactor_GeV=Decimal("1e16"),
    )
    for out in (r_wide, r_high_lam):
        assert out["raw_7887dd4_status"] == "OPEN" and out["status"] == "OPEN"


def test_amd07_proton_dim6_strict_decimal_and_convention_separation() -> None:
    # @spline #1426/#1510: strict Decimal distinguishes 2.4e34 - 1e18 from 2.4e34, and strict_decimal forbids floats
    below_d = Decimal("2.4e34") - Decimal("1e18")
    assert clf.classify_proton_dim6(below_d, below_d, strict_decimal=True)["status"] == "EXCLUDED"
    assert clf.classify_proton_dim6(Decimal("2.4e34"), Decimal("2.4e34"), strict_decimal=True)["status"] == "COMPATIBLE"

    with pytest.raises(TypeError, match="strict_decimal=True"):
        clf.classify_proton_dim6(float(below_d), float(below_d), strict_decimal=True)

    json_below = clf.classify_proton_dim6_json('{"tau_p_epio_yr": [23999999999999999000000000000000000, 23999999999999999000000000000000000]}')
    assert json_below["status"] == "EXCLUDED"
    assert clf.classify_proton_dim6_json('{"tau_p_epio_yr": 2.4e34}')["status"] == "COMPATIBLE"
    assert clf.classify_proton_dim6_json('{"tau_p_epio_yr": null}')["status"] == "UNRESOLVED"
    with pytest.raises(ValueError, match="Unexpected keys"):
        clf.classify_proton_dim6_json('{"tau_p_epio_yr": 2.5e34, "extra": 1}')

    # E-Matrix uses strict < 7.8e34 yr (whereas E1a rev 4 fa8f21fe uses <= 7.8e34 yr)
    at_hk = clf.classify_proton_dim6(Decimal("7.8e34"), Decimal("7.8e34"), strict_decimal=True)
    assert at_hk["hk_10yr_7p8e34_within_reach"] is False
    assert at_hk["hk_10yr_7p8e34_overlaps_reach"] is False


def test_amd08_bhsr_outward_64digit_three_region_and_hostile_context() -> None:
    from decimal import Context, DivisionByZero, InvalidOperation, Overflow, localcontext

    # #1569/#1586: direct (m_a, f_pert) takes strict precedence over (tau_a, Lambda)
    prec_res = clf.classify_axiverse_bhsr(
        Decimal("2e-13"), Decimal("2e-13"), Decimal("1e16"), Decimal("1e16"), True,
        tau_a=Decimal("100"), instanton_prefactor_GeV=Decimal("1e4"),
    )
    assert prec_res["raw_7887dd4_status"] == "EXCLUDED_95"

    # #1539: reversed sub-ULP direct pair raises ValueError instead of collapsing in float64
    with pytest.raises(ValueError, match="exceeds upper bound"):
        clf.classify_axiverse_bhsr(
            Decimal("2.600000000000000000001e-21"),
            Decimal("2.599999999999999999999e-21"),
            Decimal("1e16"),
            Decimal("1e16"),
            True,
        )

    # #1522/#1555/#1575/#1586: whole-box 3-region exact-Decimal disjointness before float64
    for m_lo, m_hi, expected_region in (
        (Decimal("1e-450"), Decimal("1e-400"), "below_smbh_2p6e_21_eV"),
        (Decimal("9.7e-17"), Decimal("9.9e-15"), "inter_band_gap_9p6e_17_to_1e_14_eV"),
        (Decimal("2e-10"), Decimal("1e12"), "above_stellar_1e_10_eV"),
    ):
        r = clf.classify_axiverse_bhsr(m_lo, m_hi, Decimal("1e16"), Decimal("1e16"), True)
        assert r["raw_7887dd4_status"] == "WITHIN_SCREEN"
        assert r["exact_decimal_disjoint_certified"] is True
        assert r["disjoint_region"] == expected_region

    # Hostile ambient Decimal context (prec=16, Emax=1, traps) cannot corrupt 64-digit outward enclosure
    hostile = Context(prec=16, Emax=1, Emin=-1, traps=[InvalidOperation, DivisionByZero, Overflow])
    with localcontext(hostile):
        # #1513/#1727: 24-digit contact bracket at Lambda=1e4 GeV
        b_open = clf.classify_axiverse_bhsr(
            scope_verified=True, tau_a=Decimal("15.6419065132694225143531"), instanton_prefactor_GeV=Decimal("1e4")
        )
        b_ok = clf.classify_axiverse_bhsr(
            scope_verified=True, tau_a=Decimal("15.6419065132694225143532"), instanton_prefactor_GeV=Decimal("1e4")
        )
        assert b_open.get("log_space_disjoint_certified") is not True
        assert b_ok["raw_7887dd4_status"] == "WITHIN_SCREEN" and b_ok.get("log_space_disjoint_certified") is True

        # #1755 cancellation & high-scale stress under hostile context:
        # (a) large Lambda=1e5000000000 at tau=28.485 sits far above stellar band (>1e-10 eV)
        r_above = clf.classify_axiverse_bhsr(
            scope_verified=True,
            tau_a=Decimal("28.48528426630784699557"),
            instanton_prefactor_GeV=Decimal("1e5000000000"),
        )
        assert r_above["raw_7887dd4_status"] == "WITHIN_SCREEN"
        assert r_above["disjoint_region"] == "above_stellar_1e_10_eV"

        # (b) huge balanced cancellation Lambda=1e500000000 near tau=732935614.28 (within 0.1 of 2.6e-21 threshold)
        r_cancel_below = clf.classify_axiverse_bhsr(
            scope_verified=True,
            tau_a=Decimal("732935614.3"),
            instanton_prefactor_GeV=Decimal("1e500000000"),
        )
        r_cancel_above = clf.classify_axiverse_bhsr(
            scope_verified=True,
            tau_a=Decimal("732935614.2"),
            instanton_prefactor_GeV=Decimal("1e500000000"),
        )
        assert r_cancel_below["raw_7887dd4_status"] == "WITHIN_SCREEN"
        assert r_cancel_below["disjoint_region"] == "below_smbh_2p6e_21_eV"
        assert r_cancel_above.get("disjoint_region") != "below_smbh_2p6e_21_eV"

        # (c) tau_a in [29.0, 30.0] at Lambda=1e16 sits strictly inside inter-band gap (9.6e-17, 1e-14) eV
        r_gap = clf.classify_axiverse_bhsr(
            scope_verified=True,
            tau_a=[Decimal("29.0"), Decimal("30.0")],
            instanton_prefactor_GeV=Decimal("1e16"),
        )
        assert r_gap["raw_7887dd4_status"] == "WITHIN_SCREEN"
        assert r_gap["log_space_disjoint_certified"] is True
        assert r_gap["disjoint_region"] == "inter_band_gap_9p6e_17_to_1e_14_eV"

        # #1771 extreme exponent tau=1e1000000 -> fail-closed WITHIN_SCREEN (or OPEN beyond Emax), never raises
        r_huge = clf.classify_axiverse_bhsr(
            scope_verified=True, tau_a=Decimal("1e1000000"), instanton_prefactor_GeV=Decimal("1e4")
        )
        assert r_huge["raw_7887dd4_status"] == "WITHIN_SCREEN"
        r_huge_emax = clf.classify_axiverse_bhsr(
            scope_verified=True, tau_a=Decimal("1e1000000000"), instanton_prefactor_GeV=Decimal("1e4")
        )
        assert r_huge_emax["raw_7887dd4_status"] == "OPEN"

    # #1782/#1788: tau_a inside 1/pi strip stays fail-closed OPEN, below INV_PI_LO_64 raises ValueError
    with pytest.raises(ValueError, match="1/pi"):
        clf.classify_axiverse_bhsr(scope_verified=True, tau_a=Decimal("0.318"), instanton_prefactor_GeV=Decimal("1e4"))
    r_strip = clf.classify_axiverse_bhsr(
        scope_verified=True, tau_a=clf.INV_PI_LO_64, instanton_prefactor_GeV=Decimal("1e4")
    )
    assert r_strip["raw_7887dd4_status"] == "OPEN"


def test_amd08_qcd_exact_fraction_and_ula_metadata() -> None:
    # #1696/#1697/#1706/#1711: DFSZ requires exact local_dm_fraction == Decimal(1) and exact Fraction band
    r_dm_gt1 = clf.classify_axiverse_qcd_axion(
        {"applicable": True, "scope_verified": True, "model_class": "DFSZ", "f_a_GeV": Decimal("1.75e12"), "local_dm_fraction": Decimal("1.0000000000000001")}
    )
    r_dm_lt1 = clf.classify_axiverse_qcd_axion(
        {"applicable": True, "scope_verified": True, "model_class": "DFSZ", "f_a_GeV": Decimal("1.75e12"), "local_dm_fraction": Decimal("0.9999999999999999")}
    )
    r_dm_exact = clf.classify_axiverse_qcd_axion(
        {"applicable": True, "scope_verified": True, "model_class": "DFSZ", "f_a_GeV": Decimal("1.75e12"), "local_dm_fraction": Decimal("1")}
    )
    assert r_dm_gt1["raw_7887dd4_status"] == "OPEN"
    assert r_dm_lt1["raw_7887dd4_status"] == "OPEN"
    assert r_dm_exact["raw_7887dd4_status"] == "EXCLUDED_95"
    assert r_dm_exact["evaluation_method"] == "exact_fraction_qcd_axion_v1"

    # #2680/#2692: ULA exposes explicit evaluation_method metadata
    r_ula = clf.classify_axiverse_ula(
        {"applicable": True, "scope_verified": True, "m_a_eV": Decimal("1e-26"), "omega_a_h2": Decimal("0.005")},
        strict_decimal=True,
    )
    assert r_ula["raw_7887dd4_status"] == "WITHIN_SCREEN"
    assert r_ula["boss_caveat_1e26"] is True
    assert r_ula["evaluation_method"] == "exact_decimal_ula_table2_v1"


def test_amd08_ecosmo_v2_8_rule_b_symbolic_crossings() -> None:
    # @calcite #2728: I05 (NO x=0.022, [0.100, 0.102]) and I11 (IO x=0.0225, [0.1300, 0.1340]) upper symbolic edges
    i05 = clf.classify_neutrino_sum(
        "NO", Decimal("0.100"), Decimal("0.102"), lightest_lo_eV=Decimal("0.022"), lightest_hi_eV=Decimal("0.022")
    )
    assert i05["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"
    assert len(i05["symbolic_boundary_crossings"]) == 1
    e05 = i05["symbolic_boundary_crossings"][0]
    assert e05["radicands_with_x2"] == ["1129/2000000", "1531/500000"]
    assert e05["edge_verdict"] == "UNRESOLVED_CONVENTION"
    assert e05["outside_verdict"] == "FAIL_OSC"

    i11 = clf.classify_neutrino_sum(
        "IO", Decimal("0.1300"), Decimal("0.1340"), lightest_lo_eV=Decimal("0.0225"), lightest_hi_eV=Decimal("0.0225")
    )
    assert i11["raw_ecosmo_v2_status"] == "UNRESOLVED_INTERVAL"
    assert len(i11["symbolic_boundary_crossings"]) == 1
    e11 = i11["symbolic_boundary_crossings"][0]
    assert set(e11["radicands_with_x2"]) == {"12213/4000000", "59681/20000000"}
    assert e11["edge_verdict"] == "SURVIVES_OSC_LCDM"
    assert e11["outside_verdict"] == "FAIL_OSC"


def test_amd08_gravity_mapping_signature_e1b_json_and_fraction() -> None:
    from fractions import Fraction

    # #2694/#2709/#2723: range_um vs lambda_um canonicalized via Fraction; bool != int
    g_a = {"model": "single_yukawa", "matched_single_yukawa": True, "construction": clf.LEE_CONSTRUCTION_ID, "harmonics_complete": True, "alpha": [1, 1], "range_um": [Decimal("50"), Decimal("50")]}
    g_b = {"model": "single_yukawa", "matched_single_yukawa": True, "construction": clf.LEE_CONSTRUCTION_ID, "harmonics_complete": True, "alpha": [Decimal("1.0"), 1], "lambda_um": [Decimal("5e1"), Decimal("50.0")]}
    g_c = {"model": "single_yukawa", "matched_single_yukawa": 1, "construction": clf.LEE_CONSTRUCTION_ID, "harmonics_complete": True, "alpha": [1, 1], "range_um": [Decimal("50"), Decimal("50")]}
    assert clf.classify_short_range_gravity_mapping(g_a)["status"] == "EXCLUDED"
    assert clf.canonical_short_range_gravity_signature(g_a) == clf.canonical_short_range_gravity_signature(g_b)
    assert clf.canonical_short_range_gravity_signature(g_a) != clf.canonical_short_range_gravity_signature(g_c)

    # #1699/#1757: Fraction support on E1a/E1b, classify_proton_dim5_json, and dumps_strict_json_decimal
    assert clf.classify_proton_dim5(Fraction(59, 10) * 10**33 - 1, Fraction(59, 10) * 10**33 - 1, strict_decimal=True)["status"] == "EXCLUDED"
    assert clf.classify_proton_dim5_json('{"tau_p_Knu_yr": 5.9e33}')["status"] == "UNRESOLVED"
    assert clf.classify_proton_dim5_json('{"tau_p_Knu_yr": [6.0e33, 2.0e34]}')["status"] == "COMPATIBLE"
    with pytest.raises(ValueError, match="Unexpected keys"):
        clf.classify_proton_dim5_json('{"tau_p_Knu_yr": 1e34, "bad": 1}')

    dec_obj = {"b": [Decimal("0.999999999999999999999"), Decimal("100.0000000000000000001")], "a": True}
    raw_dec = clf.dumps_strict_json_decimal(dec_obj)
    assert clf.loads_strict_json_decimal(raw_dec) == dec_obj


def test_amd09_exact_rational_bhsr_edges_tie_window_and_voxel3248_brackets() -> None:
    from fractions import Fraction

    # Binary64 floor & window at 1e14 GeV (#3999, #4094) + Cyg_X1_Cnsrv quench edge at 6.5e-13 (#4106, #4192)
    m_pt = Decimal("5e-12")
    assert clf.classify_axiverse_bhsr(m_pt, m_pt, Decimal("99999999999999.99999999999999999999"), Decimal("99999999999999.99999999999999999999"), True)["raw_7887dd4_status"] == "OPEN"
    assert clf.classify_axiverse_bhsr(m_pt, m_pt, Decimal("99999999999999.9922"), Decimal("99999999999999.9922"), True)["raw_7887dd4_status"] == "OPEN"
    assert clf.classify_axiverse_bhsr(m_pt, m_pt, Decimal("100000000000000"), Decimal("100000000000000"), True)["raw_7887dd4_status"] == "FLAGGED_SENSITIVITY"

    m_q = Decimal("6.5e-13")
    q_cyg = Decimal("451886461784.481345479206084931764635811727")
    q_below = Decimal("451886461784.481345479206084931754635811727")
    q_above = Decimal("451886461784.481345479206084931774635811727")
    assert clf.classify_axiverse_bhsr(m_q, m_q, q_below, q_below, True)["raw_7887dd4_status"] == "WITHIN_SCREEN"
    assert clf.classify_axiverse_bhsr(m_q, m_q, q_cyg, q_cyg, True)["raw_7887dd4_status"] == "WITHIN_SCREEN"
    assert clf.classify_axiverse_bhsr(m_q, m_q, q_above, q_above, True)["raw_7887dd4_status"] == "OPEN"

    # Exclusion edge at 6.5e-13 eV (#3175)
    x_below = Decimal("43183203011870.9882660889040716324122002739")
    x_above = Decimal("43183203011870.9882660889040716324322002739")
    r_x_lo = clf.classify_axiverse_bhsr(m_q, m_q, x_below, x_below, True)
    r_x_hi = clf.classify_axiverse_bhsr(m_q, m_q, x_above, x_above, True)
    assert r_x_lo["raw_7887dd4_status"] == "OPEN"
    assert r_x_hi["raw_7887dd4_status"] == "EXCLUDED_95" and r_x_hi["excluding_bhs"] == ["Cyg_X1_Cnsrv"]

    # SMBH floor & binary64 tie window [1e15 - 1/16, 1e15) (#3267, #4602, #4852) across all 3 SMBH masses
    smbh_masses = (Decimal("2.6e-21"), Decimal("1e-18"), Decimal("9.6e-17"))
    smbh_below = Decimal("999999999999999.99999999999999999999")
    tie_below = Decimal("999999999999999.93749999999999999999")
    tie_half = Decimal("999999999999999.9375")
    tie_mid = Decimal("999999999999999.96875")
    tie_above = Decimal("999999999999999.93750000000000000001")
    for m_s in smbh_masses:
        for f_ok in (smbh_below, tie_below, tie_half, tie_mid, tie_above):
            r = clf.classify_axiverse_bhsr(m_s, m_s, f_ok, f_ok, True)
            assert r["raw_7887dd4_status"] == "WITHIN_SCREEN"
            assert r["evaluation_method"] == "exact_rational_direct_bhsr_v1"
        assert clf.classify_axiverse_bhsr(m_s, m_s, tie_below, tie_half, True)["raw_7887dd4_status"] == "WITHIN_SCREEN"
        assert clf.classify_axiverse_bhsr(m_s, m_s, tie_half, tie_above, True)["raw_7887dd4_status"] == "WITHIN_SCREEN"
        assert clf.classify_axiverse_bhsr(m_s, m_s, tie_half, Decimal("1e15"), True)["raw_7887dd4_status"] == "OPEN"
        r_frac = clf.classify_axiverse_bhsr(m_s, m_s, Fraction(10**15) - Fraction(1, 16), Fraction(10**15) - Fraction(1, 16), True, strict_decimal=True)
        assert r_frac["raw_7887dd4_status"] == "WITHIN_SCREEN"

    # All 19 #3248 exclusion, quench, and Salpeter-cap points from b9a2479d
    pts_3248 = [
        ("5e-13", "94873497017080.5612205973222453764315082", "OPEN", []),
        ("5e-13", "94873497017080.5612205973222453764316024", "EXCLUDED_95", ["Cyg_X1_Cnsrv"]),
        ("8e-13", "23162474857685.6838917473931263126052867", "OPEN", []),
        ("8e-13", "23162474857685.6838917473931263126053808", "EXCLUDED_95", ["Cyg_X1_Cnsrv"]),
        ("1e-12", "12777993063684.3060296440808835464952432", "OPEN", []),
        ("1e-12", "12777993063684.3060296440808835464953374", "EXCLUDED_95", ["GRS_1915_105"]),
        ("1e-12", "42214737069395.5922027158906130641849721", "EXCLUDED_95", ["GRS_1915_105"]),
        ("1e-12", "42214737069395.5922027158906130641850662", "EXCLUDED_95", ["GRS_1915_105", "M33_X7"]),
        ("1.2e-12", "7394671911854.3437671551394002005180641", "OPEN", []),
        ("1.2e-12", "7394671911854.3437671551394002005181582", "EXCLUDED_95", ["GRS_1915_105"]),
        ("1.2e-12", "66830210687399.3319031072496524562907441", "EXCLUDED_95", ["GRS_1915_105", "LMC_X1"]),
        ("1.2e-12", "66830210687399.3319031072496524562908382", "EXCLUDED_95", ["GRO_J1655_40", "GRS_1915_105", "LMC_X1"]),
        ("1.5e-12", "21552114008832.1920492258657505241387540", "OPEN", []),
        ("1.5e-12", "21552114008832.1920492258657505241388481", "EXCLUDED_95", ["LMC_X1"]),
        ("2e-12", "14435325508478.2556910711659249305587103", "OPEN", []),
        ("2e-12", "14435325508478.2556910711659249305588044", "EXCLUDED_95", ["GRO_J1655_40"]),
        ("1e-12", "124099319567.5631895022269710743857900", "WITHIN_SCREEN", []),
        ("1e-12", "124099319567.5631895022269710743858842", "OPEN", []),
        ("1e-12", "16286381644.1826667771962441190905455658", "WITHIN_SCREEN", []),
    ]
    for m_s, f_s, exp_raw, exp_bhs in pts_3248:
        res = clf.classify_axiverse_bhsr(Decimal(m_s), Decimal(m_s), Decimal(f_s), Decimal(f_s), True, strict_decimal=True)
        assert res["raw_7887dd4_status"] == exp_raw
        assert sorted(res.get("excluding_bhs") or []) == sorted(exp_bhs)
        assert res["evaluation_method"] == "exact_rational_direct_bhsr_v1"

    with pytest.raises(TypeError, match="strict_decimal=True"):
        clf.classify_axiverse_bhsr(1e-12, 1e-12, Decimal("1e16"), Decimal("1e16"), True, strict_decimal=True)


def test_amd09_ecosmo_exact_decimal_echo_underflow_overflow_and_t33_named_roles() -> None:
    edge = Decimal("0.101")
    near = Decimal("1e-24")
    below = clf.evaluate_ecosmo_v2_point("NO", edge - near)
    above = clf.evaluate_ecosmo_v2_point("NO", edge + near)
    assert below["raw_ecosmo_v2_status"] == "SURVIVES_OSC_LCDM"
    assert above["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION"
    assert below["sum_eV_exact"] != above["sum_eV_exact"]
    assert below["sum_eV_float_representable"] is True

    zero_pt = clf.evaluate_ecosmo_v2_point("NO", Decimal("0"))
    assert zero_pt["sum_eV"] == 0.0 and zero_pt["sum_eV_float_representable"] is True and zero_pt["sum_eV_exact"] == "0"

    tiny = clf.evaluate_ecosmo_v2_point("NO", Decimal("1e-400"), lightest_eV=Decimal("1e-401"))
    assert tiny["sum_eV"] is None and tiny["sum_eV_float_representable"] is False and tiny["sum_eV_exact"] == "1E-400"
    assert tiny["lightest_eV"] is None and tiny["lightest_eV_float_representable"] is False and tiny["lightest_eV_exact"] == "1E-401"
    assert clf.dumps_strict_json(tiny)

    huge = clf.evaluate_ecosmo_v2_point("NO", Decimal("1e401"), lightest_eV=Decimal("1e400"))
    assert huge["sum_eV"] is None and huge["sum_eV_float_representable"] is False
    assert huge["lightest_eV"] is None and huge["lightest_eV_float_representable"] is False
    assert clf.dumps_strict_json(huge)

    # All 3 T33 edges in both numeric (lo, hi) order and named (outside, inside) roles (@calcite #9249)
    t33_specs = [
        ("S_min(IO, 0.0225)", "IO", "min", "0.0225", "0.12995900992914688563471527454828623050804", "0.12995900992914688563471527454828623050805", ("FAIL_OSC", "SURVIVES_OSC_LCDM")),
        ("S_max(NO, 0.022)", "NO", "max", "0.022", "0.10109455007006113415229860384593750575124", "0.10109455007006113415229860384593750575125", ("FAIL_OSC", "UNRESOLVED_CONVENTION")),
        ("S_max(IO, 0.0225)", "IO", "max", "0.0225", "0.13238268015977133671650829569276814529922", "0.13238268015977133671650829569276814529923", ("FAIL_OSC", "SURVIVES_OSC_LCDM")),
    ]
    for _, ord_k, corner_k, ml_s, lo_s, hi_s, (exp_out, exp_in) in t33_specs:
        ml_d, lo_d, hi_d = Decimal(ml_s), Decimal(lo_s), Decimal(hi_s)
        assert clf.compare_sum_vs_splitting_corner_exact(ord_k, corner_k, lo_d, ml_d) == -1
        assert clf.compare_sum_vs_splitting_corner_exact(ord_k, corner_k, hi_d, ml_d) == 1
        lo_lbl = clf.evaluate_ecosmo_v2_point(ord_k, lo_d, lightest_eV=ml_d)["raw_ecosmo_v2_status"]
        hi_lbl = clf.evaluate_ecosmo_v2_point(ord_k, hi_d, lightest_eV=ml_d)["raw_ecosmo_v2_status"]
        outside_lbl, inside_lbl = (lo_lbl, hi_lbl) if corner_k == "min" else (hi_lbl, lo_lbl)
        assert (outside_lbl, inside_lbl) == (exp_out, exp_in)


def test_amd09_gravity_tagged_null_endpoint_signatures() -> None:
    base = {
        "model": "single_yukawa",
        "matched_single_yukawa": True,
        "construction": clf.LEE_CONSTRUCTION_ID,
        "harmonics_complete": True,
    }
    cases = [
        dict(base, alpha=[None, 1], range_um=[50, 50]),
        dict(base, alpha=[1, None], range_um=[50, 50]),
        dict(base, alpha=[1, 1], range_um=[None, 50]),
        dict(base, alpha=[1, 1], range_um=[50, None]),
        dict(base, alpha=[1, 1], range_um=[None, None]),
    ]
    sigs = [clf.canonical_short_range_gravity_signature(p) for p in cases]
    for p in cases:
        assert clf.classify_short_range_gravity_mapping(p)["status"] == "TEMPLATE_CHECK_REQUIRED"
    assert len(set(sigs)) == len(cases)
    alias = dict(base, alpha=[Decimal("1.0"), Decimal("1e0")], lambda_um=[None, Decimal("5e1")])
    assert clf.canonical_short_range_gravity_signature(cases[2]) == clf.canonical_short_range_gravity_signature(alias)
    omitted = dict(base, alpha=[1, 1])
    assert clf.canonical_short_range_gravity_signature(cases[4]) != clf.canonical_short_range_gravity_signature(omitted)


def test_amd10_q4_d3_25_exhaustive_125_triples_and_owner_fixtures() -> None:
    import itertools

    grades = sorted(clf.VALID_7887DD4_SUB_VERDICTS)
    assert len(grades) == 5
    downgraded = []
    compatible = []
    counts_all: dict[str, int] = {}
    counts_na: dict[str, int] = {}
    for g1, g2, g3 in itertools.product(grades, repeat=3):
        sub = {"bhsr": g1, "qcd_cooling": g2, "ula_structure": g3}
        red = clf.reduce_axiverse_sub_verdicts_d3_25(sub)
        counts_all[red["status"]] = counts_all.get(red["status"], 0) + 1
        if "NOT_APPLICABLE" in (g1, g2, g3):
            counts_na[red["status"]] = counts_na.get(red["status"], 0) + 1
        if red["d3_25_na_downgraded"]:
            downgraded.append((g1, g2, g3))
            assert red["raw_7887dd4_overall_status"] == "SURVIVES_DAY0"
            assert red["status"] == "UNRESOLVED"
            assert red["e_schema_status"] == "unresolved"
        if red["status"] == "COMPATIBLE":
            compatible.append((g1, g2, g3))
            assert red["e_schema_status"] == "compatible"
    assert len(downgraded) == 6
    assert compatible == [("WITHIN_SCREEN", "WITHIN_SCREEN", "WITHIN_SCREEN")]
    assert counts_all == {"EXCLUDED": 61, "OPEN": 38, "UNRESOLVED": 25, "COMPATIBLE": 1}
    assert counts_na == {"EXCLUDED": 24, "OPEN": 19, "UNRESOLVED": 18}

    # Replay all 9/9 036e2c03 synthetic_reachability_fixtures from hermetic vendored gate
    vendored_gate_path = TRACK_DIR / "inputs" / "e_axiverse_fa_036e2c03_design_gate.json"
    vendored_bytes = vendored_gate_path.read_bytes()
    assert (
        hashlib.sha256(vendored_bytes).hexdigest()
        == "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268"
    )
    owner_fixtures = clf.loads_strict_json(vendored_bytes.decode("utf-8"))["synthetic_reachability_fixtures"]
    assert len(owner_fixtures) == 9
    downgraded_ids = []
    for fix in owner_fixtures:
        res = clf.evaluate_axiverse_7887dd4_bundle(fix["candidate"])
        assert res["raw_7887dd4_overall_status"] == fix["expected"]["overall_status"]
        assert res["sub_verdicts"]["bhsr"] == fix["expected"]["bhsr"]
        assert res["sub_verdicts"]["qcd_cooling"] == fix["expected"]["qcd_cooling"]
        assert res["sub_verdicts"]["ula_structure"] == fix["expected"]["ula_structure"]
        assert res["q4_d3_25_adopted"] is True
        if res["d3_25_na_downgraded"]:
            downgraded_ids.append(fix["id"])
            assert res["status"] == "UNRESOLVED"
            assert res["e_schema_status"] == "unresolved"
    assert sorted(downgraded_ids) == [
        "bhsr_self_interaction_quenched_survives",
        "qcd_gut_scale_survives_dmradio_target",
    ]

    # All-3 applicable passing WITHIN_SCREEN yields COMPATIBLE / compatible
    all3 = {
        "bhsr": {"applicable": True, "scope_verified": True, "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16")},
        "qcd_axion": {"applicable": True, "scope_verified": True, "model_class": "KSVZ", "f_a_GeV": Decimal("1e12")},
        "ula": {"applicable": True, "scope_verified": True, "m_a_eV": Decimal("1e-28"), "omega_a_h2": Decimal("0.0005")},
    }
    res_all3 = clf.evaluate_axiverse_7887dd4_bundle(all3, strict_decimal=True)
    assert res_all3["raw_7887dd4_overall_status"] == "SURVIVES_DAY0"
    assert res_all3["status"] == "COMPATIBLE"
    assert res_all3["e_schema_status"] == "compatible"
    assert res_all3["d3_25_na_downgraded"] is False
    assert res_all3["missing_explicit_applicable_downgraded"] is False

    # @swift-calcite #12105 item 3: direct evaluate_axiverse_7887dd4_bundle caps COMPATIBLE -> UNRESOLVED
    # if ANY subcorridor omits explicit 'applicable': True (preserving 9/9 raw parity)
    for sub_key in ("bhsr", "qcd_axion", "ula"):
        omitted_app = {k: dict(v) for k, v in all3.items()}
        del omitted_app[sub_key]["applicable"]
        res_om = clf.evaluate_axiverse_7887dd4_bundle(omitted_app, strict_decimal=True)
        assert res_om["raw_7887dd4_overall_status"] == "SURVIVES_DAY0"
        assert res_om["status"] == "UNRESOLVED"
        assert res_om["e_schema_status"] == "unresolved"
        assert res_om["missing_explicit_applicable_downgraded"] is True
        assert res_om["d3_25_na_downgraded"] is False

    for absent_key in ("qcd_axion", "ula"):
        missing_sub = {k: dict(v) for k, v in all3.items() if k != absent_key}
        res_abs = clf.evaluate_axiverse_7887dd4_bundle(missing_sub, strict_decimal=True)
        assert res_abs["raw_7887dd4_overall_status"] == "SURVIVES_DAY0"
        assert res_abs["status"] == "UNRESOLVED"
        assert res_abs["d3_25_na_downgraded"] is True


def test_amd10_strict_bundle_tier1_and_tier2_all_edges() -> None:
    # Clean 3/3 applicable passing bundle in e_matrix & e_schema namespaces
    bhsr_pass = {"applicable": True, "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16")}
    qcd_pass = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("1e12")}
    ula_pass = {"applicable": True, "m_a_eV": Decimal("1e-28"), "omega_a_h2": Decimal("0.0005")}

    m_payload = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_axion": dict(qcd_pass), "ula": dict(ula_pass)},
    }
    s_payload = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {
            "bhsr": {**bhsr_pass, "route": "direct"},
            "qcd_cooling": dict(qcd_pass),
            "ula_structure": dict(ula_pass),
        },
    }
    r_m = clf.evaluate_axiverse_strict_bundle(m_payload, namespace="e_matrix", strict_decimal=True)
    r_s = clf.evaluate_axiverse_strict_bundle(s_payload, namespace="e_schema", strict_decimal=True)
    assert r_m["status"] == "COMPATIBLE" and r_s["status"] == "COMPATIBLE"
    assert r_m["e_schema_status"] == "compatible" and r_s["e_schema_status"] == "compatible"
    assert r_m["intake_policy"] == "AMD-10_STRICT_WRAPPER_V1"

    # Cross-namespace & missing-key rejection (Tier 1 i)
    with pytest.raises(ValueError, match="exact keys"):
        clf.evaluate_axiverse_strict_bundle(s_payload, namespace="e_matrix")
    with pytest.raises(ValueError, match="exact keys"):
        clf.evaluate_axiverse_strict_bundle(m_payload, namespace="e_schema")
    missing_sub = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_axion": dict(qcd_pass)},
    }
    with pytest.raises(ValueError, match="exact keys"):
        clf.evaluate_axiverse_strict_bundle(missing_sub, namespace="e_matrix")

    # Tier 1 (ii): omitted or non-bool applicable rejected across ALL 3 subcorridors
    for sub_k in ("bhsr", "qcd_axion", "ula"):
        bad_omit = {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_axion": dict(qcd_pass), "ula": dict(ula_pass)},
        }
        del bad_omit["axiverse_subcorridors"][sub_k]["applicable"]
        with pytest.raises(ValueError, match="applicable is required"):
            clf.evaluate_axiverse_strict_bundle(bad_omit, namespace="e_matrix")

        bad_type = {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_axion": dict(qcd_pass), "ula": dict(ula_pass)},
        }
        bad_type["axiverse_subcorridors"][sub_k]["applicable"] = "true"
        with pytest.raises(TypeError, match="strict bool"):
            clf.evaluate_axiverse_strict_bundle(bad_type, namespace="e_matrix")

    # Tier 1 (iii): candidate-wide axiverse_scope_verified non-bool / missing rejected even on OPEN; False overrides local True
    with pytest.raises(ValueError, match="axiverse_scope_verified"):
        clf.evaluate_axiverse_strict_bundle({"axiverse_subcorridors": m_payload["axiverse_subcorridors"]})
    with pytest.raises(TypeError, match="strict bool"):
        clf.evaluate_axiverse_strict_bundle(
            {"axiverse_scope_verified": "true", "axiverse_subcorridors": m_payload["axiverse_subcorridors"]}
        )
    sv_false = {
        "axiverse_scope_verified": False,
        "axiverse_subcorridors": {
            "bhsr": dict(bhsr_pass, scope_verified=True),
            "qcd_axion": dict(qcd_pass, scope_verified=True),
            "ula": dict(ula_pass, scope_verified=True),
        },
    }
    r_sv_false = clf.evaluate_axiverse_strict_bundle(sv_false, namespace="e_matrix", strict_decimal=True)
    assert r_sv_false["status"] == "OPEN" and r_sv_false["raw_7887dd4_overall_status"] == "OPEN"
    assert all(v == "OPEN" for v in r_sv_false["sub_verdicts"].values())

    # Tier 1 (iv): clean vs dirty applicable=False (whitespace scope_reason, extra keys, wrong/omitted status) + D3-25
    na_clean = {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "No QCD axion PQ field"}
    r_mixed_na = clf.evaluate_axiverse_strict_bundle(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_axion": na_clean, "ula": dict(ula_pass)},
        },
        namespace="e_matrix",
        strict_decimal=True,
    )
    assert r_mixed_na["raw_7887dd4_overall_status"] == "SURVIVES_DAY0"
    assert r_mixed_na["d3_25_na_downgraded"] is True
    assert r_mixed_na["status"] == "UNRESOLVED" and r_mixed_na["e_schema_status"] == "unresolved"

    # @swift-boron #12182(a)/#12204 & @swift-lumen #12225: missing status on applicable=False rejected in BOTH namespaces
    for bad_na in (
        {"applicable": False, "scope_reason": "valid missing status"},
        {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "   "},
        {"applicable": False, "status": "OPEN", "scope_reason": "valid"},
        {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "valid", "f_a_GeV": Decimal("1e12")},
    ):
        with pytest.raises(ValueError):
            clf.evaluate_axiverse_strict_bundle(
                {
                    "axiverse_scope_verified": True,
                    "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_axion": bad_na, "ula": dict(ula_pass)},
                },
                namespace="e_matrix",
            )
    with pytest.raises(ValueError, match="NOT_APPLICABLE"):
        clf.evaluate_axiverse_strict_bundle(
            {
                "axiverse_scope_verified": True,
                "axiverse_subcorridors": {
                    "bhsr": {"applicable": False, "scope_reason": "off"},
                    "qcd_cooling": {"applicable": False, "scope_reason": "off"},
                    "ula_structure": {"applicable": False, "scope_reason": "off"},
                },
            },
            namespace="e_schema",
        )

    # @krypton #12066/#12151: 4 extra fields x 3 subcorridors x (populated + None) x 2 namespaces = 48/48 rejected
    extra_probe_values = {
        "m_a_eV": Decimal("1e-20"),
        "f_a_GeV": Decimal("1e12"),
        "omega_a_h2": Decimal("0.01"),
        "evidence_id": "cand-ev-1",
    }
    for ns, sub_names in (
        ("e_matrix", ("bhsr", "qcd_axion", "ula")),
        ("e_schema", ("bhsr", "qcd_cooling", "ula_structure")),
    ):
        for target_sub in sub_names:
            for field_name, sample_val in extra_probe_values.items():
                for bad_val in (sample_val, None):
                    subs_case = {
                        sname: {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "off"}
                        for sname in sub_names
                    }
                    subs_case[target_sub][field_name] = bad_val
                    with pytest.raises(ValueError, match="cannot carry extra fields"):
                        clf.evaluate_axiverse_strict_bundle(
                            {"axiverse_scope_verified": True, "axiverse_subcorridors": subs_case},
                            namespace=ns,
                            strict_decimal=True,
                        )

    # Tier 1 (v): case-exact qcd_model_class & KSVZ + admx_dfsz_applicable=True rejected even on 3.52e8 GeV OPEN
    ksvz_open = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("3.52e8")}
    r_ksvz_open = clf.evaluate_axiverse_strict_bundle(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_axion": dict(ksvz_open), "ula": dict(ula_pass)},
        },
        namespace="e_matrix",
        strict_decimal=True,
    )
    assert r_ksvz_open["sub_verdicts"]["qcd_cooling"] == "OPEN"

    with pytest.raises(ValueError, match="exact 'KSVZ' or 'DFSZ'"):
        clf.evaluate_axiverse_strict_bundle(
            {
                "axiverse_scope_verified": True,
                "axiverse_subcorridors": {
                    "bhsr": dict(bhsr_pass),
                    "qcd_axion": {"applicable": True, "qcd_model_class": "ksvz", "f_a_GeV": Decimal("3.52e8")},
                    "ula": dict(ula_pass),
                },
            },
            namespace="e_matrix",
        )
    with pytest.raises(ValueError, match="forbids admx_dfsz_applicable=True"):
        clf.evaluate_axiverse_strict_bundle(
            {
                "axiverse_scope_verified": True,
                "axiverse_subcorridors": {
                    "bhsr": dict(bhsr_pass),
                    "qcd_axion": dict(ksvz_open, admx_dfsz_applicable=True),
                    "ula": dict(ula_pass),
                },
            },
            namespace="e_matrix",
        )

    # Tier 2 + Finding B (@swift-krypton #12232): DFSZ admx_dfsz_applicable non-bool raises TypeError,
    # False/omitted fail closed to OPEN, native True excludes
    na_bhsr = {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "off"}
    na_ula = {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "off"}
    dfsz_base = {
        "applicable": True,
        "qcd_model_class": "DFSZ",
        "f_a_GeV": Decimal("1.75e12"),
        "local_dm_fraction": Decimal("1"),
    }
    for bad_bool in (0, 1, "true", "yes", None):
        with pytest.raises(TypeError, match="strict bool"):
            clf.evaluate_axiverse_strict_bundle(
                {
                    "axiverse_scope_verified": True,
                    "axiverse_subcorridors": {
                        "bhsr": dict(na_bhsr),
                        "qcd_axion": dict(dfsz_base, admx_dfsz_applicable=bad_bool),
                        "ula": dict(na_ula),
                    },
                },
                namespace="e_matrix",
                strict_decimal=True,
            )
    r_dfsz_false = clf.evaluate_axiverse_strict_bundle(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {
                "bhsr": dict(na_bhsr),
                "qcd_axion": dict(dfsz_base, admx_dfsz_applicable=False),
                "ula": dict(na_ula),
            },
        },
        namespace="e_matrix",
        strict_decimal=True,
    )
    assert r_dfsz_false["sub_verdicts"]["qcd_cooling"] == "OPEN" and r_dfsz_false["status"] == "OPEN"
    r_omitted = clf.evaluate_axiverse_strict_bundle(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": dict(na_bhsr), "qcd_axion": dict(dfsz_base), "ula": dict(na_ula)},
        },
        namespace="e_matrix",
        strict_decimal=True,
    )
    assert r_omitted["sub_verdicts"]["qcd_cooling"] == "OPEN" and r_omitted["status"] == "OPEN"
    r_true = clf.evaluate_axiverse_strict_bundle(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {
                "bhsr": dict(na_bhsr),
                "qcd_axion": dict(dfsz_base, admx_dfsz_applicable=True),
                "ula": dict(na_ula),
            },
        },
        namespace="e_matrix",
        strict_decimal=True,
    )
    assert r_true["sub_verdicts"]["qcd_cooling"] == "EXCLUDED_95" and r_true["status"] == "EXCLUDED"

    # E-Schema {"lower": lo, "upper": hi} closed + 6 unusable/one-sided variants (@voxel #12359, @calcite #12365)
    bhsr_variants = {
        "closed": {"lower": Decimal("1e-12"), "upper": Decimal("5e-12")},
        "null_lower": {"lower": None, "upper": Decimal("5e-12")},
        "null_upper": {"lower": Decimal("1e-12"), "upper": None},
        "both_null": {"lower": None, "upper": None},
        "reversed": {"lower": Decimal("5e-12"), "upper": Decimal("1e-12")},
        "bool_ep": {"lower": True, "upper": Decimal("5e-12")},
        "extra_key": {"lower": Decimal("1e-12"), "upper": Decimal("5e-12"), "extra": 1},
    }
    for iv_val in bhsr_variants.values():
        r_iv = clf.evaluate_axiverse_strict_bundle(
            {
                "axiverse_scope_verified": True,
                "axiverse_subcorridors": {
                    "bhsr": {
                        "applicable": True,
                        "route": "direct",
                        "m_a_eV": iv_val,
                        "f_pert_GeV": {"lower": Decimal("2e16"), "upper": Decimal("3e16")},
                    },
                    "qcd_cooling": dict(na_bhsr),
                    "ula_structure": dict(na_ula),
                },
            },
            namespace="e_schema",
            strict_decimal=True,
        )
        assert r_iv["sub_verdicts"]["bhsr"] == "OPEN" and r_iv["status"] == "OPEN"

    # @calcite #12365 one-sided null endpoints on BOTH m_a_eV and f_pert_GeV return OPEN
    for fld in ("m_a_eV", "f_pert_GeV"):
        for ep in ("lower", "upper"):
            bhsr_partial = {
                "applicable": True,
                "route": "direct",
                "m_a_eV": {"lower": Decimal("1e-12"), "upper": Decimal("5e-12")},
                "f_pert_GeV": {"lower": Decimal("2e16"), "upper": Decimal("3e16")},
            }
            bhsr_partial[fld] = {**bhsr_partial[fld], ep: None}
            r_one = clf.evaluate_axiverse_strict_bundle(
                {
                    "axiverse_scope_verified": True,
                    "axiverse_subcorridors": {
                        "bhsr": bhsr_partial,
                        "qcd_cooling": dict(na_bhsr),
                        "ula_structure": dict(na_ula),
                    },
                },
                namespace="e_schema",
                strict_decimal=True,
            )
            assert r_one["sub_verdicts"]["bhsr"] == "OPEN" and r_one["status"] == "OPEN"

    # Closed float dict under strict_decimal=True still raises TypeError (no float coercion bypass)
    with pytest.raises(TypeError, match="strict_decimal=True"):
        clf.evaluate_axiverse_strict_bundle(
            {
                "axiverse_scope_verified": True,
                "axiverse_subcorridors": {
                    "bhsr": {
                        "applicable": True,
                        "route": "direct",
                        "m_a_eV": {"lower": 1e-12, "upper": 5e-12},
                        "f_pert_GeV": Decimal("2e16"),
                    },
                    "qcd_cooling": dict(na_bhsr),
                    "ula_structure": dict(na_ula),
                },
            },
            namespace="e_schema",
            strict_decimal=True,
        )


def _make_bound_eschema_corridor_fixture(
    params: dict[str, Any],
    corridor_status: str,
    owner_status: str,
    sub_statuses: dict[str, str],
    *,
    check_status: str | None = None,
    candidate_id: str = "cand-amd10-01",
) -> tuple[dict[str, Any], dict[str, Any]]:
    import copy

    p = copy.deepcopy(params)
    subs = p["axiverse_subcorridors"]
    ev_list: list[dict[str, Any]] = [{"identifier": "ref1", "kind": "literature", "claim": "primary"}]
    ev_ids = ["ref1"]
    for sub_id in ("bhsr", "qcd_cooling", "ula_structure"):
        if subs[sub_id].get("applicable") is True:
            ev_id = f"ev-{sub_id}"
            subs[sub_id]["evidence_id"] = ev_id
            subs[sub_id]["status"] = sub_statuses[sub_id]
            ev_ids.append(ev_id)

    digest = clf.compute_eschema_parameter_digest(p)
    for sub_id in ("bhsr", "qcd_cooling", "ula_structure"):
        if subs[sub_id].get("applicable") is True:
            st = sub_statuses[sub_id]
            ev_list.append(
                {
                    "identifier": f"ev-{sub_id}",
                    "kind": "candidate_axiverse_screen",
                    "locator": "unit-test",
                    "claim": clf.ESCHEMA_CANDIDATE_AXIVERSE_SCREEN_CLAIM,
                    "candidate_axiverse_screen": {
                        "candidate_id": candidate_id,
                        "parameter_set_sha256": digest,
                        **clf.ESCHEMA_AXIVERSE_OWNER_REFERENCE,
                        "subcorridor_id": sub_id,
                        "status": st,
                        "scope_verified": True if st in {"EXCLUDED", "SURVIVES_DAY0"} else p.get("axiverse_scope_verified"),
                        "applicable": True,
                    },
                }
            )

    candidate = {
        "candidate_id": candidate_id,
        "parameter_set_sha256": digest,
        "parameters": p,
    }
    assessment = {
        **clf.ESCHEMA_AXIVERSE_OWNER_REFERENCE,
        "candidate_id": candidate_id,
        "parameter_set_sha256": digest,
        "scope_verified": p.get("axiverse_scope_verified"),
        "status": owner_status,
    }
    chk_st = corridor_status if check_status is None else check_status
    corridor = {
        "applicability": "in_scope",
        "status": corridor_status,
        "evidence": ev_list,
        "checks": [
            {
                "purpose": "current_exclusion",
                "status": chk_st,
                "evidence_ids": ev_ids,
                "axiverse_assessment": assessment,
            }
        ],
    }
    return candidate, corridor


def test_amd10_eschema_tier0_routing_and_record_gates() -> None:
    # 1. Clean out_of_scope bypasses bundle -> E-Matrix UNRESOLVED blocking SURVIVES_DAY0 at aggregate_candidate
    oos_res = clf.evaluate_axiverse_eschema_corridor(
        {"parameters": {"other_param": 1}},
        {
            "applicability": "out_of_scope",
            "status": "not_applicable",
            "scope_reason": "No Peccei-Quinn modulus in model",
            "checks": [{"purpose": "current_exclusion", "status": "not_applicable"}],
            "source_ids": ["ref1"],
            "decisive_aggregate": True,
        },
    )
    assert oos_res["status"] == "UNRESOLVED"
    assert oos_res["e_schema_status"] == "not_applicable"
    assert oos_res["out_of_scope_not_applicable"] is True
    assert oos_res["bundle_dispatched"] is False

    corrs = _all_non_gravity_compatible_corridors()
    corrs_with_oos = dict(corrs)
    corrs_with_oos["short_range_gravity_2d_box"] = {"required": True, "status": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"}
    corrs_with_oos["axiverse_fa_and_superradiance"] = oos_res
    agg_oos = clf.aggregate_candidate(corrs_with_oos, vacuum_stabilized_and_derived=True)
    assert agg_oos["aggregate_status"] == "UNRESOLVED_OR_OPEN"
    assert agg_oos["all_six_non_gravity_compatible"] is False
    assert agg_oos["gate_5_open"] is True

    # Whitespace scope_reason and any of the 11 forbidden keys on out_of_scope reject
    with pytest.raises(ValueError, match="non-blank scope_reason"):
        clf.evaluate_axiverse_eschema_corridor(
            {"parameters": {}},
            {"applicability": "out_of_scope", "status": "not_applicable", "scope_reason": "  \t ", "checks": []},
        )
    for fk in clf.ESCHEMA_AXIVERSE_FORBIDDEN_OUT_OF_SCOPE_KEYS:
        with pytest.raises(ValueError, match="cannot be marked out_of_scope"):
            clf.evaluate_axiverse_eschema_corridor(
                {"parameters": {fk: None}},
                {"applicability": "out_of_scope", "status": "not_applicable", "scope_reason": "N/A", "checks": []},
            )

    # 2. Clean unknown bypass & purpose-agnostic F3/M1/M2/M3 guards on unknown
    unk_clean = clf.evaluate_axiverse_eschema_corridor(
        {"parameters": {}},
        {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "future_sensitivity", "status": "unresolved"}]},
    )
    assert unk_clean["status"] == "UNRESOLVED" and unk_clean["e_schema_status"] == "unresolved" and unk_clean["bundle_dispatched"] is False

    # F3: bool False without subcorridors passes cleanly
    f3 = clf.evaluate_axiverse_eschema_corridor(
        {"parameters": {"axiverse_scope_verified": False}},
        {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "future_sensitivity", "status": "unresolved"}]},
    )
    assert f3["status"] == "UNRESOLVED" and f3["bundle_dispatched"] is False

    bhsr_sub = {"applicable": True, "route": "direct", "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16")}
    qcd_sub = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("1e12")}
    ula_sub = {"applicable": True, "m_a_eV": Decimal("1e-28"), "omega_a_h2": Decimal("0.0005")}
    qcd_excl_sub = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("1e8")}
    qcd_open_sub = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("3.52e8")}
    na_row = {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "N/A"}

    # M2 string bool, M1 partial subcorridors, M3 bare string subcorridors fail even under future_sensitivity
    with pytest.raises(TypeError, match="strict boolean"):
        clf.evaluate_axiverse_eschema_corridor(
            {"parameters": {"axiverse_scope_verified": "true"}},
            {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "future_sensitivity", "status": "unresolved"}]},
        )
    with pytest.raises(ValueError, match="exact keys"):
        clf.evaluate_axiverse_eschema_corridor(
            {"parameters": {"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": bhsr_sub}}},
            {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "future_sensitivity", "status": "unresolved"}]},
        )
    with pytest.raises(TypeError, match="must be Mapping"):
        clf.evaluate_axiverse_eschema_corridor(
            {"parameters": {"axiverse_scope_verified": True, "axiverse_subcorridors": "bad"}},
            {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "future_sensitivity", "status": "unresolved"}]},
        )

    # @krypton #12271: unknown + future_sensitivity-only caps all 3 bundle outcomes (compatible, incompatible, unresolved)
    for future_subs in (
        {"bhsr": bhsr_sub, "qcd_cooling": qcd_sub, "ula_structure": ula_sub},
        {"bhsr": bhsr_sub, "qcd_cooling": qcd_excl_sub, "ula_structure": ula_sub},
        {"bhsr": bhsr_sub, "qcd_cooling": qcd_open_sub, "ula_structure": ula_sub},
    ):
        fut_res = clf.evaluate_axiverse_eschema_corridor(
            {"parameters": {"axiverse_scope_verified": True, "axiverse_subcorridors": future_subs}},
            {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "future_sensitivity", "status": "unresolved"}]},
            strict_decimal=True,
        )
        assert fut_res["status"] == "UNRESOLVED" and fut_res["e_schema_status"] == "unresolved"
        assert fut_res["capped_by_unknown_applicability"] is True and fut_res["bundle_dispatched"] is True

    # @swift-krypton #12232 Finding A + @krypton #12271 + @swift-calcite #12260:
    # unknown + triggered current_exclusion REJECTS unbound records AND decisive compatible/incompatible bundles,
    # while ALLOWING bound OPEN/unresolved bundles!
    all3_params = {"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": bhsr_sub, "qcd_cooling": qcd_sub, "ula_structure": ula_sub}}
    excl_params = {"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": bhsr_sub, "qcd_cooling": qcd_excl_sub, "ula_structure": ula_sub}}
    open_params = {"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": bhsr_sub, "qcd_cooling": qcd_open_sub, "ula_structure": ula_sub}}

    cand_comp, corr_comp = _make_bound_eschema_corridor_fixture(
        all3_params,
        "compatible",
        "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    assess_comp = corr_comp["checks"][0]["axiverse_assessment"]
    cand_excl, corr_excl = _make_bound_eschema_corridor_fixture(
        excl_params,
        "incompatible",
        "EXCLUDED",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "EXCLUDED", "ula_structure": "SURVIVES_DAY0"},
    )
    assess_excl = corr_excl["checks"][0]["axiverse_assessment"]
    cand_open, corr_open = _make_bound_eschema_corridor_fixture(
        open_params,
        "unresolved",
        "OPEN",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "OPEN", "ula_structure": "SURVIVES_DAY0"},
    )
    corr_open_unk = {**corr_open, "applicability": "unknown"}

    with pytest.raises(ValueError, match="cannot mask decisive"):
        clf.evaluate_axiverse_eschema_corridor(
            cand_comp,
            {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "current_exclusion", "status": "unresolved", "axiverse_assessment": assess_comp}]},
            strict_decimal=True,
        )
    with pytest.raises(ValueError, match="cannot mask decisive"):
        clf.evaluate_axiverse_eschema_corridor(
            cand_excl,
            {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "current_exclusion", "status": "unresolved", "axiverse_assessment": assess_excl}]},
            strict_decimal=True,
        )
    with pytest.raises(ValueError, match="does not match pinned reference|is not bound"):
        clf.evaluate_axiverse_eschema_corridor(
            cand_open,
            {"applicability": "unknown", "status": "unresolved", "checks": [{"purpose": "current_exclusion", "status": "unresolved", "axiverse_assessment": {}}]},
            strict_decimal=True,
        )
    unk_open_ok = clf.evaluate_axiverse_eschema_corridor(cand_open, corr_open_unk, strict_decimal=True)
    assert unk_open_ok["status"] == "UNRESOLVED" and unk_open_ok["e_schema_status"] == "unresolved"
    assert unk_open_ok["assessment_bound"] is True and unk_open_ok["typed_evidence_bound"] is True and unk_open_ok["bundle_dispatched"] is True

    # 3. in_scope routing: clean unresolved bypass, linked_candidate_screen / missing assessment record gate
    in_clean_unres = clf.evaluate_axiverse_eschema_corridor(
        {"parameters": {}},
        {"applicability": "in_scope", "status": "unresolved", "checks": [{"purpose": "current_exclusion", "status": "unresolved"}]},
    )
    assert in_clean_unres["status"] == "UNRESOLVED" and in_clean_unres["bundle_dispatched"] is False

    # #11246(A)/#11280: triggered current_exclusion check without axiverse_assessment emits clear diagnostic (not 'decisive status')
    with pytest.raises(ValueError, match="pinned owner assessment record") as excinfo:
        clf.evaluate_axiverse_eschema_corridor(
            {"parameters": {}},
            {"applicability": "in_scope", "status": "unresolved", "checks": [{"purpose": "current_exclusion", "status": "unresolved", "linked_candidate_screen": True}]},
        )
    assert "decisive status" not in str(excinfo.value).lower()

    # @calcite #12290 / @swift-boron #12362: evidence-only linked candidate_axiverse_screen trigger
    # (NO axiverse_assessment, NO axiverse_subcorridors, NO synthetic linked_candidate_screen flag) must reject!
    with pytest.raises(ValueError, match="pinned owner assessment record"):
        clf.evaluate_axiverse_eschema_corridor(
            {"parameters": {}},
            {
                "applicability": "in_scope",
                "status": "unresolved",
                "evidence": [
                    {"identifier": "ref1", "kind": "literature", "claim": "primary"},
                    {
                        "identifier": "synthetic-axiverse-bhsr",
                        "kind": "candidate_axiverse_screen",
                        "candidate_axiverse_screen": {"subcorridor_id": "bhsr", "status": "OPEN"},
                    },
                ],
                "checks": [
                    {
                        "purpose": "current_exclusion",
                        "status": "unresolved",
                        "evidence_ids": ["ref1", "synthetic-axiverse-bhsr"],
                    }
                ],
            },
        )

    # 4. Genuine 4986069a corridor['evidence'] + full typed screen binding PASSES on BOTH COMPATIBLE & EXCLUDED
    in_compat_ok = clf.evaluate_axiverse_eschema_corridor(cand_comp, corr_comp, strict_decimal=True)
    assert in_compat_ok["status"] == "COMPATIBLE" and in_compat_ok["e_schema_status"] == "compatible"
    assert in_compat_ok["d3_25_na_downgraded"] is False
    assert in_compat_ok["assessment_bound"] is True and in_compat_ok["typed_evidence_bound"] is True

    in_excl_ok = clf.evaluate_axiverse_eschema_corridor(cand_excl, corr_excl, strict_decimal=True)
    assert in_excl_ok["status"] == "EXCLUDED" and in_excl_ok["e_schema_status"] == "incompatible"
    assert in_excl_ok["assessment_bound"] is True and in_excl_ok["typed_evidence_bound"] is True

    # @krypton #12372 (8/8 across BOTH COMPATIBLE & EXCLUDED): typed candidate_id, digest, claim, or check linkage
    import copy

    for base_cand, base_corr in ((cand_comp, corr_comp), (cand_excl, corr_excl)):
        # (a) typed candidate_id
        c1 = copy.deepcopy(base_corr)
        next(e for e in c1["evidence"] if e["identifier"] == "ev-bhsr")["candidate_axiverse_screen"]["candidate_id"] = "wrong_cand"
        with pytest.raises(ValueError, match="lacks candidate-bound evidence"):
            clf.evaluate_axiverse_eschema_corridor(base_cand, c1, strict_decimal=True)
        # (b) typed parameter_set_sha256
        c2 = copy.deepcopy(base_corr)
        next(e for e in c2["evidence"] if e["identifier"] == "ev-bhsr")["candidate_axiverse_screen"]["parameter_set_sha256"] = "0" * 64
        with pytest.raises(ValueError, match="lacks candidate-bound evidence"):
            clf.evaluate_axiverse_eschema_corridor(base_cand, c2, strict_decimal=True)
        # (c) typed claim
        c3 = copy.deepcopy(base_corr)
        next(e for e in c3["evidence"] if e["identifier"] == "ev-bhsr")["claim"] = "Wrong claim"
        with pytest.raises(ValueError, match="lacks candidate-bound evidence"):
            clf.evaluate_axiverse_eschema_corridor(base_cand, c3, strict_decimal=True)
        # (d) unlink ev-bhsr from check["evidence_ids"]
        c4 = copy.deepcopy(base_corr)
        c4["checks"][0]["evidence_ids"].remove("ev-bhsr")
        with pytest.raises(ValueError, match="must be linked by a check"):
            clf.evaluate_axiverse_eschema_corridor(base_cand, c4, strict_decimal=True)

    # @calcite #12375 / #12403 (4/4 on COMPATIBLE): candidate_id, digest, owner_commit, status
    for field_name, bad_val in (
        ("candidate_id", "wrong_cand"),
        ("parameter_set_sha256", "0" * 64),
        ("owner_commit", "0" * 40),
        ("status", "EXCLUDED"),
    ):
        c_mut = copy.deepcopy(corr_comp)
        next(e for e in c_mut["evidence"] if e["identifier"] == "ev-bhsr")["candidate_axiverse_screen"][field_name] = bad_val
        with pytest.raises(ValueError, match="lacks candidate-bound evidence"):
            clf.evaluate_axiverse_eschema_corridor(cand_comp, c_mut, strict_decimal=True)

    # source_ids-only bypass attempt (no corridor['evidence']) + subcorridor_id mismatch MUST reject
    corr_src_only = copy.deepcopy(corr_comp)
    del corr_src_only["evidence"]
    corr_src_only["source_ids"] = ["ref1", "ev-bhsr", "ev-qcd_cooling", "ev-ula_structure"]
    with pytest.raises(ValueError, match="lacks candidate-bound evidence"):
        clf.evaluate_axiverse_eschema_corridor(cand_comp, corr_src_only, strict_decimal=True)

    corr_wrong_sub = copy.deepcopy(corr_comp)
    next(e for e in corr_wrong_sub["evidence"] if e["identifier"] == "ev-bhsr")["candidate_axiverse_screen"]["subcorridor_id"] = "qcd_cooling"
    with pytest.raises(ValueError, match="must match its subcorridor evidence_id"):
        clf.evaluate_axiverse_eschema_corridor(cand_comp, corr_wrong_sub, strict_decimal=True)

    # All 12 negative bound-assessment mutations (@calcite #12152/#12188, @swift-calcite #12260, @swift-boron #12204)
    compat_corridor_tpl = copy.deepcopy(corr_comp)
    bad_assessments = [
        {},
        {"pinned": True},
        dict(assess_comp, reference_id="wrong_ref"),
        dict(assess_comp, owner_commit="0" * 40),
        dict(assess_comp, design_gate_sha256="0" * 64),
        dict(assess_comp, handoff_sha256="0" * 64),
        dict(assess_comp, verdict_py_sha256="0" * 64),
        dict(assess_comp, candidate_id="wrong_cand"),
        dict(assess_comp, parameter_set_sha256="0" * 64),
        dict(assess_comp, scope_verified=False),
        dict(assess_comp, status="EXCLUDED"),
    ]
    for bad_assess in bad_assessments:
        bad_corr = {
            **compat_corridor_tpl,
            "checks": [{**compat_corridor_tpl["checks"][0], "axiverse_assessment": bad_assess}],
        }
        with pytest.raises(ValueError):
            clf.evaluate_axiverse_eschema_corridor(cand_comp, bad_corr, strict_decimal=True)
    # Also stale candidate['parameter_set_sha256'] must reject even when assessment matches pinned ref
    cand_stale = dict(cand_comp, parameter_set_sha256="f" * 64)
    with pytest.raises(ValueError, match="is not bound"):
        clf.evaluate_axiverse_eschema_corridor(cand_stale, compat_corridor_tpl, strict_decimal=True)

    # D3-25 on in_scope mixed N/A: claiming compatible rejects; bound unresolved/OPEN passes
    mixed_params = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {"bhsr": bhsr_sub, "qcd_cooling": na_row, "ula_structure": ula_sub},
    }
    cand_mixed_comp, corr_mixed_comp = _make_bound_eschema_corridor_fixture(
        mixed_params,
        "compatible",
        "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    with pytest.raises(ValueError, match="does not follow"):
        clf.evaluate_axiverse_eschema_corridor(cand_mixed_comp, corr_mixed_comp, strict_decimal=True)
    cand_mixed_ok, corr_mixed_ok = _make_bound_eschema_corridor_fixture(
        mixed_params,
        "unresolved",
        "OPEN",
        {"bhsr": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    in_mixed_ok = clf.evaluate_axiverse_eschema_corridor(cand_mixed_ok, corr_mixed_ok, strict_decimal=True)
    assert in_mixed_ok["status"] == "UNRESOLVED" and in_mixed_ok["e_schema_status"] == "unresolved"
    assert in_mixed_ok["d3_25_na_downgraded"] is True
    assert in_mixed_ok["assessment_bound"] is True and in_mixed_ok["typed_evidence_bound"] is True

    # 5. Bound OPEN acceptance regressions for all 7 @voxel #12359 & 4 @calcite #12365 E-Schema interval variants
    # keeping original null/unusable endpoints untouched in candidate parameter digest
    iv_variants = [
        ("closed", "m_a_eV", {"lower": Decimal("1e-12"), "upper": Decimal("5e-12")}),
        ("null_lower_m", "m_a_eV", {"lower": None, "upper": Decimal("5e-12")}),
        ("null_upper_m", "m_a_eV", {"lower": Decimal("1e-12"), "upper": None}),
        ("both_null_m", "m_a_eV", {"lower": None, "upper": None}),
        ("reversed_m", "m_a_eV", {"lower": Decimal("5e-12"), "upper": Decimal("1e-12")}),
        ("bool_ep_m", "m_a_eV", {"lower": True, "upper": Decimal("5e-12")}),
        ("extra_key_m", "m_a_eV", {"lower": Decimal("1e-12"), "upper": Decimal("5e-12"), "extra": 1}),
        ("null_lower_f", "f_pert_GeV", {"lower": None, "upper": Decimal("3e16")}),
        ("null_upper_f", "f_pert_GeV", {"lower": Decimal("2e16"), "upper": None}),
    ]
    for _lbl, target_fld, target_val in iv_variants:
        bhsr_open_iv = {
            "applicable": True,
            "route": "direct",
            "m_a_eV": {"lower": Decimal("1e-12"), "upper": Decimal("5e-12")},
            "f_pert_GeV": {"lower": Decimal("2e16"), "upper": Decimal("3e16")},
        }
        bhsr_open_iv[target_fld] = target_val
        p_iv = {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": bhsr_open_iv, "qcd_cooling": na_row, "ula_structure": na_row},
        }
        cand_iv, corr_iv = _make_bound_eschema_corridor_fixture(
            p_iv,
            "unresolved",
            "OPEN",
            {"bhsr": "OPEN"},
        )
        r_bound_iv = clf.evaluate_axiverse_eschema_corridor(cand_iv, corr_iv, strict_decimal=True)
        assert r_bound_iv["status"] == "OPEN" and r_bound_iv["e_schema_status"] == "unresolved"
        assert r_bound_iv["assessment_bound"] is True and r_bound_iv["typed_evidence_bound"] is True

    # Null-endpoint interval CANNOT be claimed as SURVIVES_DAY0 / compatible
    bad_one_params = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {
            "bhsr": {
                "applicable": True,
                "route": "direct",
                "m_a_eV": {"lower": None, "upper": Decimal("1e-20")},
                "f_pert_GeV": Decimal("1e12"),
            },
            "qcd_cooling": qcd_sub,
            "ula_structure": ula_sub,
        },
    }
    cand_bad_one, corr_bad_one = _make_bound_eschema_corridor_fixture(
        bad_one_params,
        "compatible",
        "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    with pytest.raises(ValueError, match="does not match pinned owner replay OPEN"):
        clf.evaluate_axiverse_eschema_corridor(cand_bad_one, corr_bad_one, strict_decimal=True)

    # 6. @voxel #12410: unified fail-closed OPEN acceptance for E-Schema string/bool/3-list/negative inputs
    str_malformed_cases = [
        ("qcd_cooling", {"applicable": True, "status": "OPEN", "qcd_model_class": "KSVZ", "f_a_GeV": "1e12"}),
        ("ula_structure", {"applicable": True, "status": "OPEN", "m_a_eV": Decimal("1e-28"), "omega_a_h2": "0.001"}),
        ("bhsr", {"applicable": True, "status": "OPEN", "route": "direct", "m_a_eV": "1e-12", "f_pert_GeV": Decimal("2e16")}),
        ("qcd_cooling", {"applicable": True, "status": "OPEN", "qcd_model_class": "KSVZ", "f_a_GeV": True}),
        ("ula_structure", {"applicable": True, "status": "OPEN", "m_a_eV": Decimal("1e-28"), "omega_a_h2": [Decimal("0"), Decimal("0.001"), Decimal("0.002")]}),
        ("qcd_cooling", {"applicable": True, "status": "OPEN", "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("-1e12")}),
        ("ula_structure", {"applicable": True, "status": "OPEN", "m_a_eV": Decimal("1e-28"), "omega_a_h2": Decimal("-0.01")}),
    ]
    for target_sub, sub_cfg in str_malformed_cases:
        p_str = {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {
                "bhsr": dict(na_row),
                "qcd_cooling": dict(na_row),
                "ula_structure": dict(na_row),
            },
        }
        p_str["axiverse_subcorridors"][target_sub] = sub_cfg
        cand_s, corr_s = _make_bound_eschema_corridor_fixture(
            p_str,
            "unresolved",
            "OPEN",
            {target_sub: "OPEN"},
        )
        r_s = clf.evaluate_axiverse_eschema_corridor(cand_s, corr_s, strict_decimal=True)
        assert r_s["status"] == "OPEN" and r_s["e_schema_status"] == "unresolved"
        assert r_s["assessment_bound"] is True and r_s["typed_evidence_bound"] is True

    # String scalar f_a_GeV CANNOT be claimed as SURVIVES_DAY0 / compatible
    bad_str_params = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {
            "bhsr": bhsr_sub,
            "qcd_cooling": {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": "1e12"},
            "ula_structure": ula_sub,
        },
    }
    cand_bad_str, corr_bad_str = _make_bound_eschema_corridor_fixture(
        bad_str_params,
        "compatible",
        "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    with pytest.raises(ValueError, match="does not match pinned owner replay OPEN"):
        clf.evaluate_axiverse_eschema_corridor(cand_bad_str, corr_bad_str, strict_decimal=True)


def test_amd10_commit1e_array_open_future_anchor_and_torus_mutants() -> None:
    import copy

    na_row = {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "N/A"}
    bhsr_pass = {"applicable": True, "route": "direct", "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16")}
    qcd_pass = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("1e12")}
    ula_pass = {"applicable": True, "m_a_eV": Decimal("1e-28"), "omega_a_h2": Decimal("0.0005")}

    # 1. @calcite #12483 & @swift-prism #12485: 12/12 scalar OPEN parity (string, bool, negative, []) x 3 subcorridors
    bad_scalar_specs = [
        ("bhsr", "m_a_eV", ("1e-12", True, Decimal("-1e-12"), []), bhsr_pass),
        ("qcd_cooling", "f_a_GeV", ("1e12", True, Decimal("-1"), []), qcd_pass),
        ("ula_structure", "omega_a_h2", ("0.05", True, Decimal("-0.01"), []), ula_pass),
    ]
    checked_12 = 0
    for target_sub, field_name, bad_vals, good_template in bad_scalar_specs:
        for bv in bad_vals:
            checked_12 += 1
            open_params = {
                "axiverse_scope_verified": True,
                "axiverse_subcorridors": {
                    "bhsr": dict(bhsr_pass),
                    "qcd_cooling": dict(qcd_pass),
                    "ula_structure": dict(ula_pass),
                },
            }
            sub_open = dict(good_template)
            sub_open[field_name] = bv
            open_params["axiverse_subcorridors"][target_sub] = sub_open
            open_subs = {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"}
            open_subs[target_sub] = "OPEN"
            cand_o, corr_o = _make_bound_eschema_corridor_fixture(open_params, "unresolved", "OPEN", open_subs)
            res_o = clf.evaluate_axiverse_eschema_corridor(cand_o, corr_o, strict_decimal=True)
            assert res_o["status"] == "OPEN" and res_o["e_schema_status"] == "unresolved"

            cand_dec, corr_dec = _make_bound_eschema_corridor_fixture(
                open_params,
                "compatible",
                "SURVIVES_DAY0",
                {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
            )
            with pytest.raises(ValueError, match="does not match pinned owner replay OPEN"):
                clf.evaluate_axiverse_eschema_corridor(cand_dec, corr_dec, strict_decimal=True)
    assert checked_12 == 12

    # 2. @voxel #12460 & 4986069a validate.py parity:
    # - _numeric_interval-only fields keep 2-lists OPEN; iib_instanton & missing/unknown route stay OPEN under E-Schema;
    # - {"lower","upper"} dicts pass decisively, while [lo, hi] lists fail _eschema_axiverse_inputs_complete on decisive.
    open_2list_cases = [
        ("qcd_cooling", {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": [Decimal("1e12"), Decimal("2e12")]}),
        ("qcd_cooling", {"applicable": True, "qcd_model_class": "DFSZ", "f_a_GeV": Decimal("1.75e12"), "admx_dfsz_applicable": True, "local_dm_fraction": [Decimal("1"), Decimal("1")]}),
        ("ula_structure", {"applicable": True, "m_a_eV": [Decimal("1e-28"), Decimal("1e-28")], "omega_a_h2": Decimal("0.0005")}),
        ("bhsr", {"applicable": True, "route": "iib_instanton", "tau_a": [Decimal("29.0"), Decimal("30.0")], "instanton_prefactor_GeV": Decimal("1e16")}),
        ("bhsr", {"applicable": True, "route": "iib_instanton", "tau_a": Decimal("0.318"), "instanton_prefactor_GeV": Decimal("1e4")}),
        ("bhsr", {"applicable": True, "route": "iib_instanton", "tau_a": Decimal("29.5"), "instanton_prefactor_GeV": Decimal("1e16")}),
        ("bhsr", {"applicable": True, "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16")}),
        ("bhsr", {"applicable": True, "route": "direct", "m_a_eV": [Decimal("1e-12"), Decimal("5e-12")], "f_pert_GeV": Decimal("2e16")}),
    ]
    for sub_id, sub_cfg in open_2list_cases:
        p_arr = {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": dict(na_row), "qcd_cooling": dict(na_row), "ula_structure": dict(na_row)},
        }
        p_arr["axiverse_subcorridors"][sub_id] = sub_cfg
        cand_a, corr_a = _make_bound_eschema_corridor_fixture(p_arr, "unresolved", "OPEN", {sub_id: "OPEN"})
        r_a = clf.evaluate_axiverse_eschema_corridor(cand_a, corr_a, strict_decimal=True)
        assert r_a["status"] == "OPEN" and r_a["e_schema_status"] == "unresolved"

    # iib_instanton scalar cannot claim SURVIVES_DAY0 in E-Schema (4986069a L1149-1150), while direct bundle stays WITHIN_SCREEN
    assert clf.classify_axiverse_bhsr(scope_verified=True, tau_a=Decimal("29.5"), instanton_prefactor_GeV=Decimal("1e16"), strict_decimal=True)["raw_7887dd4_status"] == "WITHIN_SCREEN"
    cand_iib_bad, corr_iib_bad = _make_bound_eschema_corridor_fixture(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {
                "bhsr": {"applicable": True, "route": "iib_instanton", "tau_a": Decimal("29.5"), "instanton_prefactor_GeV": Decimal("1e16")},
                "qcd_cooling": dict(qcd_pass),
                "ula_structure": dict(ula_pass),
            },
        },
        "compatible",
        "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    with pytest.raises(ValueError, match="does not match pinned owner replay OPEN"):
        clf.evaluate_axiverse_eschema_corridor(cand_iib_bad, corr_iib_bad, strict_decimal=True)

    # {"lower", "upper"} closed objects PASS decisively, while 2-lists on bhsr.m_a_eV REJECT both as SURVIVES_DAY0 and as OPEN
    cand_dec_obj, corr_dec_obj = _make_bound_eschema_corridor_fixture(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {
                "bhsr": {
                    "applicable": True,
                    "route": "direct",
                    "m_a_eV": {"lower": Decimal("2e-10"), "upper": Decimal("3e-10")},
                    "f_pert_GeV": {"lower": Decimal("1e16"), "upper": Decimal("2e16")},
                },
                "qcd_cooling": dict(qcd_pass),
                "ula_structure": {"applicable": True, "m_a_eV": Decimal("1e-28"), "omega_a_h2": {"lower": Decimal("0"), "upper": Decimal("0.0005")}},
            },
        },
        "compatible",
        "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    r_dec_obj = clf.evaluate_axiverse_eschema_corridor(cand_dec_obj, corr_dec_obj, strict_decimal=True)
    assert r_dec_obj["status"] == "COMPATIBLE" and r_dec_obj["e_schema_status"] == "compatible"

    list_dec_params = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {
            "bhsr": {"applicable": True, "route": "direct", "m_a_eV": [Decimal("2e-10"), Decimal("3e-10")], "f_pert_GeV": Decimal("1e16")},
            "qcd_cooling": dict(qcd_pass),
            "ula_structure": dict(ula_pass),
        },
    }
    cand_list_dec, corr_list_dec = _make_bound_eschema_corridor_fixture(
        list_dec_params, "compatible", "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    with pytest.raises(ValueError, match="complete candidate-specific stabilized inputs"):
        clf.evaluate_axiverse_eschema_corridor(cand_list_dec, corr_list_dec, strict_decimal=True)
    cand_list_open, corr_list_open = _make_bound_eschema_corridor_fixture(
        list_dec_params, "unresolved", "OPEN",
        {"bhsr": "OPEN", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    with pytest.raises(ValueError, match="does not match pinned owner replay SURVIVES_DAY0"):
        clf.evaluate_axiverse_eschema_corridor(cand_list_open, corr_list_open, strict_decimal=True)

    # 3. @krypton #12464: future_sensitivity statuses, no future assessment, order-independent anchored reuse
    open_full_params = {
        "axiverse_scope_verified": True,
        "axiverse_subcorridors": {
            "bhsr": dict(bhsr_pass),
            "qcd_cooling": {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("3.52e8")},
            "ula_structure": dict(ula_pass),
        },
    }
    cand_anchor, corr_anchor = _make_bound_eschema_corridor_fixture(
        open_full_params,
        "unresolved",
        "OPEN",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "OPEN", "ula_structure": "SURVIVES_DAY0"},
    )
    for fut_status in ("projected_test_priority", "beyond_projected_sensitivity"):
        for before_anchor in (False, True):
            c_fut = copy.deepcopy(corr_anchor)
            fut_chk = {
                "check_id": "future-1",
                "purpose": "future_sensitivity",
                "status": fut_status,
                "evidence_ids": ["ref1", "ev-bhsr"],
            }
            if before_anchor:
                c_fut["checks"].insert(0, fut_chk)
            else:
                c_fut["checks"].append(fut_chk)
            res_fut = clf.evaluate_axiverse_eschema_corridor(cand_anchor, c_fut, strict_decimal=True)
            assert res_fut["status"] == "OPEN" and res_fut["e_schema_status"] == "unresolved"

    # future_sensitivity carrying axiverse_assessment MUST reject
    c_fut_assess = copy.deepcopy(corr_anchor)
    c_fut_assess["checks"].append(
        {
            "check_id": "future-forged",
            "purpose": "future_sensitivity",
            "status": "projected_test_priority",
            "evidence_ids": ["ref1", "ev-bhsr"],
            "axiverse_assessment": corr_anchor["checks"][0]["axiverse_assessment"],
        }
    )
    with pytest.raises(ValueError, match="only valid on current_exclusion"):
        clf.evaluate_axiverse_eschema_corridor(cand_anchor, c_fut_assess, strict_decimal=True)

    # Unanchored future_sensitivity linking candidate screen on unknown OR clean in_scope OR extra screen MUST reject
    c_unk_fut_only = {
        "applicability": "unknown",
        "status": "unresolved",
        "evidence": [
            {"identifier": "ref1", "kind": "literature", "claim": "primary"},
            next(e for e in corr_anchor["evidence"] if e["identifier"] == "ev-bhsr"),
        ],
        "checks": [
            {
                "check_id": "future-unanchored",
                "purpose": "future_sensitivity",
                "status": "unresolved",
                "evidence_ids": ["ref1", "ev-bhsr"],
            }
        ],
    }
    with pytest.raises(ValueError, match="validated current-exclusion anchor"):
        clf.evaluate_axiverse_eschema_corridor({"parameters": {}}, c_unk_fut_only)

    c_in_clean_fut_unanchored = copy.deepcopy(c_unk_fut_only)
    c_in_clean_fut_unanchored["applicability"] = "in_scope"
    c_in_clean_fut_unanchored["checks"].append(
        {"check_id": "curr-clean", "purpose": "current_exclusion", "status": "unresolved", "evidence_ids": ["ref1"]}
    )
    with pytest.raises(ValueError, match="validated current-exclusion anchor"):
        clf.evaluate_axiverse_eschema_corridor({"parameters": {}}, c_in_clean_fut_unanchored)

    c_extra_unanchored = copy.deepcopy(corr_anchor)
    extra_ev = copy.deepcopy(next(e for e in corr_anchor["evidence"] if e["identifier"] == "ev-bhsr"))
    extra_ev["identifier"] = "ev-extra"
    c_extra_unanchored["evidence"].append(extra_ev)
    c_extra_unanchored["checks"].append(
        {
            "check_id": "future-extra",
            "purpose": "future_sensitivity",
            "status": "projected_test_priority",
            "evidence_ids": ["ref1", "ev-extra"],
        }
    )
    with pytest.raises(ValueError, match="validated current-exclusion anchor"):
        clf.evaluate_axiverse_eschema_corridor(cand_anchor, c_extra_unanchored, strict_decimal=True)

    c_oos_screen = {
        "applicability": "out_of_scope",
        "status": "not_applicable",
        "scope_reason": "no axiverse",
        "evidence": [
            {"identifier": "ref1", "kind": "literature", "claim": "primary"},
            next(e for e in corr_anchor["evidence"] if e["identifier"] == "ev-bhsr"),
        ],
        "checks": [
            {"check_id": "oos-1", "purpose": "current_exclusion", "status": "not_applicable", "evidence_ids": ["ref1", "ev-bhsr"]}
        ],
    }
    with pytest.raises(ValueError, match="out_of_scope corridor cannot carry"):
        clf.evaluate_axiverse_eschema_corridor({"parameters": {}}, c_oos_screen)

    # 4. @torus #12465: 2 mutant-killing checks at classifier.py:2643 & :2645
    cand_comp, corr_comp = _make_bound_eschema_corridor_fixture(
        {
            "axiverse_scope_verified": True,
            "axiverse_subcorridors": {"bhsr": bhsr_pass, "qcd_cooling": qcd_pass, "ula_structure": ula_pass},
        },
        "compatible",
        "SURVIVES_DAY0",
        {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"},
    )
    # Mutant 1 (L2643 evidence_id not in check_evidence_ids): check[1] links ev-bhsr globally while check[0] omits it
    c_m1 = copy.deepcopy(corr_comp)
    c_m1["checks"][0]["check_id"] = "curr-0"
    chk_second = copy.deepcopy(c_m1["checks"][0])
    chk_second["check_id"] = "curr-1"
    c_m1["checks"][0]["evidence_ids"] = ["ref1", "ev-qcd_cooling", "ev-ula_structure"]
    c_m1["checks"].append(chk_second)
    with pytest.raises(ValueError, match="lacks candidate-bound evidence"):
        clf.evaluate_axiverse_eschema_corridor(cand_comp, c_m1, strict_decimal=True)

    # Mutant 2 (L2645 evidence.get("kind") != "candidate_axiverse_screen"): keep candidate_axiverse_screen dict, swap kind
    c_m2 = copy.deepcopy(corr_comp)
    next(e for e in c_m2["evidence"] if e["identifier"] == "ev-bhsr")["kind"] = "peer_artifact"
    with pytest.raises(ValueError, match="lacks candidate-bound evidence"):
        clf.evaluate_axiverse_eschema_corridor(cand_comp, c_m2, strict_decimal=True)
