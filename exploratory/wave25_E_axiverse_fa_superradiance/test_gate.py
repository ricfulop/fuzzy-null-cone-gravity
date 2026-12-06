"""Pre-registration gate, reachability, mutation, and hygiene tests."""

from __future__ import annotations

import copy
import csv
import math
import shutil
import sys
from pathlib import Path

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import verdict  # noqa: E402


BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).lower()


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache() -> None:
    yield
    for pycache in LANE_DIR.rglob("__pycache__"):
        shutil.rmtree(pycache, ignore_errors=True)
    for pyc in LANE_DIR.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)


def test_strict_json_and_banned_token_and_control_bytes() -> None:
    gate = verdict.load_strict_json(LANE_DIR / "design_gate.json")
    assert gate["status"] == "FROZEN"
    assert gate["slot_name"] == "axiverse_fa_and_superradiance"

    text_suffixes = {".json", ".py", ".tsv", ".md", ".lean"}
    for p in sorted(LANE_DIR.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.suffix in text_suffixes:
            raw = p.read_bytes()
            text = raw.decode("utf-8")
            assert BANNED_TOKEN not in text.lower(), f"Banned token in {p}"
            for i, b in enumerate(raw):
                if (b < 0x20 and b not in (0x09, 0x0A, 0x0D)) or b == 0x7F:
                    pytest.fail(f"Disallowed control byte {hex(b)} at offset {i} in {p}")


def test_reject_non_rfc8259_constants(tmp_path: Path) -> None:
    bad = tmp_path / "bad.json"
    for literal in ("NaN", "Infinity", "-Infinity"):
        bad.write_text(f'{{"x": {literal}}}\n', encoding="utf-8")
        with pytest.raises(ValueError):
            verdict.load_strict_json(bad)


def test_decisions_tsv_no_duplicates() -> None:
    tsv_path = LANE_DIR / "decisions.tsv"
    with tsv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    assert rows[0] == ["decision_id", "date_utc", "category", "decision", "rationale", "provenance"]
    ids = [r[0] for r in rows[1:]]
    assert len(ids) >= 8
    assert len(ids) == len(set(ids))
    assert len(rows[1:]) == len({tuple(r) for r in rows[1:]})


def test_all_synthetic_reachability_fixtures() -> None:
    gate = verdict.load_strict_json(LANE_DIR / "design_gate.json")
    fixtures = gate["synthetic_reachability_fixtures"]
    seen_overall: set[str] = set()
    seen_sub: set[str] = set()

    for fx in fixtures:
        assert fx["synthetic"] is True and fx["non_science"] is True
        res = verdict.evaluate_candidate(fx["candidate"], gate)
        exp = fx["expected"]
        assert res["overall_status"] == exp["overall_status"], fx["id"]
        for k in ("bhsr", "qcd_cooling", "ula_structure"):
            assert res["sub_verdicts"][k] == exp[k], (fx["id"], k)
            seen_sub.add(res["sub_verdicts"][k])
        if "dmradio_gut_target" in exp:
            assert res["dmradio_gut_target"] == exp["dmradio_gut_target"], fx["id"]
        seen_overall.add(res["overall_status"])

    assert seen_overall == verdict.VALID_OVERALL_VERDICTS
    assert seen_sub == verdict.VALID_SUB_VERDICTS


def test_grade_flip_mutations() -> None:
    base = {
        "bhsr": "WITHIN_SCREEN",
        "qcd_cooling": "WITHIN_SCREEN",
        "ula_structure": "NOT_APPLICABLE",
    }
    assert verdict.reduce_overall_verdict(base) == "SURVIVES_DAY0"

    mut_excl = dict(base, bhsr="EXCLUDED_95")
    assert verdict.reduce_overall_verdict(mut_excl) == "EXCLUDED"

    mut_open = dict(base, qcd_cooling="OPEN")
    assert verdict.reduce_overall_verdict(mut_open) == "OPEN"

    mut_flag = dict(base, bhsr="FLAGGED_SENSITIVITY")
    assert verdict.reduce_overall_verdict(mut_flag) == "FLAGGED_FOR_FOLLOWUP"

    all_na = {k: "NOT_APPLICABLE" for k in base}
    assert verdict.reduce_overall_verdict(all_na) == "OPEN"


def test_threshold_mutations_flip_real_controls() -> None:
    gate = verdict.load_strict_json(LANE_DIR / "design_gate.json")
    fx_map = {fx["id"]: fx for fx in gate["synthetic_reachability_fixtures"]}

    # Mutation 1: raising KSVZ NS cooling ceiling from 16 meV to 50 meV flips qcd_ksvz_cooling_excluded
    g1 = copy.deepcopy(gate)
    g1["primary_sources"]["qcd_axion_corridor"]["ksvz_m_a_upper_95_meV"] = 50.0
    res1 = verdict.evaluate_candidate(fx_map["qcd_ksvz_cooling_excluded"]["candidate"], g1)
    assert res1["overall_status"] != "EXCLUDED"

    # Mutation 2: raising f_CD safety factor to 1e5 flips bhsr_unquenched_stellar_excluded
    g2 = copy.deepcopy(gate)
    g2["primary_sources"]["bhsr_physics_rules"]["f_CD_safety_margin_factor"] = 1.0e5
    res2 = verdict.evaluate_candidate(fx_map["bhsr_unquenched_stellar_excluded"]["candidate"], g2)
    assert res2["bhsr"]["status"] != "EXCLUDED_95"

    # Mutation 3: raising ULA 1e-28 eV bound flips ula_structure_excluded
    g3 = copy.deepcopy(gate)
    g3["primary_sources"]["ula_structure_corridor"]["planck_plus_boss_omega_a_h2_upper_95"][4] = 0.05
    res3 = verdict.evaluate_candidate(fx_map["ula_structure_excluded"]["candidate"], g3)
    assert res3["ula_structure"]["status"] != "EXCLUDED_95"


def test_physics_cross_checks_and_input_validation() -> None:
    gate = verdict.load_strict_json(LANE_DIR / "design_gate.json")
    c = gate["physical_constants"]
    rules = gate["primary_sources"]["bhsr_physics_rules"]
    e_sun = float(c["solar_gravitational_energy_eV"])

    # Cross-check arXiv:2011.11646v2 Fig. 9 caption (10 M_sun BH)
    alpha_fig9_lo = verdict.gravitational_alpha(8.0e-13, 10.0, e_sun)
    alpha_fig9_hi = verdict.gravitational_alpha(2.5e-12, 10.0, e_sun)
    assert abs(alpha_fig9_lo - 0.06) < 2e-4
    assert abs(alpha_fig9_hi - 0.19) < 4e-3

    # Verify unimodal corner minimum theorem on a dense 25x25 grid inside (m_lo, m_hi) x (M_lo, M_hi)
    m_lo, m_hi = 5.0e-13, 8.0e-13
    M_lo, M_hi = 11.4, 14.4
    spin = 0.95
    corner_min = min(
        verdict.gamma_211_sr_per_yr(m_c, M_c, spin, c)
        for m_c in (m_lo, m_hi)
        for M_c in (M_lo, M_hi)
    )
    for i in range(25):
        m_val = m_lo + (m_hi - m_lo) * i / 24.0
        for j in range(25):
            M_val = M_lo + (M_hi - M_lo) * j / 24.0
            assert verdict.gamma_211_sr_per_yr(m_val, M_val, spin, c) >= corner_min - 1e-18

    # Verify monotonicity of instanton map tau_a -> (m_a, f_a)
    m_iv, f_iv = verdict.map_tau_to_axion_box((20.0, 22.0), (1.0e14, 2.0e14), c)
    assert m_iv[0] < m_iv[1] and f_iv[0] < f_iv[1] and math.isfinite(rules["m1_perturbative_alpha_max"])

    # Reject inverted intervals and booleans
    with pytest.raises(ValueError):
        verdict.parse_interval([2.0, 1.0], "inverted")
    with pytest.raises(ValueError):
        verdict.parse_interval(True, "bool_rejected")


def test_bhsr_scope_verified_symmetric_tau_and_direct() -> None:
    """Regression test for AMD-01 (caught by @voxel #231): tau_a and direct inputs must enforce scope_verified is True."""
    gate = verdict.load_strict_json(LANE_DIR / "design_gate.json")
    na_qcd = {"applicable": False}
    na_ula = {"applicable": False}

    # Exact @voxel #231 reproducer: unverified tau_a vs unverified mapped (m_a, f_pert)
    geom_false = {
        "bhsr": {
            "tau_a": [10.0, 10.0],
            "instanton_prefactor_GeV": [19027.3, 19027.3],
            "scope_verified": False,
        },
        "qcd_axion": na_qcd,
        "ula": na_ula,
    }
    direct_false = {
        "bhsr": {
            "m_a_eV": [3.000004e-13, 3.000004e-13],
            "f_pert_GeV": [2.740747e16, 2.740747e16],
            "scope_verified": False,
        },
        "qcd_axion": na_qcd,
        "ula": na_ula,
    }
    res_geom_false = verdict.evaluate_candidate(geom_false, gate)
    res_direct_false = verdict.evaluate_candidate(direct_false, gate)
    assert res_geom_false["sub_verdicts"]["bhsr"] == "OPEN"
    assert res_geom_false["overall_status"] == "OPEN"
    assert res_direct_false["sub_verdicts"]["bhsr"] == "OPEN"
    assert res_direct_false["overall_status"] == "OPEN"

    # Non-boolean truthy scope_verified must fail closed to OPEN on both branches
    for bad_scope in ("true", 1):
        geom_bad = copy.deepcopy(geom_false)
        geom_bad["bhsr"]["scope_verified"] = bad_scope
        direct_bad = copy.deepcopy(direct_false)
        direct_bad["bhsr"]["scope_verified"] = bad_scope
        for payload in (geom_bad, direct_bad):
            res_bad = verdict.evaluate_candidate(payload, gate)
            assert res_bad["sub_verdicts"]["bhsr"] == "OPEN"
            assert res_bad["overall_status"] == "OPEN"

    # Verified True triggers EXCLUDED_95 on both representations symmetrically
    geom_true = copy.deepcopy(geom_false)
    geom_true["bhsr"]["scope_verified"] = True
    direct_true = copy.deepcopy(direct_false)
    direct_true["bhsr"]["scope_verified"] = True
    res_geom_true = verdict.evaluate_candidate(geom_true, gate)
    res_direct_true = verdict.evaluate_candidate(direct_true, gate)
    assert res_geom_true["sub_verdicts"]["bhsr"] == "EXCLUDED_95"
    assert res_geom_true["overall_status"] == "EXCLUDED"
    assert res_direct_true["sub_verdicts"]["bhsr"] == "EXCLUDED_95"
    assert res_direct_true["overall_status"] == "EXCLUDED"

    # Non-boolean truthy scope_verified must fail closed to OPEN for QCD and ULA as well
    qcd_non_bool = {
        "bhsr": {"applicable": False},
        "qcd_axion": {
            "applicable": True,
            "f_a_GeV": [1.0e8, 2.0e8],
            "model_class": "KSVZ",
            "scope_verified": 1,
        },
        "ula": na_ula,
    }
    ula_non_bool = {
        "bhsr": {"applicable": False},
        "qcd_axion": na_qcd,
        "ula": {
            "applicable": True,
            "m_a_eV": 1.0e-28,
            "omega_a_h2": [0.005, 0.01],
            "scope_verified": 1,
        },
    }
    assert verdict.evaluate_candidate(qcd_non_bool, gate)["sub_verdicts"]["qcd_cooling"] == "OPEN"
    assert verdict.evaluate_candidate(qcd_non_bool, gate)["overall_status"] == "OPEN"
    assert verdict.evaluate_candidate(ula_non_bool, gate)["sub_verdicts"]["ula_structure"] == "OPEN"
    assert verdict.evaluate_candidate(ula_non_bool, gate)["overall_status"] == "OPEN"
