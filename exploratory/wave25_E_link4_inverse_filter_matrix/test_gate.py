"""Gate validation and reconciled multi-corridor adversarial tests (Wave 25 E-Matrix)."""

from __future__ import annotations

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


def _all_compatible_corridors() -> dict[str, dict[str, object]]:
    return {
        "proton_dim6_p_epio": clf.classify_proton_dim6(5.0e35, 1.0e36),
        "proton_dim5_p_Knu": clf.classify_proton_dim5(1.0e34, 5.0e34),
        "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(0.004, 0.010, None),
        "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(
            2.0e23, 2.5e23, 2.28e16, 2.30e16, True
        ),
        "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(0.05, 0.16),
        "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum("NO", 0.06, 0.08),
        "short_range_gravity_2d_box": {"status": "COMPATIBLE", "reason": "synthetic_aggregator_test"},
    }


def test_design_gate_schema_and_classifier_sha() -> None:
    gate = clf.load_strict_json(str(TRACK_DIR / "design_gate.json"))
    assert gate["schema_version"] == "wave25-E-link4-inverse-filter-matrix-gate/1"
    assert gate["track_id"] == "wave25_E_link4_inverse_filter_matrix"
    assert gate["owner"] == "@swift-voxel"
    assert set(gate["reconciled_corridors"].keys()) == set(clf.CORRIDOR_IDS)
    assert gate["compute_guardrails"]["remote_spend_usd"] == 0

    clf_bytes = (TRACK_DIR / "classifier.py").read_bytes()
    actual_sha = hashlib.sha256(clf_bytes).hexdigest()
    assert gate["classifier_code"]["path"] == "classifier.py"
    assert gate["classifier_code"]["sha256"] == actual_sha


def test_decisions_tsv_and_repo_hygiene() -> None:
    lines = (TRACK_DIR / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) >= 7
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


def test_strict_json_and_numeric_type_safety() -> None:
    for bad_const in ("NaN", "Infinity", "-Infinity"):
        with pytest.raises(ValueError, match="Non-RFC-8259"):
            clf.loads_strict_json(f'{{"v": {bad_const}}}')

    with pytest.raises(TypeError, match="not bool"):
        clf.classify_proton_dim6(True, 3.0e34)
    with pytest.raises(ValueError, match="finite"):
        clf.classify_proton_dim5(math.nan, 1.0e34)
    with pytest.raises(ValueError, match="exceeds"):
        clf.classify_thermal_dneff(0.2, 0.1)


def test_e1a_and_e1b_reconciled_boundaries() -> None:
    assert clf.classify_proton_dim6(2.4e34, 2.4e34)["status"] == "COMPATIBLE"
    assert clf.classify_proton_dim6(2.3e34, 2.5e34)["status"] == "UNRESOLVED"
    assert clf.classify_proton_dim6(1.0e34, 2.39e34)["status"] == "EXCLUDED"

    e1b_contact = clf.classify_proton_dim5(5.9e33, 5.9e33)
    assert e1b_contact["status"] == "UNRESOLVED"
    assert clf.classify_proton_dim5(1.0e33, 5.8e33)["status"] == "EXCLUDED"
    e1b_ok = clf.classify_proton_dim5(6.0e33, 1.0e34)
    assert e1b_ok["status"] == "COMPATIBLE"
    assert e1b_ok["dune_400ktyr_1p3e34_forecast"]["threshold_yr"] == 1.3e34
    assert e1b_ok["dune_400ktyr_1p3e34_forecast"]["within_forecast_reach"] is True


def test_axion_iso_f01_counterexample_and_guards() -> None:
    # X-E-AxionIso F01 counterexample: target linearized beta_iso ~ 0.9998 (EXCLUDED),
    # exact harmonic beta_iso ~ 0.0009515 (COMPATIBLE).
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

    # PQ restoration guard T_GH = H_inf/(2*pi) >= f_I -> UNRESOLVED
    pq_bad = dict(ce, H_inf=1.0e13)
    res_pq = clf.classify_tensor_and_axion_cdi(0.004, 0.010, pq_bad)
    assert res_pq["status"] == "UNRESOLVED"
    assert res_pq["axion_reason"] == "pq_restoration_T_GH_ge_f_I"

    # Python bool subclass must be rejected cleanly
    for bad_field in ("n_ii", "correlation"):
        mut = dict(ce)
        mut[bad_field] = bad_field == "n_ii"
        with pytest.raises(TypeError, match="not bool"):
            clf.classify_tensor_and_axion_cdi(0.004, 0.010, mut)


def test_bhsr_amd01_and_thermal_contacts() -> None:
    for bad_scope in (False, "true", 1, None):
        assert clf.classify_axiverse_bhsr(1.0e-12, 5.0e-12, 2.0e16, 3.0e16, bad_scope)["status"] == "OPEN"
    assert clf.classify_axiverse_bhsr(1.0e-12, 5.0e-12, 2.0e16, 3.0e16, True)["status"] == "EXCLUDED"
    assert clf.classify_axiverse_bhsr(2.173e23, 2.173e23, 2.284e16, 2.284e16, True)["status"] == "COMPATIBLE"

    # @voxel #502 exact contact probes
    for lo, hi in [(0.17, 0.17), (0.17, 0.25), (0.17, None), (0.10, 0.17)]:
        assert clf.classify_thermal_dneff(lo, hi)["status"] == "UNRESOLVED"
    assert clf.classify_thermal_dneff(0.18, None)["status"] == "EXCLUDED"
    assert clf.classify_thermal_dneff(0.05, 0.16)["status"] == "COMPATIBLE"


def test_desi_dr2_osc_priors_and_lee_2d_box() -> None:
    # #451: IO is NOT empty under DESI DR2 physical oscillation priors (< 0.133 eV)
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


def test_conjunctive_aggregator_and_bypass_refusal() -> None:
    base = _all_compatible_corridors()
    assert clf.aggregate_candidate(base)["aggregate_status"] == "SURVIVES_DAY0"

    # Non-compatible slot blocks SURVIVES_DAY0
    for blocking_status in ("OPEN", "UNRESOLVED", "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW", "TEMPLATE_CHECK_REQUIRED"):
        m = _all_compatible_corridors()
        m["short_range_gravity_2d_box"] = {"status": blocking_status}
        res = clf.aggregate_candidate(m)
        assert res["aggregate_status"] == "UNRESOLVED_OR_OPEN"
        assert res["gate_5_open"] is True

    # Any single EXCLUDED forces EXCLUDED_DAY0 regardless of OPENs
    m = _all_compatible_corridors()
    m["axiverse_fa_and_superradiance"] = {"status": "OPEN"}
    m["proton_dim6_p_epio"] = {"status": "EXCLUDED"}
    assert clf.aggregate_candidate(m)["aggregate_status"] == "EXCLUDED_DAY0"

    # E-Schema MAJOR-3 regression: required=False opt-out is refused
    m = _all_compatible_corridors()
    m["proton_dim6_p_epio"] = {"status": "COMPATIBLE", "required": False}
    with pytest.raises(ValueError, match="required=False"):
        clf.aggregate_candidate(m)
