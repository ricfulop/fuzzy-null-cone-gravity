"""Check numerical boundaries, reproducibility metadata and source scope."""
import csv
import json
from fractions import Fraction

import pytest

from reproduce import ARTIFACT, frozen_audit, manifest
from verdict import HOLD


@pytest.fixture(scope="module")
def result():
    with (ARTIFACT / "results.json").open() as handle:
        return json.load(handle)


def test_floor_and_gate(result):
    assert result["verdict"] == HOLD
    assert result["link1"] == "LINK1-CONDITIONAL"
    for key in ("link1_full_pass", "link3_full_pass", "link4_day0_pass", "fabricated_proxy_spectrum_used"):
        assert result[key] is False
    assert result["gate5_credit"] == "OPEN"
    assert len(result["floor_replay"]["custody"]) == 5
    assert Fraction(result["floor_replay"]["c4_negative_determinant"]) == Fraction(-95, 256)


def test_perturbation_crossing_and_cp(result):
    data = result["stability"]
    mass = {s["A_real"]: s["light_m2_over_fixed_m32_squared"]
            for s in data["finite_cp_samples"] if s["c"] == 0}
    assert 0 < mass[1] < data["m2_norm_threshold_over_m32_squared"] < mass[-1]
    assert mass[1.2808] < 0 < mass[1.28078]
    sine = data["responses"][1]
    assert sine["dV_over_m32_squared_M4_squared"] == 0
    assert sine["dlight_m2_over_fixed_m32_squared"] == 0
    assert data["sine_stationary_energy_quadratic_coefficient"] < 0


def test_bbn_and_dark_radiation_window(result):
    data = result["thermal"]
    assert 0.02 < data["axion_gravity_MeV_diagnostic"] < 0.03
    assert data["axion_gravity_MeV_diagnostic"] < data["bbn_MeV"]
    assert data["width_boost_at_max_dr_branch"] > data["width_boost_visible_only_min"] > 38000
    fraction = data["decoupled_radiation_branch_max_at_10p75"]
    assert (43/7) * fraction / (1 - fraction) == pytest.approx(data["delta_neff_upper_gaussian_illustration"])


def test_conditional_hyperbolic_trajectory(result):
    hyper = result["hyperbolic"]
    with (ARTIFACT / "trajectory.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    radii = [float(row["radius_over_ell_D"]) for row in rows]
    assert radii == sorted(set(radii))
    assert radii[0] == 1.36 and radii[-1] == 10
    assert hyper["ds_window"] == ["9/7", "3"]
    at_5 = next(row for row in hyper["rows"] if row["radius_over_ell_D"] == 5)
    assert at_5["ell_over_base"] == pytest.approx(1271.075, rel=1e-6)
    assert at_5["mkk_GeV_at_unit_warped_v7"] * 1e12 > hyper["m_yukawa_meV"]
    assert hyper["rows"][-1]["mkk_GeV_at_unit_warped_v7"] * 1e12 < hyper["m_yukawa_meV"]
    assert at_5["warped_pure_r4_over_abs_R11"] < hyper["rows"][1]["warped_pure_r4_over_abs_R11"]


def test_proof_and_source_custody(result):
    lean = result["lean"]
    assert lean["version"] == "4.36.0"
    assert lean["external_imports"] == lean["warnings"] == 0
    assert lean["theorems"] >= 10
    assert len(lean["mutations_rejected"]) >= 8
    assert result["frozen"] == frozen_audit()
    with (ARTIFACT / "crosscheck.json").open() as handle:
        assert json.load(handle)["zero_local_imports"] is True
    with (ARTIFACT / "literature.json").open() as handle:
        rows = json.load(handle)
    assert len(rows) == result["literature_pdf_count"]
    assert {row["requested"] for row in rows} >= {
        "1702.05435", "1708.07215", "1803.02343", "1812.06072", "2209.00156",
        "1412.4123", "1507.05965", "2009.07136", "1912.06072", "1902.02365",
        "2104.13380v3", "2002.11761", "2010.16098",
    }
    assert all(row["pdf_pages"] for row in rows)


def test_strict_json_and_artifact_manifest():
    def invalid(number):
        raise AssertionError(f"Non-JSON value {number}")

    for path in ARTIFACT.glob("*.json"):
        json.loads(path.read_text(), parse_constant=invalid)
    assert (ARTIFACT / "report.md").read_text().startswith("# Wave 38 C.")
    assert (ARTIFACT / "SHA256SUMS").read_text() == manifest(ARTIFACT)
