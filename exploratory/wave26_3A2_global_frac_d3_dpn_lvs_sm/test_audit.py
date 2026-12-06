"""Regression checks of the arithmetic and of the scope-dependent outputs."""
from decimal import Decimal

import pytest

from geometry import report_geometry
from lvs import reduced_diagnostic
from quiver import local_checks
from reproduce import OBSERVABLES, result


@pytest.fixture(scope="module")
def geometry():
    return report_geometry()


def test_reflexive_ambient_and_generic_chern_data(geometry):
    assert len(geometry["polar_vertices"]) == 9
    assert len(geometry["ambient_nef_partition"]) == 2
    assert geometry["generic_hodge_h11_h21"] == [4, 52]
    assert geometry["generic_euler"] == -96
    assert geometry["c2_pairings"] == [40, 4, 4, 4]
    assert sorted(geometry["kappa"].values()) == [0] * 16 + [4] * 4


@pytest.mark.parametrize("point", ["P7", "P8"])
def test_specialization_fails_both_rank_tests(geometry, point):
    data = geometry["specialization"][point]
    assert data["normal_monomials"] == []
    assert data["rank"] == data["o7_jacobian_rank"] == 1
    assert data["jacobian"][0][-1] == -1


def test_smooth_family_covering_charge_account(geometry):
    assert geometry["dp_holomorphic_euler"] == [1, 1, 1]
    assert geometry["o7_euler"] == 88
    assert geometry["d7_integral_fw_shift"] == "0"
    assert geometry["e3_d7_chiral_indices"] == [0, 0]
    assert geometry["d3_cover_curvature"] + geometry["d3_cover_d7_flux"] == -48
    assert geometry["d3_cover_capacity_after_local"] == 40


def test_independent_quiver_arithmetic():
    checks = local_checks()
    assert checks["cover_multiplicities"] == [12, 8, 13, 9, 12, 8, 9, 13]
    assert checks["cover_nonabelian_anomalies"] == [0] * 8
    assert set(checks["local_sm_anomalies"].values()) == {0}
    assert checks["local_su2_witten_parity"] == 0
    assert checks["local_bl_degrees"] == [0, 0]
    assert checks["cover_D5_ambient_degree"] == 0
    assert checks["cover_charge"][-1] == "8"


def test_full_bbhl_reduced_positive_energy_point():
    point = reduced_diagnostic()["positive_energy"]
    assert Decimal(point["scaled_potential"]) > 0
    assert Decimal(point["scaled_gradient_max"]) < Decimal("1e-40")
    assert Decimal(point["volume"]) > 1000
    assert Decimal(point["ratio_W0_to_As"]) > 0
    values = list(map(Decimal, point["reduced_mass_squared_eigenvalues"]))
    assert values[0] == 0 and len(values) == 6 and min(values[1:]) > 0
    assert min(map(Decimal, point["nonshrinking_mori_generator_pairings"])) > 1


def test_link4_has_no_spectrum_or_scored_row():
    audit = result({})
    link4 = audit["link4"]
    assert audit["verdict"] == "SCOPED_OBSTRUCTION"
    assert link4["status"] == "WITHHELD"
    assert link4["matrix_rows_scored"] == 0
    assert link4["fabricated_proxy_spectrum_used"] is False
    assert link4["observables"] == dict.fromkeys(OBSERVABLES)
