import math

import pytest

from physics import (
    C_CASIMIR, casimir_mass_bound, cassini_screen, diagonal_interval_casimir,
    dirac_boundary_casimir, discrete_audit, emission_geometry,
    flat_dirichlet_energy, freeze_in_coefficient, interval_scales,
    operator_scan, torque_tail_bound, yukawa_coefficient,
)
from reproduce import compute
from torque import centered_response


def test_winding_determinant_recovers_free_massless_dirac():
    radius = 30
    expected = 4 * C_CASIMIR / radius**4
    assert dirac_boundary_casimir(radius, 0) == pytest.approx(expected, rel=1e-10, abs=0)
    assert diagonal_interval_casimir(radius, 0, 0.5, False) == pytest.approx(
        15/16 * C_CASIMIR / radius**4, rel=1e-11, abs=0
    )


def test_flat_scalar_boundary_energy_matches_massless_limit():
    assert flat_dirichlet_energy(5, 1e-8, 3, 1) == pytest.approx(
        flat_dirichlet_energy(5, 0, 3, 1), rel=1e-12
    )


@pytest.mark.parametrize("radius", [1, 5, 10])
def test_tower_and_tail(radius):
    q = math.exp(-52 / radius)
    exact = sum((8/3) * q**n for n in range(1, 101))
    tail = sum((8/3) * (1 + n * 52 / radius) * q**n for n in range(9, 101))
    assert yukawa_coefficient(radius, 52, 8/3) == pytest.approx(exact, rel=1e-14, abs=0)
    assert torque_tail_bound(radius, 52, 8, 8/3) == pytest.approx(tail, rel=1e-14, abs=0)
    assert cassini_screen() / casimir_mass_bound(interval_scales(radius)[0] * 1e9) > 1e10


def test_revised_stellar_table():
    expected = {"g1f1": 1.7943, "trap_number_fraction": 0.0963,
                "I1_Emin100_at_T30": 0.0458, "J1": 1.765}
    assert emission_geometry() == pytest.approx(expected, rel=0.002)


def test_legacy_continuum_normalization_scales_with_radius():
    assert freeze_in_coefficient(interval_scales(5)[0]) == pytest.approx(
        5 * freeze_in_coefficient(interval_scales(1)[0])
    )


def test_baryon_trials_and_B_minus_L_counterexample():
    rows = discrete_audit()
    for key in ("baryon_triality", "proton_hexality"):
        assert set(rows[key]["residues"].values()) == {0}
        assert rows[key]["qqql_charge"] != 0
        assert rows[key]["six_quark_charge"] != 0
    assert set(rows["b_minus_l"].values()) == {0}
    assert all(row["triality_neutral_patterns"] == 0 for row in operator_scan().values())


def test_consolidated_ledger_cannot_grant_link4():
    result = compute()
    assert result["exact_ew_Rmax_um"] is None
    assert result["radius_benchmarks"][1]["zero_bulk_dirac_atmospheric"]["attainable"] is False
    assert result["fabricated_proxy_spectrum_used"] is False
    assert result["link4"] == "OPEN"



def test_centered_foil_torque_has_unit_newtonian_limit():
    values, errors, _ = centered_response(18, 52, [0, 50, 100], k_max=100)
    assert values[0] == 1
    assert 0 < values[2] < values[1] < values[0]
    assert all(error > 0 for error in errors)
